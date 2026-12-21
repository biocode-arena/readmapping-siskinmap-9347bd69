#include "refine.h"
#include <cmath>

namespace {
constexpr int64_t kMinGain = 15;  // phred units a block move must earn
constexpr int kMinDoubt = 7;       // disagreement between mates that hints at a switch
constexpr int kMinSupport = 20;    // summed disagreement needed to try a move
constexpr int kRegrowSupport = 50;
constexpr int kMinForecast = 10;   // predicted gain needed to try an exchange
constexpr size_t kLargeSet = 100000;
constexpr uint64_t kMoveWork = 3000000;  // pairs that block moves may re-score at least
}

PairRefiner::PairRefiner(const Reference& ref, const SeedIndex& idx, const ShortParams& p, DeferredSet& set, const Evidence& known, int threads, bool verbose)
    : ref_(ref), p_(p), set_(set), threads_(threads), verbose_(verbose), team_(threads), donor_(ref.seq(), ref.size()) {
    std::sort(set_.begin(), set_.end(), [](const auto& a, const auto& b) { return a->index < b->index; });
    for (int i = 0; i < threads; ++i) mappers_.push_back(std::make_unique<ShortMapper>(ref, idx, p));
    for (auto& b : set_)
        for (size_t i = 0; i < b->pairs.size(); ++i) {
            where_.push_back({b.get(), (uint32_t)i});
            Pair& q = b->pairs[i];
            q.choice.qa = q.choice.qb = 0;  // nothing deferred is trusted yet
            for (int m = 0; m < 2; ++m) {
                q.tuned[m].resize(q.cand[m].size());
                for (const Placement& c : q.cand[m]) donor_.cover(c.rs, c.re);
            }
        }
    donor_.allocate();
    // Inverted index: block -> pairs that have a candidate there.
    auto each_block = [&](uint32_t i, auto f) {
        for (int m = 0; m < 2; ++m)
            for (const Placement& c : pair(i).cand[m])
                for (int64_t b = std::max<int64_t>(c.rs, 0) >> DonorModel::kBlock; b <= std::max<int64_t>(c.re, 0) >> DonorModel::kBlock; ++b) f(donor_.slot(b << DonorModel::kBlock));
    };
    list_at_.assign(donor_.slots() + 1, 0);
    std::vector<uint32_t> last(donor_.slots(), 0xffffffffu);
    for (uint32_t i = 0; i < where_.size(); ++i) each_block(i, [&](uint32_t s) { if (last[s] != i) { last[s] = i; ++list_at_[s + 1]; } });
    for (size_t s = 1; s < list_at_.size(); ++s) list_at_[s] += list_at_[s - 1];
    list_.resize(list_at_.back());
    std::vector<uint32_t> w(list_at_.begin(), list_at_.end() - 1);
    std::fill(last.begin(), last.end(), 0xffffffffu);
    for (uint32_t i = 0; i < where_.size(); ++i) each_block(i, [&](uint32_t s) { if (last[s] != i) { last[s] = i; list_[w[s]++] = i; } });
    dirty_.assign(donor_.slots(), 0);
    queued_.assign(where_.size(), 0);
    stamp_.assign(where_.size(), 0);
    load(known);
}

void PairRefiner::load(const Evidence& e) {
    team_.run(threads_, [&](int t) {
        for (size_t i = 0; i < e.beg.size(); ++i) donor_.add_interval(e.beg[i], e.end[i], 1, t, threads_);
        for (uint64_t x : e.snp) donor_.add_base((int64_t)(x >> 2), (int)(x & 3), 1, t, threads_);
        for (uint64_t x : e.gap) donor_.add_gap((int64_t)(x >> 16), (int)(x & 65535) - 32768, 1, t, threads_);
    });
    if (p_.divergence > 0) {
        // Split the divergence in fixed proportions over the genotype classes.
        DonorParams d;
        d.hom = 0.6 * p_.divergence; d.het = 0.5 * p_.divergence; d.two = 0.15 * p_.divergence;
        d.gap_hom = d.gap_het = p_.gap_rate / 1.5;
        d.err = p_.noise;
        donor_.set_rates(d);
    }
    donor_.fit_rates();
    team_.run(threads_, [&](int t) { donor_.refresh(t, threads_); });
    set_rates();
}

void PairRefiner::set_rates() {
    const double theta = donor_.params().divergence();
    for (int q = 0; q < 64; ++q) {
        // Total mismatch rate at this quality, split into donor and sequencing parts.
        const double pen = p_.score.match - p_.score.mis[q];
        const double ratio = std::pow(10.0, -pen / 10) * 3, m = ratio / (1 + ratio);
        const double e = std::max(m - theta, m * 0.2);
        pen_[q] = (float)pen;
        floor_[q] = (float)(e / 3 / (1 - m));
        slope_[q] = (float)((1 - e - e / 3) / (1 - m));
    }
}

// Add (or withdraw) the alleles a trusted placement of pair i supports.
void PairRefiner::contribute(uint32_t i, const Choice& ch, int trust, int sign, int part, int parts) {
    const Pair& p = pair(i);
    for (int m = 0; m < 2; ++m) {
        const int k = m ? ch.b : ch.a;
        if (k < 0 || (m ? ch.qb : ch.qa) < trust) continue;
        const Placement& c = p.cand[m][(size_t)k];
        if (c.re - c.rs <= 2 * kEdge) continue;
        donor_.add_interval(c.rs + kEdge, c.re - kEdge, sign, part, parts);
        const DeferredBatch::Mismatch* mm = p.mis[m].data() + c.mis_at;
        for (uint32_t x = 0; x < c.nmis; ++x)
            if (mm[x].qual >= kCountQual && mm[x].pos >= c.rs + kEdge && mm[x].pos < c.re - kEdge) donor_.add_base(mm[x].pos, mm[x].base, sign, part, parts);
        if (c.gapped) walk(c, p.cigs[m], [](int, int64_t, int) {}, [&](int, int64_t j, int len) { donor_.add_gap(j, len, sign, part, parts); });
    }
}

// Move contributions from the old to the new choices and queue affected pairs.
void PairRefiner::apply(const std::vector<Change>& ch, int trust_from, int trust_to) {
    auto same = [&](const Change& c, int m) {
        const bool a = (m ? c.from.qb : c.from.qa) >= trust_from, b = (m ? c.to.qb : c.to.qa) >= trust_to;
        return a == b && (!a || (m ? c.from.b == c.to.b : c.from.a == c.to.a));
    };
    // A mate whose contribution is unchanged is masked out by an impossible index.
    std::vector<Change> todo;
    for (Change c : ch) {
        for (int m = 0; m < 2; ++m) if (same(c, m)) (m ? c.from.b : c.from.a) = (m ? c.to.b : c.to.a) = -1;
        if (c.from.a >= 0 || c.from.b >= 0 || c.to.a >= 0 || c.to.b >= 0) todo.push_back(c);
    }
    for (const Change& c : todo) {
        const Pair& p = pair(c.pair);
        for (int m = 0; m < 2; ++m)
            for (int side = 0; side < 2; ++side) {
                const Choice& x = side ? c.to : c.from;
                const int k = m ? x.b : x.a;
                if (k < 0 || (m ? x.qb : x.qa) < (side ? trust_to : trust_from)) continue;
                const Placement& q = p.cand[m][(size_t)k];
                for (int64_t b = std::max<int64_t>(q.rs, 0) >> DonorModel::kBlock; b <= std::max<int64_t>(q.re, 0) >> DonorModel::kBlock; ++b) {
                    const uint32_t s = donor_.slot(b << DonorModel::kBlock);
                    if (!dirty_[s]) { dirty_[s] = 1; dirty_list_.push_back(s); }
                }
            }
    }
    const int parts = todo.size() < 400 ? 1 : threads_;
    team_.run(parts, [&](int t) {
        for (const Change& c : todo) {
            contribute(c.pair, c.from, trust_from, -1, t, parts);
            contribute(c.pair, c.to, trust_to, 1, t, parts);
        }
        for (uint32_t s : dirty_list_) if ((int)(s % (uint32_t)parts) == t) donor_.refresh_slot(s);
    });
}

// Score change of a placement when the donor alleles known for that locus
// replace the reference.  `own` marks a locus the pair itself contributed to.
float PairRefiner::delta(uint32_t i, int m, const Placement& c, bool own) const {
    const DeferredBatch& d = *where_[i].first;
    const Pair& p = d.pairs[where_[i].second];
    const std::vector<uint32_t>& cigs = p.cigs[m];
    const uint8_t *seq = d.text[m].seq(where_[i].second), *qual = d.text[m].qual(where_[i].second);
    const int len = (int)d.text[m].rec[where_[i].second].len;
    float sum = 0;
    auto term = [&](float prob, int q) { return 3.0103f * std::log2(slope_[q] * prob + floor_[q]); };
    // Read index aligned to reference position x, or -1 inside a deletion.
    auto read_index = [&](int64_t x) {
        if (!c.gapped) return (int)(x - c.rs) + c.qs;
        int q = c.qs, found = -1;
        int64_t t = c.rs;
        for (uint32_t k = 0; k < c.ncig; ++k) {
            const int n = (int)(cigs[c.cig_at + k] >> 4);
            const uint32_t op = cigs[c.cig_at + k] & 15;
            if (op == kM) { if (x < t + n) { found = q + (int)(x - t); break; } q += n; t += n; }
            else if (op == kI) q += n;
            else { if (x < t + n) break; t += n; }
        }
        return found;
    };
    auto inner = [&](int64_t x) { return own && x >= c.rs + kEdge && x < c.re - kEdge; };
    // Probability of `base` at a variable site, leaving out this pair's own observation.
    auto allele = [&](const DonorModel::Site& s, int64_t x, int base, bool counted) {
        if (!counted) return s.p[base];
        int n[4], alt = 0;
        for (int y = 0; y < 4; ++y) alt += n[y] = y == s.ref ? 0 : s.n[y];
        int cov = donor_.coverage(x);
        if (base != s.ref) { --n[base]; --alt; }
        cov = std::max(cov - 1, alt);
        if (s.ref < 4) n[s.ref] = cov - alt;
        double pr[4];
        donor_.alleles(n, cov, s.ref, pr);
        return (float)pr[base];
    };
    const DeferredBatch::Mismatch *mm = p.mis[m].data() + c.mis_at, *me = mm + c.nmis;
    auto plain = [&](const DeferredBatch::Mismatch& x) {  // mismatch where no trusted read differs from the reference
        const int cov = donor_.coverage(x.pos);
        if (cov > 0) sum += term(donor_.unseen(cov), x.qual) + pen_[x.qual];
    };
    const int64_t first = std::max<int64_t>(c.rs, 0);
    for (int64_t b = first >> DonorModel::kBlock; b << DonorModel::kBlock < c.re; ++b) {
        const DonorModel::Block& k = donor_.block(donor_.slot(b << DonorModel::kBlock));
        for (const DonorModel::Site& s : k.sites) {
            const int64_t x = (b << DonorModel::kBlock) + s.off;
            if (x < first) continue;
            if (x >= c.re) break;
            while (mm < me && mm->pos < x) plain(*mm++);
            if (mm < me && mm->pos == x) {
                sum += term(allele(s, x, mm->base, inner(x) && mm->qual >= kCountQual), mm->qual) + pen_[mm->qual];
                ++mm;
                continue;
            }
            // The read shows the reference base here (or a gap or N, which say nothing).
            const int at = read_index(x);
            if (at < 0 || s.ref > 3) continue;
            const int y = c.rev ? len - 1 - at : at;
            if (kBases.code[seq[y]] > 3) continue;
            sum += term(allele(s, x, s.ref, inner(x)), std::clamp(qual[y] - 33, 0, 63));
        }
    }
    while (mm < me) plain(*mm++);

    // Indels: reward gaps other reads of this copy share, charge for missing ones.
    const ScoreModel& sm = p_.score;
    if (c.gapped)
        walk(c, cigs, [](int, int64_t, int) {},
             [&](int, int64_t j, int n) {
                 int seen = 0, cov = donor_.coverage(j) - (own ? 1 : 0);
                 for (const DonorModel::Gap& g : donor_.block(donor_.slot(j)).gaps) if (g.pos == j && g.len == n) seen = g.n;
                 if (own) --seen;
                 seen = std::max(seen, 0);
                 cov = std::max(cov, seen);
                 if (!cov) return;
                 const float old = (float)(sm.gap_open + sm.gap_ext * std::abs(n));
                 if (seen) sum += old + std::max(-old - 6.f, 10 * std::log10((float)donor_.gap_allele(seen, cov) + 1e-9f));
                 else sum -= std::min(6.f, -10 * std::log10((float)std::max(1e-3, donor_.gap_allele(0, cov) / donor_.gap_allele(0, 0))));
             });
    for (int64_t b = first >> DonorModel::kBlock; b << DonorModel::kBlock < c.re; ++b)
        for (const DonorModel::Gap& g : donor_.block(donor_.slot(b << DonorModel::kBlock)).gaps) {
            if (g.n <= 0 || g.pos < c.rs + kGapFlank || g.pos + std::max(0, -(int)g.len) + kGapFlank > c.re) continue;
            bool has = false;
            if (c.gapped) walk(c, cigs, [](int, int64_t, int) {}, [&](int, int64_t j, int n) { if (std::llabs(j - (int64_t)g.pos) <= 12 && (n > 0) == (g.len > 0)) has = true; });
            if (!has) sum += 10 * std::log10(std::max(0.003f, 1 - (float)donor_.gap_allele(g.n, std::max(donor_.coverage(g.pos) - (own ? 1 : 0), (int)g.n))));
        }
    return sum;
}

void PairRefiner::touch_all() {
    for (uint32_t s = 1; s < donor_.slots(); ++s) if (!dirty_[s]) { dirty_[s] = 1; dirty_list_.push_back(s); }
}

// Re-score every pair near changed evidence; returns the number of changed contributions.
size_t PairRefiner::round(int trust) {
    work_.clear();
    for (uint32_t s : dirty_list_)
        for (uint32_t x = list_at_[s]; x < list_at_[s + 1]; ++x) if (!queued_[list_[x]]) { queued_[list_[x]] = 1; work_.push_back(list_[x]); }
    if (work_.empty()) return 0;
    scored_ += work_.size();
    std::sort(work_.begin(), work_.end());
    const size_t step = 32, jobs = (work_.size() + step - 1) / step;
    std::vector<std::vector<Change>> found(jobs);
    team_.each(work_.size() < 200 ? 1 : threads_, jobs, [&](size_t j, int t) {
        for (size_t x = j * step; x < std::min(work_.size(), (j + 1) * step); ++x) {
            const uint32_t i = work_[x];
            Pair& p = pair(i);
            bool moved = false;
            for (int m = 0; m < 2; ++m) {
                const bool gave = (m ? p.choice.qb : p.choice.qa) >= trust;
                const int cur = m ? p.choice.b : p.choice.a;
                for (size_t k = 0; k < p.cand[m].size(); ++k) {
                    const Placement& c = p.cand[m][k];
                    bool hit = false;
                    for (int64_t b = std::max<int64_t>(c.rs, 0) >> DonorModel::kBlock; !hit && b <= std::max<int64_t>(c.re, 0) >> DonorModel::kBlock; ++b) hit = dirty_[donor_.slot(b << DonorModel::kBlock)];
                    if (!hit) continue;
                    const int v = c.score + (int)std::lround(delta(i, m, c, gave && (int)k == cur));
                    moved |= v != p.tuned[m][k];
                    p.tuned[m][k] = v;
                }
            }
            if (!moved) continue;
            const Choice ch = mappers_[(size_t)t]->choose(*where_[i].first, where_[i].second);
            if (ch.a != p.choice.a || ch.b != p.choice.b || ch.qa != p.choice.qa || ch.qb != p.choice.qb || ch.total != p.choice.total) found[j].push_back({i, p.choice, ch});
        }
    });
    for (uint32_t s : dirty_list_) dirty_[s] = 0;
    dirty_list_.clear();
    for (uint32_t i : work_) queued_[i] = 0;
    std::vector<Change> all;
    size_t changed = 0;
    for (auto& f : found)
        for (Change& c : f) {
            if (logging_ && stamp_[c.pair] != epoch_) { stamp_[c.pair] = epoch_; log_.push_back({c.pair, c.from}); }
            pair(c.pair).choice = c.to;
            for (int m = 0; m < 2; ++m) {
                const bool a = (m ? c.from.qb : c.from.qa) >= trust, b = (m ? c.to.qb : c.to.qa) >= trust;
                changed += a != b || (a && (m ? c.from.b != c.to.b : c.from.a != c.to.a));
            }
            all.push_back(c);
        }
    apply(all, trust, trust);
    return changed;
}

void PairRefiner::settle(int trust, int max_rounds, size_t least) {
    for (int k = 0; k < max_rounds; ++k) if (round(trust) <= least) break;
}

// Change the trust threshold: placements between the levels start (or stop) contributing.
void PairRefiner::raise(int from, int to) {
    std::vector<Change> ch;
    for (uint32_t i = 0; i < where_.size(); ++i) ch.push_back({i, pair(i).choice, pair(i).choice});
    apply(ch, from, to);
}

// ---------------------------------------------------------------- block moves

void PairRefiner::begin() {
    logging_ = true;
    ++epoch_;
    log_.clear();
}

int64_t PairRefiner::gain() const {
    int64_t g = 0;
    for (auto& l : log_) g += where_[l.first].first->pairs[where_[l.first].second].choice.total - l.second.total;
    return g;
}

void PairRefiner::rollback(int trust) {
    std::vector<Change> ch;
    for (auto& l : log_) {
        ch.push_back({l.first, pair(l.first).choice, l.second});
        pair(l.first).choice = l.second;
    }
    logging_ = false;
    apply(ch, trust, trust);
}

// Pairs whose mates prefer different copies mark places where the assignment of
// a repeat switches from one copy to another.
std::vector<PairRefiner::Switch> PairRefiner::find_switches(bool exchange) {
    by_pos_.clear();
    std::vector<Switch> raw;
    for (uint32_t i = 0; i < where_.size(); ++i) {
        const Pair& p = pair(i);
        if (p.choice.a < 0 || p.choice.b < 0) continue;
        const int cur[2] = {p.choice.a, p.choice.b};
        if (!p.choice.proper) {
            // Mates split over two copies: the partner of either mate, found next
            // to it, has its better placement at the corresponding spot elsewhere.
            for (int m = 0; m < 2; ++m) {
                const Placement &stay = p.cand[m][(size_t)cur[m]], &away = p.cand[1 - m][(size_t)cur[1 - m]];
                by_pos_.push_back({centre(stay), i});
                for (size_t k = 0; k < p.cand[1 - m].size(); ++k) {
                    const Placement& o = p.cand[1 - m][k];
                    if (o.rev == stay.rev || (int)k == cur[1 - m]) continue;
                    const int64_t t = o.rev ? o.five(read_len(i, 1 - m)) - stay.five(read_len(i, m)) : stay.five(read_len(i, m)) - o.five(read_len(i, 1 - m));
                    if (t < 20 || t > p_.insert.hi()) continue;
                    Switch s;
                    s.from = (centre(stay) + centre(o)) / 2;
                    s.sign = o.rev == away.rev ? 1 : -1;
                    s.shift = centre(away) - s.sign * centre(o);
                    s.extent = 0;
                    s.support = 40;
                    s.dir = 1;
                    raw.push_back(s);
                    s.dir = -1;
                    raw.push_back(s);
                    break;
                }
            }
            continue;
        }
        by_pos_.push_back({locus(p), i});
        // Mate m prefers its present copy while the other mate prefers copy k.
        struct Doubt { int strength, m; size_t k; };
        Doubt top[5];
        int nt = 0;
        for (int m = 0; m < 2; ++m)
            for (size_t k = 0; k < p.cand[1 - m].size(); ++k) {
                const int up = p.tuned[1 - m][k] - p.tuned[1 - m][(size_t)cur[1 - m]];
                if (up < kMinDoubt) continue;
                const Placement& o = p.cand[1 - m][k];
                int s = 0;
                for (size_t x = 0; x < p.cand[m].size(); ++x) {
                    const Placement& y = p.cand[m][x];
                    if (y.rev == o.rev) continue;
                    const int64_t t = y.rev ? y.five(read_len(i, m)) - o.five(read_len(i, 1 - m)) : o.five(read_len(i, 1 - m)) - y.five(read_len(i, m));
                    if (t < 20 || t > p_.insert.hi()) continue;
                    s = std::max(s, std::min(up, p.tuned[m][(size_t)cur[m]] - p.tuned[m][x]));
                }
                if (s < kMinDoubt) continue;
                Doubt d{s, m, k};
                for (int j = 0; j < nt; ++j) if (d.strength > top[j].strength) std::swap(d, top[j]);
                if (nt < 5) top[nt++] = d;
            }
        for (int j = 0; j < nt; ++j) {
            const int bm = top[j].m;
            const Placement &stay = p.cand[bm][(size_t)cur[bm]], &move = p.cand[1 - bm][(size_t)cur[1 - bm]], &other = p.cand[1 - bm][top[j].k];
            Switch s;
            s.from = (centre(stay) + centre(move)) / 2;
            s.dir = centre(move) >= centre(stay) ? 1 : -1;
            s.sign = move.rev == other.rev ? 1 : -1;
            s.shift = centre(other) - s.sign * centre(move);
            s.extent = 0;
            s.support = std::min(top[j].strength, 40);
            raw.push_back(s);
            s.dir = -s.dir;
            raw.push_back(s);
        }
    }
    std::sort(by_pos_.begin(), by_pos_.end());
    std::sort(raw.begin(), raw.end(), [](const Switch& a, const Switch& b) {
        return std::make_tuple(a.dir, a.sign, a.shift >> 9, a.from, a.shift) < std::make_tuple(b.dir, b.sign, b.shift >> 9, b.from, b.shift);
    });
    std::vector<Switch> out;
    for (size_t i = 0; i < raw.size();) {
        size_t j = i + 1;
        while (j < raw.size() && raw[j].dir == raw[i].dir && raw[j].sign == raw[i].sign && raw[j].shift >> 9 == raw[i].shift >> 9 && raw[j].from - raw[j - 1].from < 300) ++j;
        Switch s = raw[i + (j - i) / 2];
        s.support = 0;
        for (size_t x = i; x < j; ++x) s.support += raw[x].support;
        if (s.support >= kMinSupport) out.push_back(s);
        i = j;
    }
    // Extent: follow deferred pairs along copy A until they run out.
    std::vector<Switch> moves;
    for (Switch& s : out) {
        if (exchange && s.dir < 0) continue;  // both sides are examined together
        const auto mid = std::lower_bound(by_pos_.begin(), by_pos_.end(), std::make_pair(s.from, (uint32_t)0));
        int64_t up = s.from, down = s.from;
        for (auto it = mid; it != by_pos_.end() && it->first - up < 700; ++it) up = it->first;
        for (auto it = mid; it != by_pos_.begin() && down - (it - 1)->first < 700;) down = (--it)->first;
        const Contig& home = ref_.contigs()[(size_t)ref_.contig_of((uint64_t)std::max<int64_t>(0, s.from))];
        up = std::min({up, s.from + 60000, (int64_t)(home.start + home.len)}) + 1;
        down = std::max({down, s.from - 60000, (int64_t)home.start}) - 1;
        s.extent = s.dir > 0 ? up - s.from : s.from - down;
        if (exchange) propose(s, down, up, moves);
    }
    if (exchange) out.swap(moves);
    std::stable_sort(out.begin(), out.end(), [](const Switch& a, const Switch& b) { return a.support > b.support || (a.support == b.support && a.extent < b.extent); });
    return out;
}

std::vector<uint32_t> PairRefiner::located(int64_t lo, int64_t hi) const {
    std::vector<uint32_t> v;
    for (auto it = std::lower_bound(by_pos_.begin(), by_pos_.end(), std::make_pair(lo, (uint32_t)0)); it != by_pos_.end() && it->first <= hi; ++it) v.push_back(it->second);
    return v;
}

// Gain profile of cutting between copies A and B.  A pair whose mates lie on
// both sides of a cut could, after the exchange of one side, follow its evidence
// with either mate; the profile sums that gain over all pairs spanning each cut.
// Exchanges bounded by two favourable cuts are proposed.
void PairRefiner::propose(const Switch& s, int64_t lo, int64_t hi, std::vector<Switch>& out) const {
    std::vector<std::pair<int64_t, int>> ev;
    const int64_t x0 = s.shift + s.sign * lo, x1 = s.shift + s.sign * hi;
    for (int side = 0; side < 2; ++side)
        for (uint32_t i : side ? located(std::min(x0, x1), std::max(x0, x1)) : located(lo, hi)) {
            const Pair& p = where_[i].first->pairs[where_[i].second];
            const Placement* c[2] = {&p.cand[0][(size_t)p.choice.a], &p.cand[1][(size_t)p.choice.b]};
            if (!p.choice.proper) {
                // Split between the copies: any cut between the mates would join them.
                if (side) continue;
                for (int m = 0; m < 2; ++m) {
                    const int64_t u = centre(*c[m]), v = s.sign * (centre(*c[1 - m]) - s.shift);
                    if (u < lo || u > hi || std::llabs(u - v) > p_.insert.hi() || (c[m]->rev != c[1 - m]->rev) != (s.sign > 0)) continue;
                    ev.push_back({std::min(u, v), 60});
                    ev.push_back({std::max(u, v), -60});
                    break;
                }
                continue;
            }
            int now = 0, other[2] = {-1000000, -1000000}, cur[2];
            for (int y = 0; y < 2; ++y) {
                cur[y] = p.tuned[y][(size_t)(y ? p.choice.b : p.choice.a)];
                now += cur[y];
                const int64_t want = side ? s.sign * (centre(*c[y]) - s.shift) : s.shift + s.sign * centre(*c[y]);
                const bool rev = s.sign > 0 ? c[y]->rev : !c[y]->rev;
                for (size_t x = 0; x < p.cand[y].size(); ++x)
                    if (p.cand[y][x].rev == rev && std::llabs(centre(p.cand[y][x]) - want) < 300) other[y] = std::max(other[y], p.tuned[y][x]);
            }
            const int g = std::max(cur[0] + other[1], other[0] + cur[1]) - now;
            if (g < -100000 || g == 0) continue;
            int64_t u = centre(*c[0]), v = centre(*c[1]);
            if (side) { u = s.sign * (u - s.shift); v = s.sign * (v - s.shift); }
            ev.push_back({std::min(u, v), std::clamp(g, -60, 60)});
            ev.push_back({std::max(u, v), -std::clamp(g, -60, 60)});
        }
    if (ev.empty()) return;
    std::sort(ev.begin(), ev.end());
    // Piecewise constant profile as (cut position, gain).
    std::vector<std::pair<int64_t, int>> cut{{lo, 0}};
    int run = 0;
    for (size_t i = 0; i < ev.size(); ++i) {
        run += ev[i].second;
        const int64_t nx = i + 1 < ev.size() ? ev[i + 1].first : hi;
        if (nx > ev[i].first) cut.push_back({(ev[i].first + nx) / 2, run});
    }
    cut.push_back({hi, 0});
    const std::pair<int64_t, int>* near = nullptr;
    for (auto& c : cut) if (std::llabs(c.first - s.from) < 600 && (!near || c.second > near->second)) near = &c;
    if (!near || near->second < 5) return;
    for (int dir : {1, -1}) {
        std::vector<int64_t> taken;
        for (int k = 0; k < 3; ++k) {
            const std::pair<int64_t, int>* far = nullptr;
            for (auto& c : cut) {
                const int64_t d = (c.first - near->first) * dir;
                if (d < 200 || std::any_of(taken.begin(), taken.end(), [&](int64_t t) { return std::llabs(c.first - t) < 400; })) continue;
                if (!far || c.second > far->second || (c.second == far->second && d < (far->first - near->first) * dir)) far = &c;
            }
            if (!far) break;
            taken.push_back(far->first);
            if (near->second + far->second < kMinForecast) continue;
            Switch t = s;
            t.from = near->first;
            t.dir = dir;
            t.extent = std::llabs(far->first - near->first);
            t.support = near->second + far->second;
            // The two stretches must not overlap (tandem or palindromic copies).
            const int64_t e0 = std::min(near->first, far->first), e1 = std::max(near->first, far->first);
            const int64_t f0 = s.shift + s.sign * e0, f1 = s.shift + s.sign * e1;
            if (std::min(f0, f1) < e1 && std::max(f0, f1) > e0) continue;
            out.push_back(t);
        }
    }
}

// Exchange the assignments of the stretch between the two copies.
bool PairRefiner::swap_copies(const Switch& s, int trust) {
    const int64_t a0 = s.dir > 0 ? s.from : s.from - s.extent, a1 = s.dir > 0 ? s.from + s.extent : s.from;
    const int64_t x0 = s.shift + s.sign * a0, x1 = s.shift + s.sign * a1;
    begin();
    std::vector<Change> ch;
    for (int side = 0; side < 2; ++side)
        for (uint32_t i : side ? located(std::min(x0, x1), std::max(x0, x1)) : located(a0, a1)) {
            Pair& p = pair(i);
            if (stamp_[i] == epoch_) continue;
            Choice to = p.choice;
            bool ok = true;
            for (int m = 0; m < 2 && ok; ++m) {
                const Placement& c = p.cand[m][(size_t)(m ? p.choice.b : p.choice.a)];
                if (!p.choice.proper && (centre(c) < (side ? std::min(x0, x1) : a0) || centre(c) > (side ? std::max(x0, x1) : a1))) continue;
                const int64_t want = side ? s.sign * (centre(c) - s.shift) : s.shift + s.sign * centre(c);
                const bool rev = s.sign > 0 ? c.rev : !c.rev;
                int64_t near = 300;
                int k = -1;
                for (size_t x = 0; x < p.cand[m].size(); ++x)
                    if (p.cand[m][x].rev == rev && std::llabs(centre(p.cand[m][x]) - want) < near) { near = std::llabs(centre(p.cand[m][x]) - want); k = (int)x; }
                (m ? to.b : to.a) = k;
                ok = k >= 0;
            }
            if (!ok) continue;
            stamp_[i] = epoch_;
            log_.push_back({i, p.choice});
            ch.push_back({i, p.choice, to});
            p.choice = to;
        }
    if (ch.empty()) { logging_ = false; return false; }
    apply(ch, trust, trust);
    return judge(trust);
}

// Withdraw every assignment in the stretch and its homologues, then let the
// donor model grow back into it from the surrounding anchored sequence.
bool PairRefiner::regrow(const Switch& s, int trust) {
    const int64_t a0 = s.dir > 0 ? s.from : s.from - s.extent, a1 = s.dir > 0 ? s.from + s.extent : s.from;
    std::vector<uint32_t> group = located(a0, a1), extra;
    std::vector<uint8_t> in(donor_.slots(), 0);
    for (uint32_t i : group) {
        const Pair& p = pair(i);
        for (int m = 0; m < 2; ++m)
            for (size_t k = 0; k < p.cand[m].size(); ++k)
                if (p.tuned[m][k] > p.tuned[m][(size_t)(m ? p.choice.b : p.choice.a)] - 50) in[donor_.slot(centre(p.cand[m][k]))] = 1;
    }
    begin();
    for (uint32_t b = 1; b < in.size(); ++b)
        if (in[b])
            for (uint32_t x = list_at_[b]; x < list_at_[b + 1]; ++x) {
                const uint32_t i = list_[x];
                const Pair& p = pair(i);
                if (p.choice.a < 0 || p.choice.b < 0 || stamp_[i] == epoch_) continue;
                if (!in[donor_.slot(centre(p.cand[0][(size_t)p.choice.a]))] || !in[donor_.slot(centre(p.cand[1][(size_t)p.choice.b]))]) continue;
                stamp_[i] = epoch_;
                log_.push_back({i, p.choice});
            }
    std::vector<Change> ch;
    for (auto& l : log_) {
        Choice to = l.second;
        to.qa = to.qb = 0;
        ch.push_back({l.first, l.second, to});
        pair(l.first).choice = to;
    }
    if (ch.empty()) { logging_ = false; return false; }
    apply(ch, trust, trust);
    // Careful growth first, then the usual trust level.
    raise(trust, 25);
    settle(25, 25, 0);
    raise(25, trust);
    return judge(trust);
}

// Keep the running transaction when it raised the likelihood.
bool PairRefiner::judge(int trust) {
    settle(trust, 2, 0);
    if (gain() > -120) settle(trust, 5, 0);
    if (gain() >= kMinGain) { logging_ = false; return true; }
    rollback(trust);
    settle(trust, 6, 0);
    return false;
}

void PairRefiner::untangle(int trust) {
    settle(trust, 12, 0);  // totals must be up to date before gains are compared
    std::vector<uint64_t> tried;
    size_t moves = 0, kept = 0;
    const size_t max_moves = 400;
    const uint64_t before = scored_;
    const uint64_t budget = std::max<uint64_t>(kMoveWork, 20 * where_.size());
    bool spent = false;
    for (int kind = 0; kind < 2; ++kind)
        for (bool progress = true; progress && !spent;) {
            progress = false;
            for (const Switch& s : find_switches(kind == 0)) {
                if (kind && s.support < kRegrowSupport) continue;
                const uint64_t key = (uint64_t)(kind ? 0 : s.extent >> 7) << 50 ^ (uint64_t)(s.from >> (kind ? 8 : 7)) << 25 ^ (uint64_t)(s.shift >> 9) << 3 ^ (uint64_t)((s.dir > 0) | (s.sign > 0) << 1 | kind << 2);
                if (std::find(tried.begin(), tried.end(), key) != tried.end()) continue;
                if ((spent = moves == max_moves || scored_ - before > budget)) break;
                ++moves;
                tried.push_back(key);
                const bool ok = kind ? regrow(s, trust) : swap_copies(s, trust);
                if (!ok) continue;
                ++kept;
                progress = true;
                // Search again after every success, unless the search itself is the larger cost.
                if (where_.size() < kLargeSet) break;
            }
        }
    if (verbose_) fprintf(stderr, "block moves: %zu tried, %zu kept, %lu pairs re-scored\n", moves, kept, (unsigned long)(scored_ - before));
}

void PairRefiner::run() {
    if (where_.empty()) return;
    const size_t least = where_.size() / 500;  // a round changing fewer reads ends its stage
    auto report = [&](const char* what, double t) {
        if (!verbose_) return;
        int64_t total = 0;
        for (uint32_t i = 0; i < where_.size(); ++i) total += pair(i).choice.total;
        fprintf(stderr, "%s in %.3f s, objective %ld\n", what, now_s() - t, (long)total);
    };
    double t = now_s();
    touch_all();
    settle(20, p_.rounds, least);
    raise(20, 13);
    settle(13, p_.rounds, least);
    report("settled", t);
    t = now_s();
    untangle(13);
    report("untangled", t);
    if (verbose_) {
        const DonorParams& d = donor_.params();
        fprintf(stderr, "%zu deferred pairs, donor rates: hom %.5f het %.5f two %.5f gap %.6f/%.6f err %.5f\n", where_.size(), d.hom, d.het, d.two, d.gap_hom, d.gap_het, d.err);
    }
}

std::vector<char> PairRefiner::format() {
    std::vector<std::vector<char>> outs(set_.size());
    team_.each(threads_, set_.size(), [&](size_t i, int t) { mappers_[(size_t)t]->write_deferred(*set_[i], outs[i]); });
    size_t n = 0;
    for (auto& o : outs) n += o.size();
    std::vector<char> all;
    all.reserve(n);
    for (auto& o : outs) all.insert(all.end(), o.begin(), o.end());
    return all;
}
