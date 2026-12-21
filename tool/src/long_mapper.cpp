#include "long_mapper.h"
#include <cmath>

LongParams long_params(bool hifi) {
    LongParams p;
    if (hifi) { p.mis = 22; p.gap_open = 20; p.gap_ext = 2; }
    return p;
}

SeedParams long_seeds(bool hifi, uint64_t genome) {
    SeedParams s;
    const bool large = genome > 100000000ull;
    if (hifi) { s.k = large ? 21 : 19; s.s = s.k - 8; }       // density 1/9
    else { s.k = large ? 17 : 15; s.s = s.k - 6; }            // density 1/7
    return s;
}

namespace {
inline uint32_t anchor_ref(uint64_t a) { return (uint32_t)(a >> 31); }
inline int32_t anchor_q(uint64_t a) { return (int32_t)(a & 0x7fffffff); }
inline void push_op(std::vector<uint32_t>& ops, uint32_t len, uint32_t op) {
    if (!len) return;
    if (!ops.empty() && (ops.back() & 15) == op) ops.back() += len << 4;
    else ops.push_back(cig(len, op));
}
inline void append_ops(std::vector<uint32_t>& ops, const std::vector<uint32_t>& more) {
    for (uint32_t o : more) push_op(ops, o >> 4, o & 15);
}
inline int count_mismatches(const uint8_t* a, const uint8_t* b, int n) {
    int c = 0;
    for (int i = 0; i < n; ++i) c += a[i] != b[i];
    return c;
}
}  // namespace

void LongMapper::find_anchors(int n) {
    const int k = idx_.params().k;
    seeds_.clear();
    anchors_.clear();
    for_each_syncmer(code_[0].data(), 0, n, idx_.params(), [&](uint64_t h, int64_t pos, bool rev) {
        seeds_.push_back({h, (int32_t)pos, rev, 0, nullptr});
        idx_.prefetch_bucket(h);
        const size_t z = seeds_.size();
        if (z > 16) __builtin_prefetch(idx_.bucket_begin(seeds_[z - 17].hash));
    });
    int rare = 0;
    for (auto& s : seeds_) {
        const auto r = idx_.find(s.hash);
        s.ent = r.b;
        s.occ = (uint32_t)(r.e - r.b);
        if (s.occ && s.occ <= (uint32_t)p_.soft_occ) ++rare;
    }
    uint32_t limit = (uint32_t)p_.soft_occ;
    if (rare * 200 < n || rare < 5) {
        // Repetitive read: admit more frequent seeds while the anchor count stays bounded.
        std::vector<uint32_t> occ;
        for (auto& s : seeds_) if (s.occ > limit && s.occ <= (uint32_t)p_.hard_occ) occ.push_back(s.occ);
        std::sort(occ.begin(), occ.end());
        uint64_t sum = 0;
        for (uint32_t o : occ) { if ((sum += o) > 60000) break; limit = o; }
    }
    for (auto& s : seeds_) {
        if (!s.occ || s.occ > limit) continue;
        for (uint32_t i = 0; i < s.occ; ++i) {
            const uint64_t e = s.ent[i];
            const bool rev = SeedIndex::strand(e) != s.rev;
            const uint32_t q = (uint32_t)(rev ? n - k - s.q : s.q);
            anchors_.push_back((uint64_t)rev << 63 | (uint64_t)SeedIndex::pos(e) << 31 | q);
        }
    }
}

void LongMapper::sort_anchors() {
    const size_t n = anchors_.size();
    if (n < 512) { std::sort(anchors_.begin(), anchors_.end()); return; }
    scratch_.resize(n);
    uint64_t *a = anchors_.data(), *b = scratch_.data();
    int passes = 0;
    for (int shift = 0; shift < 64; shift += 11) {
        size_t cnt[2049] = {0};
        for (size_t i = 0; i < n; ++i) ++cnt[(a[i] >> shift & 2047) + 1];
        if (cnt[(a[0] >> shift & 2047) + 1] == n) continue;  // digit is constant
        for (int d = 0; d < 2048; ++d) cnt[d + 1] += cnt[d];
        for (size_t i = 0; i < n; ++i) b[cnt[a[i] >> shift & 2047]++] = a[i];
        std::swap(a, b);
        ++passes;
    }
    if (passes & 1) anchors_.swap(scratch_);
}

void LongMapper::chain() {
    const int k = idx_.params().k;
    const int m = (int)anchors_.size();
    chains_.clear();
    chained_.clear();
    if (!m) return;
    f_.resize((size_t)m);
    prev_.resize((size_t)m);
    int window = 0;
    int64_t contig_end = 0;
    for (int i = 0; i < m; ++i) {
        const uint64_t a = anchors_[(size_t)i];
        const int64_t r = anchor_ref(a);
        const int q = anchor_q(a);
        if (r >= contig_end || (i && (anchors_[(size_t)i - 1] ^ a) >> 63)) {
            // Chains stay within one contig and strand.
            const Contig& ctg = ref_.contigs()[(size_t)ref_.contig_of((uint64_t)r)];
            contig_end = (int64_t)(ctg.start + ctg.len);
            window = i;
        }
        while (window < i && r - (int64_t)anchor_ref(anchors_[(size_t)window]) > p_.max_gap) ++window;
        int best = k, bp = -1, idle = 0;
        for (int j = i - 1; j >= std::max(window, i - p_.look_back); --j) {
            const uint64_t b = anchors_[(size_t)j];
            const int dq = q - anchor_q(b);
            const int64_t dr = r - (int64_t)anchor_ref(b);
            if (dq <= 0 || dr <= 0 || dq > p_.max_gap) continue;
            const int gap = (int)std::llabs(dr - dq);
            int s = f_[(size_t)j] + std::min(k, (int)std::min<int64_t>(dq, dr));
            if (gap) s -= (int)(0.02f * (float)k * (float)gap > 60.f ? 60.f : 0.02f * (float)k * (float)gap) + (31 - __builtin_clz((unsigned)gap)) / 2 + 1;
            if (s > best) { best = s; bp = j; idle = 0; }
            else if (++idle > 25) break;
        }
        f_[(size_t)i] = best;
        prev_[(size_t)i] = bp;
    }
    // Peel chains from the best end points down.
    std::vector<std::pair<int, int>> ends;
    std::vector<uint8_t> inner((size_t)m, 0);
    for (int i = 0; i < m; ++i) if (prev_[(size_t)i] >= 0 && f_[(size_t)i] >= f_[(size_t)prev_[(size_t)i]]) inner[(size_t)prev_[(size_t)i]] = 1;
    for (int i = 0; i < m; ++i) if (!inner[(size_t)i]) ends.push_back({-f_[(size_t)i], i});
    std::sort(ends.begin(), ends.end());
    std::vector<uint8_t> used((size_t)m, 0);
    for (auto& e : ends) {
        if (chains_.size() >= 64) break;
        if (!chains_.empty() && -e.first < chains_[0].score / 3) break;
        const int first = (int)chained_.size();
        int i = e.second;
        for (; i >= 0 && !used[(size_t)i]; i = prev_[(size_t)i]) { used[(size_t)i] = 1; chained_.push_back(anchors_[(size_t)i]); }
        const int score = -e.first - (i >= 0 ? f_[(size_t)i] : 0);
        if (!chains_.empty() && score < chains_[0].score / 3) { chained_.resize((size_t)first); continue; }
        std::reverse(chained_.begin() + first, chained_.end());
        Chain c;
        c.score = score;
        c.first = first;
        c.count = (int)chained_.size() - first;
        c.rev = chained_[(size_t)first] >> 63;
        c.qs = anchor_q(chained_[(size_t)first]); c.qe = anchor_q(chained_.back()) + k;
        c.rs = anchor_ref(chained_[(size_t)first]); c.re = (int64_t)anchor_ref(chained_.back()) + k;
        chains_.push_back(c);
    }
    std::stable_sort(chains_.begin(), chains_.end(), [](const Chain& a, const Chain& b) { return a.score > b.score; });
}

// Align the stretch between two anchors end to end.
void LongMapper::fill(const uint8_t* q, int m, const uint8_t* t, int n, std::vector<uint32_t>& ops) {
    if (m == 0) { push_op(ops, (uint32_t)n, kD); return; }
    if (n == 0) { push_op(ops, (uint32_t)m, kI); return; }
    if (m == n) {
        const int x = count_mismatches(q, t, m);
        if (x <= 1 || x * 8 <= m) { push_op(ops, (uint32_t)m, kM); return; }
    }
    const int diff = n - m, big = std::max(m, n);
    if (std::abs(diff) <= 600 && big <= PathAligner::kMaxSide) {
        const int slack = 8 + std::min(m, n) / 8;
        tmp_.clear();
        int qe, te;
        if (path_.align(q, m, t, n, false, std::min(0, diff) - slack, std::max(0, diff) + slack, PathAligner::Cost{}, tmp_, qe, te)) {
            append_ops(ops, tmp_);
            return;
        }
    }
    // Large event: one gap at the split that leaves the fewest mismatches.
    const int a = std::min(m, n);
    int right = count_mismatches(q + (m - a), t + (n - a), a), cur = right, best = right, at = 0;
    for (int x = 0; x < a; ++x) {
        cur += q[x] != t[x];
        cur -= q[m - a + x] != t[n - a + x];
        if (cur < best) { best = cur; at = x + 1; }
    }
    push_op(ops, (uint32_t)at, kM);
    if (n > m) push_op(ops, (uint32_t)(n - m), kD);
    else push_op(ops, (uint32_t)(m - n), kI);
    push_op(ops, (uint32_t)(a - at), kM);
}

// Extend outwards block by block; returns the read bases consumed.  With
// `left`, q and t point just past the stretch and are read backwards.
int LongMapper::extend(const uint8_t* q, int m, const uint8_t* t, int64_t n, bool left, std::vector<uint32_t>& ops, int64_t& tused) {
    constexpr int kBlockLen = 400;
    int done = 0;
    tused = 0;
    while (done < m) {
        const int a = std::min(m - done, kBlockLen);
        const int slack = 12 + a / 8;
        const int b = (int)std::min<int64_t>(n - tused, a + slack);
        if (b <= 0) break;
        const uint8_t *qp = q + done, *tp = t + tused;
        if (left) {
            qrev_.resize((size_t)a);
            trev_.resize((size_t)b);
            for (int i = 0; i < a; ++i) qrev_[(size_t)i] = q[-1 - done - i];
            for (int i = 0; i < b; ++i) trev_[(size_t)i] = t[-1 - tused - i];
            qp = qrev_.data();
            tp = trev_.data();
        }
        tmp_.clear();
        int qe = 0, te = 0;
        if (!path_.align(qp, a, tp, b, true, -slack, slack, PathAligner::Cost{}, tmp_, qe, te)) break;
        append_ops(ops, tmp_);
        const bool last = done + a >= m;
        done += qe;
        tused += te;
        // Inside the read, a few errors at the seam between blocks must not end the extension.
        if (qe < a && (last || qe < a / 2)) break;
    }
    return done;
}

bool LongMapper::align_chain(const Chain& c, int n, Hit& h) {
    const int k = idx_.params().k;
    const uint8_t *q = code_[c.rev].data(), *t = ref_.seq();
    const Contig& ctg = ref_.contigs()[(size_t)ref_.contig_of((uint64_t)c.rs)];
    const int64_t lo = (int64_t)ctg.start, hi = (int64_t)(ctg.start + ctg.len);
    if (c.re > hi) return false;
    h = Hit{};
    h.rev = c.rev;
    std::vector<uint32_t> head;
    int64_t tused = 0;
    const int left = extend(q + c.qs, c.qs, t + c.rs, c.rs - lo, true, head, tused);
    h.qs = c.qs - left;
    h.rs = c.rs - tused;
    for (size_t i = head.size(); i-- > 0;) push_op(h.ops, head[i] >> 4, head[i] & 15);
    int qp = c.qs;
    int64_t tp = c.rs;
    for (int i = 0; i < c.count; ++i) {
        const uint64_t a = chained_[(size_t)(c.first + i)];
        const int aq = anchor_q(a);
        const int64_t ar = anchor_ref(a);
        const int over = (int)std::max<int64_t>({0, qp - aq, tp - ar});
        if (over >= k) continue;
        // Skip anchors that overlap the previous one off its diagonal.
        if (over > 0 && aq - qp != ar - tp) {
            if (i + 1 < c.count) continue;
        }
        fill(q + qp, aq + over - qp, t + tp, (int)(ar + over - tp), h.ops);
        push_op(h.ops, (uint32_t)(k - over), kM);
        qp = aq + k;
        tp = ar + k;
    }
    const int right = extend(q + qp, n - qp, t + tp, hi - tp, false, h.ops, tused);
    h.qe = qp + right;
    h.re = tp + tused;
    judge(h);
    return !h.ops.empty() && h.qe > h.qs && h.re > h.rs;
}

// Score the finished alignment and check that it is consistent.
void LongMapper::judge(Hit& h) const {
    // Terminal gaps carry no information.
    while (!h.ops.empty() && (h.ops.back() & 15) != kM) {
        if ((h.ops.back() & 15) == kI) h.qe -= (int)(h.ops.back() >> 4); else h.re -= h.ops.back() >> 4;
        h.ops.pop_back();
    }
    size_t drop = 0;
    while (drop < h.ops.size() && (h.ops[drop] & 15) != kM) {
        if ((h.ops[drop] & 15) == kI) h.qs += (int)(h.ops[drop] >> 4); else h.rs += h.ops[drop] >> 4;
        ++drop;
    }
    if (drop) h.ops.erase(h.ops.begin(), h.ops.begin() + (ptrdiff_t)drop);
    const uint8_t *q = code_[h.rev].data(), *t = ref_.seq();
    int i = h.qs;
    int64_t j = h.rs, s = 0;
    for (uint32_t o : h.ops) {
        const int len = (int)(o >> 4);
        const uint32_t op = o & 15;
        if (op == kM) {
            const int x = count_mismatches(q + i, t + j, len);
            s += (int64_t)p_.match * (len - x) - (int64_t)p_.mis * x;
            i += len; j += len;
        } else {
            s -= p_.gap_open + p_.gap_ext * std::min(len, 20);
            if (op == kI) i += len; else j += len;
        }
    }
    h.score = (int)std::min<int64_t>(s, 2000000000);
    if (i != h.qe || j != h.re) h.ops.clear();
}

void LongMapper::write(const FastqBatch& b, size_t i, const Hit* h, int mapq, std::vector<char>& out) const {
    const FastqRecord& rec = b.rec[i];
    const uint8_t *seq = b.seq(i), *qual = b.qual(i);
    const size_t n = rec.len, at = out.size();
    const Contig* c = h ? &ref_.contigs()[(size_t)ref_.contig_of((uint64_t)h->rs)] : nullptr;
    out.resize(at + rec.name_len + 2 * n + (h ? 12 * h->ops.size() + c->name.size() : 0) + 200);
    char* o = out.data() + at;
    memcpy(o, b.name(i), rec.name_len); o += rec.name_len; *o++ = '\t';
    int64_t nm = 0;
    if (h) {
        o = put_uint(o, h->rev ? 16 : 0); *o++ = '\t';
        memcpy(o, c->name.data(), c->name.size()); o += c->name.size(); *o++ = '\t';
        o = put_uint(o, (uint64_t)(h->rs - (int64_t)c->start + 1)); *o++ = '\t';
        o = put_uint(o, (uint64_t)mapq); *o++ = '\t';
        if (h->qs) { o = put_uint(o, (uint64_t)h->qs); *o++ = 'S'; }
        const uint8_t *q = code_[h->rev].data() + h->qs, *t = ref_.seq() + h->rs;
        for (uint32_t x : h->ops) {
            const uint32_t len = x >> 4, op = x & 15;
            o = put_uint(o, len);
            *o++ = "MID"[op];
            if (op == kM) { nm += count_mismatches(q, t, (int)len); q += len; t += len; }
            else { nm += len; if (op == kI) q += len; else t += len; }
        }
        if ((size_t)h->qe < n) { o = put_uint(o, n - (size_t)h->qe); *o++ = 'S'; }
        memcpy(o, "\t*\t0\t0\t", 7); o += 7;
    } else { memcpy(o, "4\t*\t0\t0\t*\t*\t0\t0\t", 16); o += 16; }
    if (h && h->rev) {
        for (size_t x = n; x-- > 0;) *o++ = kBases.comp[seq[x]];
        *o++ = '\t';
        for (size_t x = n; x-- > 0;) *o++ = (char)qual[x];
    } else {
        for (size_t x = 0; x < n; ++x) *o++ = (char)(seq[x] >= 'a' ? seq[x] - 32 : seq[x]);
        *o++ = '\t';
        memcpy(o, qual, n); o += n;
    }
    if (h) {
        memcpy(o, "\tNM:i:", 6); o += 6; o = put_uint(o, (uint64_t)nm);
        memcpy(o, "\tAS:i:", 6); o += 6; o = put_int(o, h->score);
    }
    *o++ = '\n';
    out.resize((size_t)(o - out.data()));
}

void LongMapper::map(const FastqBatch& b, std::vector<char>& out) {
    for (size_t i = 0; i < b.rec.size(); ++i) {
        const int n = (int)b.rec[i].len;
        const uint8_t* s = b.seq(i);
        for (auto& c : code_) c.resize((size_t)n + 64);
        for (int j = 0; j < n; ++j) {
            const uint8_t c = kBases.code[s[j]];
            code_[0][(size_t)j] = c;
            code_[1][(size_t)(n - 1 - j)] = c < 4 ? (uint8_t)(3 - c) : c;
        }
        for (auto& c : code_) memset(c.data() + n, 9, 64);
        find_anchors(n);
        sort_anchors();
        chain();
        Hit best, alt;
        int second = 0, tried = 0, best_chain = 0;
        bool have = false;
        for (const Chain& c : chains_) {
            if (tried >= p_.max_align || (have && c.score < p_.near * chains_[0].score)) break;
            ++tried;
            if (!align_chain(c, n, alt)) continue;
            // Two chains may describe the same locus.
            const bool same = have && alt.rev == best.rev && alt.rs < best.re && best.rs < alt.re;
            if (!have || alt.score > best.score) {
                if (have && !same) second = std::max(second, best.score);
                std::swap(best, alt);
                best_chain = c.count;
                have = true;
            } else if (!same) second = std::max(second, alt.score);
        }
        if (!have) { write(b, i, nullptr, 0, out); continue; }
        // Chains that were not aligned are judged by their chain score.
        if (tried < (int)chains_.size())
            for (size_t x = (size_t)tried; x < chains_.size(); ++x) {
                const Chain& c = chains_[x];
                if (c.rev == best.rev && c.rs < best.re && best.rs < c.re) continue;
                const double r = std::min(1.0, (double)c.score / std::max(1, chains_[0].score));
                second = std::max(second, (int)(best.score * (r < p_.near ? r * 0.98 : r)));
                break;
            }
        int mapq = std::clamp(best.score - second, 0, 60);
        if (best_chain < 4) mapq = std::min(mapq, 10 * best_chain + 5);
        write(b, i, &best, mapq, out);
    }
}
