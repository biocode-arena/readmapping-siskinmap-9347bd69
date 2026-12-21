#include "short_mapper.h"
#include <cmath>

namespace {
constexpr int kPadBases = 64;
constexpr int64_t kBias = 1 << 20;  // keeps diagonals before the genome start non-negative
constexpr int kMaxShort = 4000;     // int16 score range
inline float phred_mass(float score) { return std::exp2(score * 0.33219281f); }
inline uint64_t name_hash(const char* s, uint32_t n) {
    uint64_t h = 1469598103934665603ull;
    for (uint32_t i = 0; i < n; ++i) h = (h ^ (uint8_t)s[i]) * 1099511628211ull;
    return h ^ h >> 29;
}
}  // namespace

// ---------------------------------------------------------------- model fit

void PilotStats::merge(const PilotStats& o) {
    for (size_t i = 0; i < insert.size(); ++i) insert[i] += o.insert[i];
    for (int i = 0; i < 64; ++i) { qual_n[i] += o.qual_n[i]; qual_mis[i] += o.qual_mis[i]; }
    columns += o.columns; gap_opens += o.gap_opens; gap_bases += o.gap_bases; pairs += o.pairs;
}

void InsertModel::learn(const std::vector<uint64_t>& hist) {
    uint64_t n = 0;
    for (auto x : hist) n += x;
    // Central range from quantiles, widened to tolerate thin tails.
    size_t q01 = 0, q50 = 0, q99 = 0;
    uint64_t acc = 0;
    for (size_t i = 0; i < hist.size(); ++i) {
        acc += hist[i];
        if (acc * 100 < n) q01 = i;
        if (acc * 2 < n) q50 = i;
        if (acc * 100 < n * 99) q99 = i;
    }
    size_t hi = std::min(hist.size() - 1, q99 + std::max<size_t>(q99 - q50, 50) * 2);
    size_t lo = q01 > (q50 - q01) ? q01 - (q50 - q01) : 0;
    // Kernel smoothing with a bandwidth tied to the spread.
    double sd = std::max(2.0, (double)(q99 - q01) / 4.65);
    double bw = std::max(2.0, 1.06 * sd * std::pow((double)std::max<uint64_t>(n, 10), -0.2));
    int r = (int)(3 * bw);
    std::vector<double> w((size_t)(2 * r + 1)), dens(hi + 1, 0.0);
    double ws = 0;
    for (int i = -r; i <= r; ++i) ws += w[(size_t)(i + r)] = std::exp(-0.5 * i * i / bw / bw);
    for (size_t t = 0; t <= hi; ++t) {
        double s = 0;
        for (int i = -r; i <= r; ++i) {
            int64_t x = (int64_t)t + i;
            if (x >= 0 && x < (int64_t)hist.size()) s += w[(size_t)(i + r)] * (double)hist[(size_t)x];
        }
        dens[t] = s / ws / (double)n;
        if (t >= lo) dens[t] += 0.002 / (double)(hi - lo + 1);
        dens[t] += 0.0002 / (double)(hi + 1);
    }
    double peak = *std::max_element(dens.begin(), dens.end());
    cost.resize(hi + 1);
    for (size_t t = 0; t <= hi; ++t) cost[t] = (int16_t)std::lround(10 * std::log10(peak / dens[t]));
}

ShortParams default_short_params(const Reference& ref) {
    ShortParams p;
    for (int q = 0; q < 64; ++q) {
        double pm = std::min(0.6, std::pow(10.0, -q / 10.0) + 0.012);
        p.score.mis[q] = p.score.match - std::max(1, (int)std::lround(10 * std::log10((1 - pm) / (pm / 3))));
    }
    p.insert.flat(1500);
    double g = 2.0 * (double)ref.bases();
    p.null_score = (int)std::lround(10 * std::log10(g * 100));
    p.improper = 20 + (int)std::lround(10 * std::log10(std::max(1.0, g / 250)));
    return p;
}

void fit_model(const PilotStats& st, ShortParams& p) {
    if (st.columns > 20000) {
        // Shrink each quality bin towards the pooled estimate of its neighbours.
        for (int q = 0; q < 64; ++q) {
            double n = 0, m = 0;
            for (int d = 0; d < 64 && n < 400; ++d) {
                if (q - d >= 0) { n += (double)st.qual_n[q - d]; m += (double)st.qual_mis[q - d]; }
                if (d && q + d < 64) { n += (double)st.qual_n[q + d]; m += (double)st.qual_mis[q + d]; }
            }
            double prior = std::min(0.6, std::pow(10.0, -q / 10.0) + 0.005);
            double pm = std::clamp((m + 4 * prior) / (n + 4), 0.0005, 0.6);
            p.score.mis[q] = p.score.match - std::max(1, (int)std::lround(10 * std::log10((1 - pm) / (pm / 3))));
        }
        double open = ((double)st.gap_opens + 2) / ((double)st.columns + 4000);
        double ext = st.gap_opens ? 1.0 - (double)st.gap_opens / (double)st.gap_bases : 0.5;
        ext = std::clamp((ext * (double)st.gap_opens + 0.5 * 20) / ((double)st.gap_opens + 20), 0.1, 0.7);
        p.score.gap_ext = std::max(1, (int)std::lround(-10 * std::log10(ext)));
        p.score.gap_open = std::clamp((int)std::lround(-10 * std::log10(open / 2 * (1 - ext) / ext)), 16, 45);
    }
    if (st.columns > 200000) {
        // The best fifth of the bases hardly contains sequencing errors: what
        // still differs there is variation.
        double n = 0, m = 0, expected = 0;
        for (int q = 63; q >= 0 && n * 5 < (double)st.columns; --q) {
            n += (double)st.qual_n[q]; m += (double)st.qual_mis[q];
            expected += (double)st.qual_n[q] * std::pow(10.0, -q / 10.0);
        }
        p.divergence = std::clamp((m - expected) / n, 1e-4, 0.05);
        n = m = 0;
        for (int q = kCountQual; q < 64; ++q) { n += (double)st.qual_n[q]; m += (double)st.qual_mis[q]; }
        p.noise = std::clamp(m / n - p.divergence, 0.001, 0.05);
        p.gap_rate = std::clamp((double)st.gap_opens / (double)st.columns, 1e-5, 0.01);
    }
    if (st.pairs >= 100) p.insert.learn(st.insert);
}

// ---------------------------------------------------------------- mapper

ShortMapper::ShortMapper(const Reference& ref, const SeedIndex& idx, const ShortParams& p)
    : ref_(ref), idx_(idx), p_(p), reads_(2 * kGroup), word_(1u << 16, 0) {}

void ShortMapper::reserve(size_t longest) {
    longest = std::min<size_t>(longest, kMaxShort);
    stride_ = (longest + kPadBases + 63) & ~(size_t)63;
    if (code_buf_.size() < stride_ * 4 * kGroup) { code_buf_.resize(stride_ * 4 * kGroup); mis_buf_.resize(stride_ * 4 * kGroup); }
}

// Base codes and mismatch scores of a read in both orientations.
void ShortMapper::encode(Read& r) const {
    const int n = r.len;
    int j = 0;
#ifdef __AVX2__
    // Sixteen bases at a time; buffers have room for whole vectors beyond the read.
    const __m128i letter = _mm_setr_epi8(0, 'A', 0, 'C', 'T', 0, 0, 'G', 0, 0, 0, 0, 0, 0, 0, 0);
    const __m128i number = _mm_setr_epi8(0, 0, 0, 1, 3, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0);
    const __m128i flip = _mm_setr_epi8(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0);
    const __m128i three = _mm_set1_epi8(3), other = _mm_set1_epi8(kReadN), low = _mm_set1_epi8(15);
    __m128i tab[4];
    for (int t = 0; t < 4; ++t) {
        int8_t v[16];
        for (int q = 0; q < 16; ++q) v[q] = (int8_t)std::clamp<int>(p_.score.mis[16 * t + q], -128, 127);
        tab[t] = _mm_loadu_si128((const __m128i*)v);
    }
    for (; j + 16 <= n; j += 16) {
        const __m128i x = _mm_and_si128(_mm_loadu_si128((const __m128i*)(r.seq + j)), _mm_set1_epi8((char)0xdf));
        const __m128i nib = _mm_and_si128(x, low), known = _mm_cmpeq_epi8(x, _mm_shuffle_epi8(letter, nib));
        const __m128i code = _mm_shuffle_epi8(number, nib);
        const __m128i fwd = _mm_blendv_epi8(other, code, known), rev = _mm_blendv_epi8(other, _mm_sub_epi8(three, code), known);
        _mm_storeu_si128((__m128i*)(r.code[0] + j), fwd);
        _mm_storeu_si128((__m128i*)(r.code[1] + n - 16 - j), _mm_shuffle_epi8(rev, flip));
        // Quality to score: four 16-entry tables selected by the upper bits.
        const __m128i q = _mm_min_epu8(_mm_subs_epu8(_mm_loadu_si128((const __m128i*)(r.qual + j)), _mm_set1_epi8(33)), _mm_set1_epi8(63));
        const __m128i ql = _mm_and_si128(q, low), b4 = _mm_slli_epi16(q, 3), b5 = _mm_slli_epi16(q, 2);
        const __m128i m = _mm_blendv_epi8(_mm_blendv_epi8(_mm_shuffle_epi8(tab[0], ql), _mm_shuffle_epi8(tab[1], ql), b4),
                                          _mm_blendv_epi8(_mm_shuffle_epi8(tab[2], ql), _mm_shuffle_epi8(tab[3], ql), b4), b5);
        _mm256_storeu_si256((__m256i*)(r.mis[0] + j), _mm256_cvtepi8_epi16(m));
        _mm256_storeu_si256((__m256i*)(r.mis[1] + n - 16 - j), _mm256_cvtepi8_epi16(_mm_shuffle_epi8(m, flip)));
    }
#endif
    for (; j < n; ++j) {
        const uint8_t c = kBases.code[r.seq[j]];
        const int16_t m = (int16_t)p_.score.mis[std::clamp((int)r.qual[j] - 33, 0, 63)];
        r.code[0][j] = c;
        r.code[1][n - 1 - j] = c < 4 ? (uint8_t)(3 - c) : c;
        r.mis[0][j] = m;
        r.mis[1][n - 1 - j] = m;
    }
}

void ShortMapper::prepare(Read& r, const FastqBatch& f, size_t i, int slot, bool seeds) {
    const FastqRecord& rec = f.rec[i];
    r.name = f.name(i);
    r.name_len = rec.name_len;
    if (r.name_len > 2 && r.name[r.name_len - 2] == '/' && (r.name[r.name_len - 1] == '1' || r.name[r.name_len - 1] == '2')) r.name_len -= 2;
    r.seq = f.seq(i);
    r.qual = f.qual(i);
    r.len = (int)rec.len;
    r.cand.clear();
    r.cigs.clear();
    r.seeds.clear();
    r.best = 0;
    r.truncated = false;
    const int n = r.len;
    uint8_t* base = code_buf_.data() + (size_t)slot * 2 * stride_;
    int16_t* mb = mis_buf_.data() + (size_t)slot * 2 * stride_;
    for (int o = 0; o < 2; ++o) { r.code[o] = base + (size_t)o * stride_; r.mis[o] = mb + (size_t)o * stride_; }
    if (n > kMaxShort) return;
    encode(r);
    for (int o = 0; o < 2; ++o) memset(r.code[o] + n, 9, 32);
    if (!seeds) return;
    for_each_syncmer(r.code[0], 0, n, idx_.params(), [&](uint64_t h, int64_t pos, bool rev) {
        r.seeds.push_back({h, (int32_t)pos, rev, 0, nullptr});
        idx_.prefetch_bucket(h);
    });
}

void ShortMapper::look_up(Read& r) {
    for (auto& s : r.seeds) {
        const auto rg = idx_.bucket_range(s.hash);
        s.ent = rg.b;
        s.occ = (uint32_t)(rg.e - rg.b);  // bucket size for now
        __builtin_prefetch(s.ent);
    }
}

void ShortMapper::collect(Read& r) {
    if (r.seeds.empty()) return;
    uint32_t lowest = 0xffffffffu;  // occurrences of the rarest seed, less one
    bool heavy = false;
    size_t w = 0;
    for (auto& s : r.seeds) {
        const auto rg = idx_.find(s.hash, {s.ent, s.ent + s.occ});
        s.ent = rg.b;
        s.occ = (uint32_t)(rg.e - rg.b);
        heavy |= s.occ > (uint32_t)p_.soft_occ;
        lowest = std::min(lowest, s.occ - 1);  // absent seeds wrap around
        r.seeds[w] = s;
        w += s.occ > 0;
    }
    r.seeds.resize(w);
    if (!w) return;
    uint32_t limit = (uint32_t)p_.soft_occ;
    if (heavy) {
        r.truncated = true;
        if (lowest >= limit) {
            // Only frequent seeds: expand the rarest ones.
            std::stable_sort(r.seeds.begin(), r.seeds.end(), [](const Seed& a, const Seed& b) { return a.occ < b.occ; });
            size_t keep = 0;
            uint64_t sum = 0;
            while (keep < r.seeds.size() && keep < 6 && (keep == 0 || sum + r.seeds[keep].occ <= 4ull * (uint32_t)p_.hard_occ)) sum += r.seeds[keep++].occ;
            r.seeds.resize(keep);
            limit = (uint32_t)p_.hard_occ;
        }
    }
    const int k = idx_.params().k;
    hits_.clear();
    for (auto& s : r.seeds) {
        if (s.occ > (uint32_t)p_.soft_occ && limit == (uint32_t)p_.soft_occ) continue;
        const uint32_t m = std::min(s.occ, limit);
        for (uint32_t i = 0; i < m; ++i) {
            const uint64_t e = s.ent[i];
            const bool rev = SeedIndex::strand(e) != s.rev;
            const int64_t g = (int64_t)SeedIndex::pos(e) - (rev ? r.len - k - s.q : s.q);
            hits_.push_back((uint64_t)rev << 40 | (uint64_t)(g + kBias));
        }
    }
    const size_t n = hits_.size();
    if (n <= 40) {
        for (size_t i = 1; i < n; ++i) {
            uint64_t v = hits_[i];
            size_t j = i;
            while (j && hits_[j - 1] > v) { hits_[j] = hits_[j - 1]; --j; }
            hits_[j] = v;
        }
    } else std::sort(hits_.begin(), hits_.end());

    // Cluster neighbouring diagonals; the most supported diagonal represents each cluster.
    int top = 0;
    for (size_t i = 0; i < n;) {
        size_t j = i, mode = i;
        int mode_n = 0;
        while (j < n && (j == i || hits_[j] - hits_[j - 1] <= 16) && hits_[j] - hits_[i] <= 56) {
            size_t e = j;
            while (e < n && hits_[e] == hits_[j]) ++e;
            if ((int)(e - j) > mode_n) { mode_n = (int)(e - j); mode = j; }
            j = e;
        }
        Cand c{};
        c.rev = hits_[i] >> 40 & 1;
        c.g = (int64_t)(hits_[mode] & ((1ull << 40) - 1)) - kBias;
        c.below = (int16_t)(hits_[mode] - hits_[i]);
        c.above = (int16_t)(hits_[j - 1] - hits_[mode]);
        c.hits = (int32_t)(j - i);
        r.cand.push_back(c);
        top = std::max(top, c.hits);
        i = j;
    }
    // Keep well-supported loci only.
    int floor = std::max(1, (int)(top * 0.3));
    if ((int)r.cand.size() > p_.max_cand) {
        std::vector<int> cnt((size_t)top + 1, 0);
        for (auto& c : r.cand) ++cnt[(size_t)c.hits];
        int acc = 0, h = top;
        while (h > floor && acc + cnt[(size_t)h] <= p_.max_cand) acc += cnt[(size_t)h--];
        if (acc + cnt[(size_t)h] > p_.max_cand && h < top) ++h;
        floor = std::max(floor, h);
    }
    w = 0;
    for (auto& c : r.cand) if (c.hits >= floor) r.cand[w++] = c;
    if ((int)w > 4 * p_.max_cand) { w = (size_t)(4 * p_.max_cand); r.truncated = true; }
    r.cand.resize(w);
    for (auto& c : r.cand) {
        __builtin_prefetch(ref_.seq() + c.g);
        __builtin_prefetch(ref_.seq() + c.g + 64);
    }
}

void ShortMapper::verify(Read& r, Cand& c) {
    const int n = r.len;
    const uint8_t* q = r.code[c.rev];
    const int16_t* mis = r.mis[c.rev];
    const ScoreModel& sm = p_.score;
    c.score = 0;
    c.gapped = false;
    if (c.g < -(int64_t)(Reference::kGap - 128) || c.g + n > (int64_t)ref_.size() + (int64_t)Reference::kGap - 128) return;
    if (mm_.size() < (size_t)n + 1) mm_.resize((size_t)n + 1);
    const int nmm = mismatch_positions(q, ref_.seq() + c.g, n, mm_.data());
    const Segment s = best_segment(mm_.data(), nmm, mis, n, sm.match, sm.end_bonus);
    c.score = s.score; c.qs = s.qs; c.qe = s.qe;
    c.rs = c.g + s.qs; c.re = c.g + s.qe;
    const int clipped = n - (s.qe - s.qs);
    if (clipped) {
        const int ends = (s.qs > 0) + (s.qe < n);
        const int gain = sm.match * clipped + ends * (sm.end_bonus - sm.gap_open - sm.gap_ext);
        const bool plausible = c.below + c.above > 0 || clipped <= 45 || c.hits >= 3;
        if (gain > 0 && ((plausible && s.score + gain > r.best - 40) || r.best < sm.match * n / 2)) {
            // Centre the band on the seed diagonals.
            const bool wide = c.below + c.above > 22;
            const int64_t w0 = c.g + (c.above - c.below) / 2 - (wide ? 32 : 16);
            if (wide) wide_.run(q, mis, n, ref_.seq() + w0, sm, gr_);
            else narrow_.run(q, mis, n, ref_.seq() + w0, sm, gr_);
            if (gr_.ncig && gr_.score > c.score) {
                c.score = gr_.score; c.qs = gr_.qs; c.qe = gr_.qe;
                c.rs = w0 + gr_.rs; c.re = w0 + gr_.re;
                c.gapped = gr_.ncig > 1;
                c.cig_at = (uint32_t)r.cigs.size();
                c.ncig = (uint32_t)gr_.ncig;
                r.cigs.insert(r.cigs.end(), gr_.cig, gr_.cig + gr_.ncig);
            }
        }
    }
    if (c.score > r.best) r.best = c.score;
}

void ShortMapper::drop_duplicates(Read& r) {
    size_t w = 0;
    for (size_t i = 0; i < r.cand.size(); ++i) {
        Cand& c = r.cand[i];
        if (c.score < 60 || c.qe - c.qs < 25) continue;
        bool dup = false;
        for (size_t j = w; j-- > 0 && !dup;) {
            Cand& d = r.cand[j];
            if (d.rev != c.rev || c.g - d.g > 256) break;
            if (d.rs == c.rs || d.re == c.re) {
                if (c.score > d.score) d = c;
                dup = true;
            }
        }
        if (!dup) r.cand[w++] = c;
    }
    r.cand.resize(w);
}

void ShortMapper::verify_all(Read& r) {
    if (r.cand.size() > 1) {
        // Verify the best supported locus first so that hopeless ones skip the gapped kernel.
        size_t b = 0;
        for (size_t i = 1; i < r.cand.size(); ++i) if (r.cand[i].hits > r.cand[b].hits) b = i;
        verify(r, r.cand[b]);
        for (size_t i = 0; i < r.cand.size(); ++i) if (i != b) verify(r, r.cand[i]);
    } else if (!r.cand.empty()) verify(r, r.cand[0]);
    drop_duplicates(r);
    r.best = 0;
    for (auto& c : r.cand) r.best = std::max(r.best, c.score);
}

// Calls f(i, j, template length) for every pair of candidates that face each other.
template <class F>
void ShortMapper::each_proper(const Read& a, const Read& b, F f) {
    const int hi = p_.insert.hi();
    const size_t nb = b.cand.size();
    if (five_.size() < nb) five_.resize(nb);
    for (size_t j = 0; j < nb; ++j) five_[j] = b.cand[j].five(b.len);
    for (size_t i = 0; i < a.cand.size(); ++i) {
        const Cand& x = a.cand[i];
        const int64_t at = x.five(a.len);
        for (size_t j = 0; j < nb; ++j) {
            const int64_t d = five_[j] - at, t = x.rev ? -d : d;
            if (t < 20 || t > hi || x.rev == b.cand[j].rev) continue;
            const int len = insert_len(a, x, b, b.cand[j]);
            if (len >= 0) f(i, j, len);
        }
    }
}

// Template length implied by two placements, or -1 when they do not face each other.
int ShortMapper::insert_len(const Read& a, const Cand& ca, const Read& b, const Cand& cb) const {
    if (ca.rev == cb.rev) return -1;
    const int64_t t = ca.rev ? ca.five(a.len) - cb.five(b.len) : cb.five(b.len) - ca.five(a.len);
    if (t < 20 || t > p_.insert.hi()) return -1;
    if (t > (int64_t)Reference::kGap && ref_.contig_of((uint64_t)std::max<int64_t>(0, ca.rs)) != ref_.contig_of((uint64_t)std::max<int64_t>(0, cb.rs))) return -1;
    return (int)t;
}

// Search for `mate` in the window implied by an anchor placement, voting on
// diagonals with exact 8-mers.
bool ShortMapper::rescue(const Read& anchor, const Cand& c, Read& mate) {
    const int n = mate.len, W = 8;
    if (n < 25 || n > kMaxShort) return false;
    const bool rev = !c.rev;
    const int hi = p_.insert.hi();
    int64_t lo_g, hi_g;  // range of read-start coordinates
    if (!c.rev) { lo_g = c.five(anchor.len) - 8; hi_g = c.five(anchor.len) + hi - n; }
    else { lo_g = c.five(anchor.len) - hi; hi_g = c.five(anchor.len) - n + 8; }
    lo_g = std::max<int64_t>(lo_g, -64);
    hi_g = std::min<int64_t>(hi_g, (int64_t)ref_.size() - n + 64);
    if (hi_g <= lo_g) return false;
    const uint8_t* q = mate.code[rev];
    const uint8_t* t = ref_.seq() + lo_g;
    const int span = (int)(hi_g - lo_g) + n;  // reference bases scanned
    votes_.assign((size_t)(span + n + 16), 0);
    uint32_t x = 0;
    int run = 0;
    for (int i = 0; i < n; ++i) {
        if (q[i] > 3) { run = 0; continue; }
        x = (x << 2 | q[i]) & 0xffff;
        if (++run >= W) word_[x] = (uint16_t)(i - W + 2);
    }
    uint32_t y = 0;
    run = 0;
    uint16_t* v = votes_.data() + n;
    for (int j = 0; j < span; ++j) {
        if (t[j] > 3) { run = 0; continue; }
        y = (y << 2 | t[j]) & 0xffff;
        const int at = word_[y];
        if (++run >= W && at) ++v[j - W + 1 - (at - 1)];
    }
    run = 0;
    for (int i = 0; i < n; ++i) {
        if (q[i] > 3) { run = 0; continue; }
        x = (x << 2 | q[i]) & 0xffff;
        if (++run >= W) word_[x] = 0;
    }
    // Two best diagonals, at least a band apart.
    bool found = false;
    int first = -1000;
    for (int round = 0; round < 2; ++round) {
        int bd = -1, bv = 2;
        for (int d = 0; d <= (int)(hi_g - lo_g); ++d)
            if (v[d] > bv && std::abs(d - first) > 12) { bv = v[d]; bd = d; }
        if (bd < 0) break;
        first = bd;
        Cand m{};
        m.rev = rev;
        m.g = lo_g + bd;
        m.hits = std::max(3, bv);
        bool have = false;
        for (auto& o : mate.cand) if (o.rev == rev && std::llabs(o.g - m.g) <= 16) have = true;
        if (have) continue;
        const int keep = mate.best;
        mate.best = 0;  // judge the rescued locus on its own
        verify(mate, m);
        mate.best = keep;
        if (m.score >= 70 + p_.score.end_bonus && m.qe - m.qs >= 25) {
            bool dup = false;
            for (auto& o : mate.cand)
                if (o.rev == rev && (o.rs == m.rs || o.re == m.re)) { dup = true; if (m.score > o.score) o = m; }
            if (!dup) mate.cand.push_back(m);
            mate.best = std::max(mate.best, m.score);
            found = true;
        }
    }
    return found;
}

Choice ShortMapper::pair_up(Read& a, Read& b) {
    Choice ch;
    if (a.cand.empty() && b.cand.empty()) return ch;
    auto best_proper = [&] {
        int best = -1000000;
        each_proper(a, b, [&](size_t i, size_t j, int t) { best = std::max(best, a.cand[i].score + b.cand[j].score - p_.insert.cost[(size_t)t]); });
        return best;
    };
    int proper = best_proper();
    // Rescue where an anchor could still beat the current best proper pair.
    for (int side = 0; side < 2; ++side) {
        Read &an = side ? b : a, &mt = side ? a : b;
        if (an.cand.empty()) continue;
        const int mate_best = mt.cand.empty() ? p_.score.match * mt.len : mt.best;
        std::vector<std::pair<int, int>> order;
        for (int i = 0; i < (int)an.cand.size(); ++i)
            if (an.cand[(size_t)i].score + mate_best > proper && an.cand[(size_t)i].score > an.best - 40) order.push_back({-an.cand[(size_t)i].score, i});
        if (order.empty()) continue;
        std::sort(order.begin(), order.end());
        if ((int)order.size() > p_.max_rescue) order.resize((size_t)p_.max_rescue);
        for (auto& o : order) {
            const Cand c = an.cand[(size_t)o.second];
            bool has = false;
            for (auto& y : mt.cand) if ((side ? insert_len(a, y, b, c) : insert_len(a, c, b, y)) >= 0) { has = true; break; }
            if (!has) rescue(an, c, mt);
        }
    }

    return choose(a, b);
}

// Best placement of a pair and posterior mapping qualities, from candidate scores.
Choice ShortMapper::choose(Read& a, Read& b) {
    Choice ch;
    const uint64_t salt = name_hash(a.name, a.name_len);
    auto prio = [&](int i, int j) { return (uint32_t)(((uint64_t)(i * 257 + j + 1) * 0x9e3779b97f4a7c15ull ^ salt) * 0xbf58476d1ce4e5b9ull >> 32); };
    if (a.cand.empty() || b.cand.empty()) {
        if (!a.cand.empty()) ch.a = single_choice(a, ch.qa);
        if (!b.cand.empty()) ch.b = single_choice(b, ch.qb);
        return ch;
    }
    // Posterior over all placements of the pair.
    const int ref_score = a.best + b.best;
    const size_t na = a.cand.size(), nb = b.cand.size();
    std::vector<float> ma(na, 0.f), mb(nb, 0.f), pa(na), pb(nb);
    float sa = 0, sb = 0, total = 0;
    int bs = -1000000; uint32_t bp = 0;
    each_proper(a, b, [&](size_t i, size_t j, int t) {
        const int s = a.cand[i].score + b.cand[j].score - p_.insert.cost[(size_t)t];
        const float m = phred_mass((float)(s - ref_score));
        ma[i] += m; mb[j] += m; total += m;
        const uint32_t pr = prio((int)i, (int)j);
        if (s > bs || (s == bs && pr > bp)) { bs = s; bp = pr; ch.a = (int)i; ch.b = (int)j; ch.proper = true; }
    });
    for (size_t i = 0; i < na; ++i) sa += pa[i] = phred_mass((float)(a.cand[i].score - a.best));
    for (size_t j = 0; j < nb; ++j) sb += pb[j] = phred_mass((float)(b.cand[j].score - b.best));
    const float imp = phred_mass((float)-p_.improper);
    if (ref_score - p_.improper > bs) {
        int dummy;
        ch.a = single_choice(a, dummy);
        ch.b = single_choice(b, dummy);
        ch.proper = false;
    }
    total += imp * sa * sb;
    // Null hypothesis: the read stems from sequence that no candidate covers.
    const float na_ = phred_mass((float)(p_.null_score - a.best)) * imp * sb;
    const float nb_ = phred_mass((float)(p_.null_score - b.best)) * imp * sa;
    auto quality = [&](float mine, float null) {
        const float wrong = std::max(0.f, total - mine) + null;
        const float q = -10.f * std::log10(std::max(wrong / (total + null), 1e-6f));
        return std::clamp((int)(q + 0.499f), 0, 60);
    };
    ch.total = std::max(bs, ref_score - p_.improper);
    ch.qa = quality(ma[(size_t)ch.a] + imp * pa[(size_t)ch.a] * sb, na_);
    ch.qb = quality(mb[(size_t)ch.b] + imp * pb[(size_t)ch.b] * sa, nb_);
    return ch;
}

int ShortMapper::single_choice(Read& r, int& mapq) {
    int best = -1;
    uint32_t bp = 0;
    float sum = 0;
    const uint64_t salt = name_hash(r.name, r.name_len);
    for (size_t i = 0; i < r.cand.size(); ++i) {
        const Cand& c = r.cand[i];
        sum += phred_mass((float)(c.score - r.best));
        const uint32_t pr = (uint32_t)(((i + 1) * 0x9e3779b97f4a7c15ull ^ salt) * 0xbf58476d1ce4e5b9ull >> 32);
        if (best < 0 || c.score > r.cand[(size_t)best].score || (c.score == r.cand[(size_t)best].score && pr > bp)) { best = (int)i; bp = pr; }
    }
    if (best < 0) { mapq = 0; return best; }
    const float null = phred_mass((float)(p_.null_score - r.best));
    const float mine = phred_mass((float)(r.cand[(size_t)best].score - r.best));
    const float q = -10.f * std::log10(std::max((sum - mine + null) / (sum + null), 1e-6f));
    mapq = std::clamp((int)(q + 0.499f), 0, 60);
    return best;
}

void ShortMapper::tally(const Read& a, const Read& b, const Choice& ch, PilotStats& st) {
    if (ch.a < 0 || ch.b < 0 || ch.qa < 30 || ch.qb < 30) return;
    if (ch.proper) {
        const int t = insert_len(a, a.cand[(size_t)ch.a], b, b.cand[(size_t)ch.b]);
        if (t >= 0) { ++st.insert[(size_t)std::min<int>(t, (int)st.insert.size() - 1)]; ++st.pairs; }
    }
    for (int side = 0; side < 2; ++side) {
        const Read& r = side ? b : a;
        const Cand& c = r.cand[(size_t)(side ? ch.b : ch.a)];
        const uint8_t *q = r.code[c.rev], *t = ref_.seq();
        int i = c.qs;
        int64_t j = c.rs;
        const uint32_t whole = cig((uint32_t)(c.qe - c.qs), kM);
        const uint32_t* cg = c.gapped ? r.cigs.data() + c.cig_at : &whole;
        const uint32_t nc = c.gapped ? c.ncig : 1;
        for (uint32_t k = 0; k < nc; ++k) {
            const int len = (int)(cg[k] >> 4);
            const uint32_t op = cg[k] & 15;
            if (op == kM) {
                for (int x = 0; x < len; ++x, ++i, ++j) {
                    const int qv = std::clamp((c.rev ? r.qual[r.len - 1 - i] : r.qual[i]) - 33, 0, 63);
                    ++st.qual_n[qv];
                    st.qual_mis[qv] += q[i] != t[j];
                }
                st.columns += (uint64_t)len;
            } else {
                ++st.gap_opens;
                st.gap_bases += (uint64_t)len;
                if (op == kI) i += len; else j += len;
            }
        }
    }
}

// ---------------------------------------------------------------- output

void ShortMapper::write_record(const Read& r, const Cand* c, int flag, int mapq, const Read* mate, const Cand* mc, int64_t tlen, std::vector<char>& out) {
    const size_t at = out.size();
    size_t ref_name = 64;
    const std::vector<Contig>& ctg = ref_.contigs();
    const int ci = c ? ref_.contig_of((uint64_t)std::max<int64_t>(0, c->rs)) : -1;
    const int mi = mc ? ref_.contig_of((uint64_t)std::max<int64_t>(0, mc->rs)) : -1;
    if (ci >= 0) ref_name += ctg[(size_t)ci].name.size();
    if (mi >= 0) ref_name += 2 * ctg[(size_t)mi].name.size();
    out.resize(at + r.name_len + (size_t)r.len * 2 + ref_name + 16ull * (c && c->gapped ? c->ncig : 1) + 160);
    char* o = out.data() + at;
    memcpy(o, r.name, r.name_len); o += r.name_len; *o++ = '\t';
    o = put_uint(o, (uint64_t)flag); *o++ = '\t';
    auto put_name = [&](int i) { memcpy(o, ctg[(size_t)i].name.data(), ctg[(size_t)i].name.size()); o += ctg[(size_t)i].name.size(); };
    int nm = 0;
    if (c) {
        put_name(ci); *o++ = '\t';
        o = put_uint(o, (uint64_t)(c->rs - (int64_t)ctg[(size_t)ci].start + 1)); *o++ = '\t';
        o = put_uint(o, (uint64_t)mapq); *o++ = '\t';
        if (c->qs) { o = put_uint(o, (uint64_t)c->qs); *o++ = 'S'; }
        const uint32_t whole = cig((uint32_t)(c->qe - c->qs), kM);
        const uint32_t* cg = c->gapped ? r.cigs.data() + c->cig_at : &whole;
        const uint32_t nc = c->gapped ? c->ncig : 1;
        const uint8_t *q = r.code[c->rev] + c->qs, *t = ref_.seq() + c->rs;
        for (uint32_t k = 0; k < nc; ++k) {
            const uint32_t len = cg[k] >> 4, op = cg[k] & 15;
            o = put_uint(o, len);
            *o++ = "MID"[op];
            if (op == kM) { for (uint32_t x = 0; x < len; ++x) nm += q[x] != t[x]; q += len; t += len; }
            else { nm += (int)len; if (op == kI) q += len; else t += len; }
        }
        if (c->qe < r.len) { o = put_uint(o, (uint64_t)(r.len - c->qe)); *o++ = 'S'; }
        *o++ = '\t';
    } else if (mc) {  // unmapped read placed at its mate
        put_name(mi); *o++ = '\t';
        o = put_uint(o, (uint64_t)(mc->rs - (int64_t)ctg[(size_t)mi].start + 1));
        memcpy(o, "\t0\t*\t", 5); o += 5;
    } else { memcpy(o, "*\t0\t0\t*\t", 8); o += 8; }
    if (mate && (mc || c)) {
        const Cand* m = mc ? mc : c;
        const int mm = mc ? mi : ci;
        if (!c || mm == ci) *o++ = '='; else put_name(mm);
        *o++ = '\t';
        o = put_uint(o, (uint64_t)(m->rs - (int64_t)ctg[(size_t)mm].start + 1)); *o++ = '\t';
        o = put_int(o, tlen); *o++ = '\t';
    } else { memcpy(o, "*\t0\t0\t", 6); o += 6; }
    if (c && c->rev) {
        for (int i = r.len; i-- > 0;) *o++ = kBases.comp[r.seq[i]];
        *o++ = '\t';
        for (int i = r.len; i-- > 0;) *o++ = (char)r.qual[i];
    } else {
        for (int i = 0; i < r.len; ++i) o[i] = (char)(r.seq[i] >= 'a' ? r.seq[i] - 32 : r.seq[i]);
        o += r.len; *o++ = '\t';
        memcpy(o, r.qual, (size_t)r.len); o += r.len;
    }
    if (c) {
        memcpy(o, "\tNM:i:", 6); o += 6; o = put_uint(o, (uint64_t)nm);
        memcpy(o, "\tAS:i:", 6); o += 6; o = put_int(o, c->score);
    }
    *o++ = '\n';
    out.resize((size_t)(o - out.data()));
}

// Trim a placement to the contig holding its centre; false when too little is left.
bool ShortMapper::fit_contig(Read& r, Cand& c) const {
    const Contig& k = ref_.contigs()[(size_t)ref_.contig_of((uint64_t)std::max<int64_t>(0, (c.rs + c.re) / 2))];
    const int64_t lo = (int64_t)k.start, hi = (int64_t)(k.start + k.len);
    if (c.rs >= lo && c.re <= hi) return true;
    if (!c.gapped) {
        if (c.rs < lo) { c.qs += (int)(lo - c.rs); c.rs = lo; }
        if (c.re > hi) { c.qe -= (int)(c.re - hi); c.re = hi; }
        return c.qe - c.qs >= 25;
    }
    std::vector<uint32_t> ops;
    int q = c.qs, qs = -1, qe = -1;
    int64_t t = c.rs, rs = 0, re = 0;
    for (uint32_t i = 0; i < c.ncig; ++i) {
        int len = (int)(r.cigs[c.cig_at + i] >> 4);
        const uint32_t op = r.cigs[c.cig_at + i] & 15;
        if (op == kM) {
            const int skip = (int)std::clamp<int64_t>(lo - t, 0, len), keep = (int)std::clamp<int64_t>(hi - t, 0, len) - skip;
            if (keep > 0) {
                if (qs < 0) { qs = q + skip; rs = t + skip; ops.clear(); }
                ops.push_back(cig((uint32_t)keep, kM));
                qe = q + skip + keep;
                re = t + skip + keep;
            }
            q += len; t += len;
        } else {
            if (qs >= 0) ops.push_back(r.cigs[c.cig_at + i]);
            if (op == kI) q += len; else t += len;
        }
    }
    while (!ops.empty() && (ops.back() & 15) != kM) ops.pop_back();
    if (ops.empty() || qe - qs < 25) return false;
    c.qs = qs; c.qe = qe; c.rs = rs; c.re = re;
    c.cig_at = (uint32_t)r.cigs.size();
    c.ncig = (uint32_t)ops.size();
    r.cigs.insert(r.cigs.end(), ops.begin(), ops.end());
    return true;
}

void ShortMapper::write_pair(Read& a, Read& b, const Choice& ch, std::vector<char>& out) {
    Cand* ca = ch.a >= 0 ? &a.cand[(size_t)ch.a] : nullptr;
    Cand* cb = ch.b >= 0 ? &b.cand[(size_t)ch.b] : nullptr;
    const int qa = ch.qa, qb = ch.qb;
    if (ca && !fit_contig(a, *ca)) ca = nullptr;
    if (cb && !fit_contig(b, *cb)) cb = nullptr;
    int64_t ta = 0;
    bool same = ca && cb && ref_.contig_of((uint64_t)ca->rs) == ref_.contig_of((uint64_t)cb->rs);
    const bool proper = same && ch.proper;
    if (same) {
        const int64_t l = std::min(ca->rs, cb->rs), h = std::max(ca->re, cb->re);
        ta = ca->rs < cb->rs || (ca->rs == cb->rs && !ca->rev) ? h - l : l - h;
    }
    auto flags = [&](const Cand* me, const Cand* ot, int which) {
        return 1 | (proper ? 2 : 0) | (me ? 0 : 4) | (ot ? 0 : 8) | (me && me->rev ? 16 : 0) | (ot && ot->rev ? 32 : 0) | which;
    };
    write_record(a, ca, flags(ca, cb, 64), qa, &b, cb, ta, out);
    write_record(b, cb, flags(cb, ca, 128), qb, &a, ca, -ta, out);
}

void ShortMapper::map(const FastqBatch& fa, const FastqBatch* fb, size_t from, size_t to, std::vector<char>* out, PilotStats* stats,
                      DeferredBatch* later, Evidence* seen) {
    size_t longest = 0;
    for (size_t i = from; i < to; ++i) {
        longest = std::max<size_t>(longest, fa.rec[i].len);
        if (fb) longest = std::max<size_t>(longest, fb->rec[i].len);
    }
    reserve(longest);
    for (size_t g = from; g < to; g += kGroup) {
        const int n = (int)std::min<size_t>(kGroup, to - g), m = fb ? 2 * n : n;
        for (int i = 0; i < n; ++i) {
            if (fb) { prepare(reads_[(size_t)(2 * i)], fa, g + (size_t)i, 2 * i); prepare(reads_[(size_t)(2 * i + 1)], *fb, g + (size_t)i, 2 * i + 1); }
            else prepare(reads_[(size_t)i], fa, g + (size_t)i, i);
        }
        for (int i = 0; i < m; ++i) look_up(reads_[(size_t)i]);
        for (int i = 0; i < m; ++i) collect(reads_[(size_t)i]);
        for (int i = 0; i < m; ++i) verify_all(reads_[(size_t)i]);
        for (int i = 0; i < n; ++i) {
            if (fb) {
                Read &a = reads_[(size_t)(2 * i)], &b = reads_[(size_t)(2 * i + 1)];
                const Choice ch = pair_up(a, b);
                if (stats) tally(a, b, ch, *stats);
                if (later && ch.a >= 0 && ch.b >= 0 && a.cand.size() + b.cand.size() > 2 && std::min(ch.qa, ch.qb) < p_.defer_below && later->bytes < later->quota) {
                    defer(a, b, ch, *later);
                    continue;
                }
                if (seen) {
                    if (ch.a >= 0 && a.cand.size() > 1 && ch.qa >= p_.trust) add_evidence(a, a.cand[(size_t)ch.a], *seen);
                    if (ch.b >= 0 && b.cand.size() > 1 && ch.qb >= p_.trust) add_evidence(b, b.cand[(size_t)ch.b], *seen);
                }
                if (out) write_pair(a, b, ch, *out);
            } else {
                Read& a = reads_[(size_t)i];
                Choice ch;
                ch.a = single_choice(a, ch.qa);
                if (out) {
                    Cand* c = ch.a >= 0 ? &a.cand[(size_t)ch.a] : nullptr;
                    if (c && !fit_contig(a, *c)) c = nullptr;
                    write_record(a, c, c ? (c->rev ? 16 : 0) : 4, ch.qa, nullptr, nullptr, 0, *out);
                }
            }
        }
    }
}

// ---------------------------------------------------------------- refinement

void ShortMapper::defer(const Read& a, const Read& b, const Choice& ch, DeferredBatch& d) {
    d.pairs.emplace_back();
    DeferredBatch::Pair& p = d.pairs.back();
    p.choice = ch;
    for (int m = 0; m < 2; ++m) {
        const Read& r = m ? b : a;
        FastqBatch& t = d.text[m];
        FastqRecord rec;
        rec.name = (uint32_t)t.text.size(); rec.name_len = r.name_len;
        t.text.insert(t.text.end(), r.name, r.name + r.name_len);
        rec.seq = (uint32_t)t.text.size(); rec.len = (uint32_t)r.len;
        t.text.insert(t.text.end(), r.seq, r.seq + r.len);
        rec.qual = (uint32_t)t.text.size();
        t.text.insert(t.text.end(), r.qual, r.qual + r.len);
        t.rec.push_back(rec);
        // Candidates far below the best one cannot win any more.
        const int chosen = m ? ch.b : ch.a;
        for (size_t k = 0; k < r.cand.size(); ++k) {
            if (r.cand[k].score + p_.defer_span < r.best && (int)k != chosen) continue;
            if ((int)k == chosen) (m ? p.choice.b : p.choice.a) = (int)p.cand[m].size();
            p.cand[m].push_back(r.cand[k]);
        }
        p.cigs[m] = r.cigs;
        for (Cand& c : p.cand[m]) {
            c.mis_at = (uint32_t)p.mis[m].size();
            const uint8_t *q = r.code[c.rev], *t = ref_.seq();
            walk(c, r.cigs,
                 [&](int i, int64_t j, int len) {
                     for (int x = 0; x < len; ++x)
                         if (q[i + x] != t[j + x] && q[i + x] < 4 && t[j + x] < 4) {
                             const int at = c.rev ? r.len - 1 - (i + x) : i + x;
                             p.mis[m].push_back({(uint32_t)(j + x), q[i + x], (uint8_t)std::clamp(r.qual[at] - 33, 0, 63)});
                         }
                 },
                 [](int, int64_t, int) {});
            c.nmis = (uint32_t)p.mis[m].size() - c.mis_at;
        }
        p.cand[m].shrink_to_fit();
        p.mis[m].shrink_to_fit();
        d.bytes += r.name_len + 2 * (size_t)r.len + p.cand[m].size() * (sizeof(Cand) + sizeof(int)) + p.mis[m].size() * sizeof(DeferredBatch::Mismatch) + p.cigs[m].size() * 4;
    }
    d.bytes += sizeof(DeferredBatch::Pair) + 128;
}

void ShortMapper::add_evidence(const Read& r, const Cand& c, Evidence& e) const {
    const uint8_t *q = r.code[c.rev], *t = ref_.seq();
    if (c.re - c.rs <= 2 * kEdge) return;
    e.beg.push_back((uint32_t)std::max<int64_t>(0, c.rs + kEdge));
    e.end.push_back((uint32_t)std::max<int64_t>(0, c.re - kEdge));
    walk(c, r.cigs,
         [&](int i, int64_t j, int len) {
             for (int x = 0; x < len; ++x)
                 if (q[i + x] != t[j + x] && q[i + x] < 4 && t[j + x] < 4 && j + x >= c.rs + kEdge && j + x < c.re - kEdge) {
                     const int at = i + x;
                     if ((c.rev ? r.qual[r.len - 1 - at] : r.qual[at]) - 33 >= kCountQual) e.snp.push_back((uint64_t)(j + x) << 2 | q[at]);
                 }
         },
         [&](int, int64_t j, int len) { e.gap.push_back((uint64_t)j << 16 | (uint64_t)(len + 32768)); });
}

Choice ShortMapper::choose(const DeferredBatch& d, size_t i) {
    const DeferredBatch::Pair& p = d.pairs[i];
    for (int m = 0; m < 2; ++m) {
        Read& r = reads_[(size_t)m];
        const FastqRecord& rec = d.text[m].rec[i];
        r.name = d.text[m].name(i);
        r.name_len = rec.name_len;
        r.len = (int)rec.len;
        r.cand = p.cand[m];
        r.best = 0;
        for (size_t k = 0; k < r.cand.size(); ++k) r.best = std::max(r.best, r.cand[k].score = p.tuned[m][k]);
    }
    return choose(reads_[0], reads_[1]);
}

void ShortMapper::write_deferred(DeferredBatch& d, std::vector<char>& out) {
    for (size_t i = 0; i < d.pairs.size(); ++i) {
        DeferredBatch::Pair& p = d.pairs[i];
        reserve(std::max(d.text[0].rec[i].len, d.text[1].rec[i].len));
        for (int m = 0; m < 2; ++m) {
            Read& r = reads_[(size_t)m];
            prepare(r, d.text[m], i, m, false);
            r.cand.swap(p.cand[m]);
            r.cigs.swap(p.cigs[m]);
        }
        // Donor evidence is indirect: keep these reads below plain unique ones.
        Choice ch = p.choice;
        ch.qa = std::min(p_.refined_cap, ch.qa);
        ch.qb = std::min(p_.refined_cap, ch.qb);
        write_pair(reads_[0], reads_[1], ch, out);
    }
}
