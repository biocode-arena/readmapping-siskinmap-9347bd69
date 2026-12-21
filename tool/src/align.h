// Alignment kernels for short reads.  All scores are log-odds against random
// sequence in phred units (10*log10), so posteriors follow directly from them.
#pragma once
#include "common.h"
#ifdef __AVX2__
#include <immintrin.h>
#endif

enum CigarOp : uint32_t { kM = 0, kI = 1, kD = 2, kS = 4 };
inline uint32_t cig(uint32_t len, uint32_t op) { return len << 4 | op; }

struct ScoreModel {
    int match = 6;          // 10*log10(4)
    int mis[64];            // substitution score by base quality (negative)
    int gap_open = 26;      // cost of a gap of length n: gap_open + n*gap_ext
    int gap_ext = 4;
    int end_bonus = 10;     // reward per read end that is aligned instead of clipped
};

// Mismatching positions of q against r; returns their number.
inline int mismatch_positions(const uint8_t* q, const uint8_t* r, int n, uint16_t* out) {
    int m = 0, i = 0;
#ifdef __AVX2__
    for (; i + 32 <= n; i += 32) {
        __m256i a = _mm256_loadu_si256((const __m256i*)(q + i)), b = _mm256_loadu_si256((const __m256i*)(r + i));
        uint32_t x = ~(uint32_t)_mm256_movemask_epi8(_mm256_cmpeq_epi8(a, b));
        while (x) { out[m++] = (uint16_t)(i + __builtin_ctz(x)); x &= x - 1; }
    }
    if (i < n) {  // both buffers are padded
        __m256i a = _mm256_loadu_si256((const __m256i*)(q + i)), b = _mm256_loadu_si256((const __m256i*)(r + i));
        uint32_t x = ~(uint32_t)_mm256_movemask_epi8(_mm256_cmpeq_epi8(a, b)) & (uint32_t)((1ull << (n - i)) - 1);
        while (x) { out[m++] = (uint16_t)(i + __builtin_ctz(x)); x &= x - 1; }
        i = n;
    }
#endif
    for (; i < n; ++i) if (q[i] != r[i]) out[m++] = (uint16_t)i;
    return m;
}

struct Segment { int score, qs, qe; };

// Best-scoring gap-free segment given the mismatch list.
inline Segment best_segment(const uint16_t* mm, int nmm, const int16_t* mis, int n, int match, int bonus) {
    Segment best{0, 0, 0};
    int cur = bonus, from = 0, last = 0;
    for (int i = 0; i < nmm; ++i) {
        const int p = mm[i];
        cur += match * (p - last);
        if (cur > best.score && p > from) best = {cur, from, p};
        cur += mis[p];
        last = p + 1;
        if (cur <= 0) { cur = 0; from = last; }
    }
    cur += match * (n - last) + bonus;
    if (cur > best.score && n > from) best = {cur, from, n};
    return best;
}

struct GappedResult {
    int score = 0, qs = 0, qe = 0;
    int rs = 0, re = 0;  // reference span relative to the window start
    int ncig = 0;
    uint32_t cig[96];    // without clips; ncig == 0 when the path is unusable
};

// Sixteen or thirty-two 16-bit lanes built from 256-bit vectors.
struct Lanes16 {
    typedef int16_t R __attribute__((vector_size(32)));
    typedef int16_t RU __attribute__((vector_size(32), aligned(2), may_alias));
    static constexpr int kLanes = 16;
    R v;
    static Lanes16 load(const int16_t* p) { return {*(const RU*)p}; }
    static Lanes16 splat(int x) { return {R{} + (int16_t)x}; }
    void store(int16_t* p) const { *(RU*)p = v; }
    friend Lanes16 operator+(Lanes16 a, Lanes16 b) { return {a.v + b.v}; }
    friend Lanes16 operator-(Lanes16 a, Lanes16 b) { return {a.v - b.v}; }
    friend Lanes16 operator|(Lanes16 a, Lanes16 b) { return {a.v | b.v}; }
    friend Lanes16 operator&(Lanes16 a, Lanes16 b) { return {a.v & b.v}; }
    friend Lanes16 operator==(Lanes16 a, Lanes16 b) { return {(R)(a.v == b.v)}; }
    friend Lanes16 operator>(Lanes16 a, Lanes16 b) { return {(R)(a.v > b.v)}; }
    static Lanes16 pick(Lanes16 m, Lanes16 a, Lanes16 b) { return {(R)(m.v ? a.v : b.v)}; }
    static R up1(R x, R below) { return __builtin_shufflevector(x, below, 31, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14); }
    static R down1(R x, R above) { return __builtin_shufflevector(x, above, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16); }
    // Move every lane one position up or down, filling from f.
    static Lanes16 up(Lanes16 x, Lanes16 f) { return {up1(x.v, f.v)}; }
    static Lanes16 down(Lanes16 x, Lanes16 f) { return {down1(x.v, f.v)}; }
};
struct Lanes32 {
    static constexpr int kLanes = 32;
    Lanes16 a, b;
    static Lanes32 load(const int16_t* p) { return {Lanes16::load(p), Lanes16::load(p + 16)}; }
    static Lanes32 splat(int x) { return {Lanes16::splat(x), Lanes16::splat(x)}; }
    void store(int16_t* p) const { a.store(p); b.store(p + 16); }
    friend Lanes32 operator+(Lanes32 x, Lanes32 y) { return {x.a + y.a, x.b + y.b}; }
    friend Lanes32 operator-(Lanes32 x, Lanes32 y) { return {x.a - y.a, x.b - y.b}; }
    friend Lanes32 operator|(Lanes32 x, Lanes32 y) { return {x.a | y.a, x.b | y.b}; }
    friend Lanes32 operator&(Lanes32 x, Lanes32 y) { return {x.a & y.a, x.b & y.b}; }
    friend Lanes32 operator==(Lanes32 x, Lanes32 y) { return {x.a == y.a, x.b == y.b}; }
    friend Lanes32 operator>(Lanes32 x, Lanes32 y) { return {x.a > y.a, x.b > y.b}; }
    static Lanes32 pick(Lanes32 m, Lanes32 x, Lanes32 y) { return {Lanes16::pick(m.a, x.a, y.a), Lanes16::pick(m.b, x.b, y.b)}; }
    static Lanes32 up(Lanes32 x, Lanes32 f) { return {{Lanes16::up1(x.a.v, f.a.v)}, {Lanes16::up1(x.b.v, x.a.v)}}; }
    static Lanes32 down(Lanes32 x, Lanes32 f) { return {{Lanes16::down1(x.a.v, x.b.v)}, {Lanes16::down1(x.b.v, f.a.v)}}; }
};

// Banded affine alignment over anti-diagonals.  Cell (i, j) has diagonal
// j - i in [0, 2*lanes); every vector holds the cells of one anti-diagonal.
// Local with a bonus for reaching either read end.
template <class V>
class BandAligner {
    static constexpr int Lanes = V::kLanes;
    std::vector<int16_t> q_, mis_, start_, stop_, t_;
    std::vector<int16_t> dir_;

public:
    static constexpr int kBand = 2 * Lanes;
    // q: oriented read codes, mis: substitution scores by read position,
    // t: reference codes at the window start (at least n + kBand readable).
    void run(const uint8_t* q, const int16_t* mis, int n, const uint8_t* t, const ScoreModel& sm, GappedResult& out) {
        const int pad = kBand + 2;
        const size_t need = (size_t)(n + 2 * pad);
        if (q_.size() < need) { q_.resize(need); mis_.resize(need); start_.resize(need); stop_.resize(need); }
        if (t_.size() < need + kBand) t_.resize(need + kBand);
        const int steps = 2 * n + kBand;
        if (dir_.size() < (size_t)steps * Lanes) dir_.resize((size_t)steps * Lanes);
        // Reversed read: slot x holds read prefix length i = n - (x - pad).
        for (size_t x = 0; x < need; ++x) {
            const int i = n - ((int)x - pad);
            const bool base = i >= 1 && i <= n;
            q_[x] = base ? q[i - 1] : 9;
            mis_[x] = base ? mis[i - 1] : -1000;
            start_[x] = (int16_t)(i == 0 ? sm.end_bonus : 0);
            stop_[x] = (int16_t)(i == n ? sm.end_bonus : i > n || i < 1 ? -8000 : 0);
        }
        for (int j = 0; j < n + kBand; ++j) t_[(size_t)j + 1] = t[j];  // t_[j] = base consumed when reaching j
        t_[0] = 8;
        for (size_t j = (size_t)(n + kBand) + 1; j < t_.size(); ++j) t_[j] = 8;

        const V ninf = V::splat(-16000), match = V::splat(sm.match), go = V::splat(sm.gap_open), ge = V::splat(sm.gap_ext);
        const V one = V::splat(1), two = V::splat(2), three = V::splat(3), four = V::splat(4), eight = V::splat(8), zero = V::splat(0);
        V h1 = ninf, h2 = ninf, e1 = ninf, f1 = ninf, vbest = zero, vat = V::splat(-1);
        for (int s = 0; s < steps; ++s) {
            const int p = s & 1, i0 = (s - p) / 2;
            if (i0 > n + pad) break;
            const int rev = pad + n - i0;
            const V sc = V::pick(V::load(&q_[0] + rev) == V::load(&t_[0] + (s + p) / 2), match, V::load(&mis_[0] + rev));
            V hl, el, hu, fu;
            if (p) { hl = h1; el = e1; hu = V::down(h1, ninf); fu = V::down(f1, ninf); }
            else { hl = V::up(h1, ninf); el = V::up(e1, ninf); hu = h1; fu = f1; }
            const V eo = hl - go, fo = hu - go;
            const V eext = el > eo, fext = fu > fo;
            const V e = V::pick(eext, el, eo) - ge, f = V::pick(fext, fu, fo) - ge;
            V h = h2 + sc;
            V c = e > h, d = V::pick(c, two, one);  // 1 diagonal, 2 deletion, 3 insertion, 0 start
            h = V::pick(c, e, h);
            c = f > h; h = V::pick(c, f, h); d = V::pick(c, three, d);
            const V st = V::load(&start_[0] + rev);
            c = h > st; h = V::pick(c, h, st); d = d & c;
            (d | (eext & four) | (fext & eight)).store(&dir_[(size_t)s * Lanes]);
            const V tot = h + V::load(&stop_[0] + rev);
            c = tot > vbest; vbest = V::pick(c, tot, vbest); vat = V::pick(c, V::splat(s), vat);
            h2 = h1; h1 = h; e1 = e; f1 = f;
        }
        int16_t best[Lanes], at[Lanes];
        vbest.store(best);
        vat.store(at);
        out.score = 0; out.ncig = 0;
        int lane = -1;
        for (int l = 0; l < Lanes; ++l) if (best[l] > out.score) { out.score = best[l]; lane = l; }
        if (lane < 0) return;
        int s = at[lane], l = lane;
        int i = (s - (s & 1)) / 2 - l, j = (s + (s & 1)) / 2 + l;
        out.qe = i; out.re = j;
        int nc = 0, state = 0;
        uint32_t rev[96];
        auto push = [&](uint32_t op) {
            if (nc && (rev[nc - 1] & 15) == op) rev[nc - 1] += 16;
            else { if (nc == 96) return false; rev[nc++] = cig(1, op); }
            return true;
        };
        bool ok = true;
        while (ok) {
            const int dg = j - i;
            s = i + j;
            const int x = dir_[(size_t)s * Lanes + (size_t)(dg >> 1)];
            if (state == 0) {
                const int k = x & 3;
                if (k == 0) break;
                if (k == 1) { ok = push(kM); --i; --j; continue; }
                state = k;
            }
            if (state == 2) { ok = push(kD); --j; if (!(x & 4)) state = 0; }
            else { ok = push(kI); --i; if (!(x & 8)) state = 0; }
            if (i < 0 || j < 0) ok = false;
        }
        if (!ok) return;
        out.qs = i; out.rs = j;
        out.ncig = nc;
        for (int k = 0; k < nc; ++k) out.cig[k] = rev[nc - 1 - k];
    }
};
