#include "path_aligner.h"

bool PathAligner::align(const uint8_t* q, int m, const uint8_t* t, int n, bool free_end, int dmin, int dmax, const Cost& c,
                        std::vector<uint32_t>& ops, int& qend, int& tend) {
    constexpr int kLow = -20000;
    const int lo = -((std::max(0, -dmin) + 1) / 2 * 2);  // even, <= dmin
    const int width = std::max(dmax, 0) - lo + 1;
    const int nl = (width / 2 + L) / L * L;               // cells per anti-diagonal
    const int steps = m + n + 1, pad = nl + 8 - lo;
    // Sequences as 16-bit lanes; the read is reversed so that lanes run forward.
    // q_[x] holds base i-1 for i = m + pad - x, t_[x] holds base j-1 for j = x - pad.
    q_.assign((size_t)(m + 2 * pad + nl), 9);
    t_.assign((size_t)(n + 2 * pad + nl), 8);
    for (int i = 1; i <= m; ++i) q_[(size_t)(m + pad - i)] = q[i - 1];
    for (int j = 1; j <= n; ++j) t_[(size_t)(j + pad)] = t[j - 1];
    if (free_end) {
        qi_.assign(q_.size(), -5000);
        ti_.assign(t_.size(), -5000);
        for (int i = 0; i <= m; ++i) qi_[(size_t)(m + pad - i)] = (int16_t)(i == m ? c.bonus : 0);
        for (int j = 0; j <= n; ++j) ti_[(size_t)(j + pad)] = 0;
    }
    for (auto& b : buf_) b.assign((size_t)(nl + 2 * L), kLow);
    int16_t *h2 = &buf_[0][L], *h1 = &buf_[1][L], *h0 = &buf_[2][L], *e1 = &buf_[3][L], *e0 = &buf_[4][L], *f1 = &buf_[5][L], *f0 = &buf_[6][L];
    if (dir_.size() < (size_t)steps * (size_t)nl) dir_.resize((size_t)steps * (size_t)nl);
    h1[-lo / 2] = 0;
    dir_[(size_t)(-lo / 2)] = 0;
    int best = free_end ? (m == 0 ? c.bonus : 0) : kLow, bs = 0, bl = -lo / 2;
    const V low = splat(kLow), match = splat(c.match), mis = splat(-c.mis), open = splat(c.open), ext = splat(c.ext);
    for (int s = 1; s < steps; ++s) {
        const int p = s & 1, i0 = (s - p - lo) / 2, j0 = (s + p + lo) / 2;  // lane l: i = i0 - l, j = j0 + l
        const int16_t* qv = &q_[0] + (m + pad - i0);
        const int16_t* tv = &t_[0] + (j0 + pad);
        int16_t* dv = &dir_[(size_t)s * (size_t)nl];
        // Lanes that can hold cells inside the matrix.
        const int from = std::max(0, std::max(i0 - m, -j0)) / L * L, to = std::min(nl, std::min(i0, n - j0) + 1);
        V vb = splat(best);
        bool better = false;
        for (int l = from; l < to; l += L) {
            const V dg = load(h2 + l) + (load(qv + l) == load(tv + l) ? match : mis);
            const V hl = load(h1 + l - 1 + p), el = load(e1 + l - 1 + p), hu = load(h1 + l + p), fu = load(f1 + l + p);
            const V eo = hl - open, fo = hu - open;
            const V ex = el > eo, fx = fu > fo;
            V e = (ex ? el : eo) - ext, f = (fx ? fu : fo) - ext;
            e = e > low ? e : low;
            f = f > low ? f : low;
            V h = dg, d = splat(1);
            V g = e > h; h = g ? e : h; d = g ? splat(2) : d;
            g = f > h; h = g ? f : h; d = g ? splat(3) : d;
            h = h > low ? h : low;
            store(h0 + l, h); store(e0 + l, e); store(f0 + l, f);
            store(dv + l, d | (ex & splat(4)) | (fx & splat(8)));
            if (free_end) {
                const V tot = h + load(&qi_[0] + (m + pad - i0) + l) + load(&ti_[0] + (j0 + pad) + l);
                const V gt = tot > vb;
                int64_t any[4];
                memcpy(any, &gt, sizeof any);
                if (any[0] | any[1] | any[2] | any[3]) {
                    better = true;
                    for (int x = 0; x < L; ++x) if (tot[x] > best) { best = tot[x]; bs = s; bl = l + x; }
                    vb = splat(best);
                }
            }
        }
        (void)better;
        // Cells skipped above must not leak stale values into later diagonals.
        if (from) { store(h0 + from - L, low); store(e0 + from - L, low); store(f0 + from - L, low); }
        const int stop = from + (std::max(0, to - from) + L - 1) / L * L;
        if (stop < nl) { store(h0 + stop, low); store(e0 + stop, low); store(f0 + stop, low); }
        std::swap(e1, e0);
        std::swap(f1, f0);
        int16_t* x = h2; h2 = h1; h1 = h0; h0 = x;
    }
    int i, j;
    if (free_end) {
        const int p = bs & 1;
        i = (bs - p - lo) / 2 - bl;
        j = (bs + p + lo) / 2 + bl;
    } else {
        i = m; j = n;
        const int dg = n - m - lo;
        if (dg < 0 || dg / 2 >= nl) return false;
        if (m + n > 0 && h1[dg >> 1] <= kLow + 2000) return false;
    }
    qend = i;
    tend = j;
    const size_t base = ops.size();
    auto push = [&](uint32_t op) {
        if (ops.size() > base && (ops.back() & 15) == op) ops.back() += 16;
        else ops.push_back(cig(1, op));
    };
    int state = 0;
    while (i > 0 || j > 0) {
        if (i < 0 || j < 0) { ops.resize(base); return false; }
        const int dg = j - i - lo;
        if (dg < 0 || dg / 2 >= nl) { ops.resize(base); return false; }
        const int x = dir_[(size_t)(i + j) * (size_t)nl + (size_t)(dg >> 1)];
        if (state == 0) {
            const int k = x & 3;
            if (k == 1) { push(kM); --i; --j; continue; }
            if (k == 0) { ops.resize(base); return false; }
            state = k;
        }
        if (state == 2) { push(kD); --j; if (!(x & 4)) state = 0; }
        else { push(kI); --i; if (!(x & 8)) state = 0; }
    }
    std::reverse(ops.begin() + (ptrdiff_t)base, ops.end());
    return true;
}
