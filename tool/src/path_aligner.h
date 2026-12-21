// Banded affine alignment from a fixed start cell, over anti-diagonals.  Used to
// close the gaps between chained seeds and to extend chains to the read ends.
#pragma once
#include "align.h"

class PathAligner {
public:
    struct Cost { int match = 2, mis = 4, open = 4, ext = 2, bonus = 10; };
    static constexpr int kMaxSide = 8200;
    // Aligns q[0..m) to t[0..n) starting at (0, 0).  With free_end the path may
    // stop anywhere (best score wins, reaching i == m earns `bonus`); otherwise
    // it ends at (m, n).  Diagonals j - i in [dmin, dmax] are explored.
    // Appends run-length operations to ops; false when no path exists.
    bool align(const uint8_t* q, int m, const uint8_t* t, int n, bool free_end, int dmin, int dmax, const Cost& c,
               std::vector<uint32_t>& ops, int& qend, int& tend);

private:
    static constexpr int L = 16;
    typedef int16_t V __attribute__((vector_size(L * 2)));
    typedef int16_t VU __attribute__((vector_size(L * 2), aligned(2), may_alias));
    static V load(const int16_t* p) { return *(const VU*)p; }
    static void store(int16_t* p, V v) { *(VU*)p = v; }
    static V splat(int x) { return V{} + (int16_t)x; }
    std::vector<int16_t> q_, t_, qi_, ti_, dir_, buf_[7];
};
