// Open-syncmer hash index of the reference.
#pragma once
#include "common.h"
#include "reference.h"
#ifdef __AVX2__
#include <immintrin.h>
#endif

struct SeedParams {
    int k = 21;  // odd seed length
    int s = 17;  // submer length, k - s even; density 1/(k-s+1)
};

// Invertible scrambling of a 2k-bit word.
struct KmerHash {
    uint64_t mask;
    int k;
    explicit KmerHash(int k_ = 21) : mask((1ull << (2 * k_)) - 1), k(k_) {}
    uint64_t operator()(uint64_t x) const {
        x = (x * 0x9e3779b97f4a7c15ull) & mask;
        x ^= x >> k;
        x = (x * 0xd6e8feb86659fd93ull) & mask;
        x ^= x >> k;
        return x;
    }
};
inline uint32_t submer_rank(uint64_t x) { return (uint32_t)(((x ^ 0x2545f4914f6cdd1dull) * 0x9fb21c651e98df25ull) >> 32); }

// Calls emit(hash, start, strand) for each selected seed of codes[from..to).
// A k-mer is selected when its central canonical s-mer has the smallest rank,
// a property of the k-mer alone and symmetric under reverse complement.
template <class Emit>
inline void for_each_syncmer(const uint8_t* c, int64_t from, int64_t to, const SeedParams& sp, Emit emit) {
    const int k = sp.k, s = sp.s, w = k - s + 1, mid = (k - s) / 2;
    const KmerHash hash(k);
    const uint64_t kmask = hash.mask, smask = (1ull << (2 * s)) - 1;
    const int top = 2 * (k - 1), rcs = 2 * (k - s);
    uint64_t f = 0, r = 0;
    // Windows are collected first and emitted in blocks, which keeps the
    // unpredictable selection free of branches.
    constexpr int kBlock = 256;
    struct Pick { uint64_t f, r; int64_t at; } pick[kBlock];
    uint32_t rank[kBlock + 64];
    int filled = 0, picks = 0;
    int run = 0;
    auto flush = [&] {
        for (int x = 0; x < picks; ++x) {
            const bool rev = pick[x].r < pick[x].f;
            emit(hash(rev ? pick[x].r : pick[x].f), pick[x].at, rev);
        }
        picks = 0;
    };
    for (int64_t i = from; i < to; ++i) {
        const uint8_t b = c[i];
        if (b > 3) { run = 0; continue; }
        f = ((f << 2) | b) & kmask;
        r = (r >> 2) | (uint64_t)(3 - b) << top;
        ++run;
        const uint64_t sf = f & smask, sr = r >> rcs;
        if (filled == kBlock + 64) {
            memcpy(rank, rank + kBlock, 64 * sizeof(uint32_t));
            filled = 64;
        }
        rank[filled++] = submer_rank(sf < sr ? sf : sr);
        if (run < k) continue;
        const uint32_t* last = rank + filled - 1;
        uint32_t lo = last[0];
        for (int j = 1; j < w; ++j) lo = std::min(lo, last[-j]);
        pick[picks] = {f, r, i - k + 1};
        picks += last[-mid] == lo;
        if (picks == kBlock) flush();
    }
    flush();
}

class SeedIndex {
public:
    void build(const Reference& ref, SeedParams sp, int threads);
    const SeedParams& params() const { return sp_; }
    // Entries are (hash remainder << 33 | position << 1 | strand), sorted.
    struct Range { const uint64_t* b; const uint64_t* e; };
    uint64_t bucket(uint64_t h) const { return h >> bshift_; }
    void prefetch_bucket(uint64_t h) const { __builtin_prefetch(&off_[bucket(h)]); }
    const uint64_t* bucket_begin(uint64_t h) const { return ent_.p + off_[bucket(h)]; }
    Range bucket_range(uint64_t h) const { return {ent_.p + off_[bucket(h)], ent_.p + off_[bucket(h) + 1]}; }
    Range find(uint64_t h) const { return find(h, bucket_range(h)); }
    Range find(uint64_t h, Range in) const {
        const uint64_t *b = in.b, *e = in.e;
        const uint64_t rem = h & rmask_;
        if (e - b > 16) {
            b = std::lower_bound(b, e, rem << 33);
            e = std::upper_bound(b, e, rem << 33 | 0x1ffffffffull);
            return {b, e};
        }
#ifdef __AVX2__
        if (e - b <= 8) {  // entries are padded, so whole vectors can be read
            const __m256i want = _mm256_set1_epi64x((long long)rem);
            auto equal = [&](const uint64_t* p) {
                return (uint32_t)_mm256_movemask_pd(_mm256_castsi256_pd(_mm256_cmpeq_epi64(_mm256_srli_epi64(_mm256_loadu_si256((const __m256i*)p), 33), want)));
            };
            const uint32_t m = (equal(b) | equal(b + 4) << 4) & ((1u << (e - b)) - 1);
            b += __builtin_ctz(m | 256);
            return {b, b + __builtin_popcount(m)};
        }
#endif
        while (b < e && (*b >> 33) < rem) ++b;
        const uint64_t* q = b;
        while (q < e && (*q >> 33) == rem) ++q;
        return {b, q};
    }
    static uint32_t pos(uint64_t e) { return (uint32_t)(e >> 1); }
    static bool strand(uint64_t e) { return e & 1; }
    uint64_t entries() const { return n_; }
private:
    SeedParams sp_;
    int bshift_ = 0;
    uint64_t rmask_ = 0, n_ = 0;
    RawArray<uint32_t> off_;
    RawArray<uint64_t> ent_;
};
