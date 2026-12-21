#include "index.h"

void SeedIndex::build(const Reference& ref, SeedParams sp, int threads) {
    sp_ = sp;
    const uint8_t* seq = ref.seq();
    const uint64_t glen = ref.size();
    const int hbits = 2 * sp.k;
    const double expect = (double)glen / (sp.k - sp.s + 1);
    int lg = 1;
    while ((1ull << lg) < (uint64_t)expect) ++lg;
    int bbits = std::min(hbits, std::max(lg - 1, 8));
    int pbits = std::min(bbits, std::max(std::max(hbits - 31, lg - 15), 4));
    bbits = std::max(bbits, pbits);
    const size_t parts = 1ull << pbits;
    const int pshift = hbits - pbits;
    rmask_ = (1ull << pshift) - 1;
    bshift_ = hbits - bbits;

    // Stage 1: scan slices of the genome into per-slice, per-partition buffers.
    const size_t slices = std::max<uint64_t>(1, std::min<uint64_t>((uint64_t)threads * 4, glen / 65536 + 1));
    struct Buf { uint64_t* p = nullptr; uint32_t n = 0, cap = 0; };
    std::vector<std::vector<Buf>> bufs(slices, std::vector<Buf>(parts));
    parallel_for(threads, slices, [&](size_t s, int) {
        const int64_t a = (int64_t)(glen / slices * s);
        const int64_t b = s + 1 == slices ? (int64_t)glen : (int64_t)(glen / slices * (s + 1));
        auto& bs = bufs[s];
        const uint32_t cap0 = (uint32_t)((double)(b - a) / (sp.k - sp.s + 1) / (double)parts * 1.15) + 16;
        for (auto& x : bs) { x.p = (uint64_t*)malloc(cap0 * 8ull); x.cap = cap0; if (!x.p) throw std::bad_alloc(); }
        // k-mers starting in [a, b)
        for_each_syncmer(seq, a, std::min<int64_t>((int64_t)glen, b + sp.k - 1), sp, [&](uint64_t h, int64_t pos, bool rev) {
            Buf& x = bs[h >> pshift];
            if (x.n == x.cap) {
                x.cap += x.cap / 2 + 16;
                x.p = (uint64_t*)realloc(x.p, x.cap * 8ull);
                if (!x.p) throw std::bad_alloc();
            }
            x.p[x.n++] = (h & rmask_) << 33 | (uint64_t)pos << 1 | (uint64_t)rev;
        });
    });
    std::vector<uint64_t> start(parts + 1, 0);
    for (size_t p = 0; p < parts; ++p) {
        uint64_t c = 0;
        for (size_t s = 0; s < slices; ++s) c += bufs[s][p].n;
        start[p + 1] = start[p] + c;
    }
    n_ = start[parts];
    if (n_ >= (1ull << 32)) throw std::runtime_error("too many seeds for the index");
    ent_.alloc(n_ + 8);
    const size_t per = 1ull << (bbits - pbits);
    off_.alloc((1ull << bbits) + 1);
    const int lshift = pshift - (bbits - pbits) + 33;

    // Stage 2: counting sort inside each partition, then order each bucket.
    parallel_for(threads, parts, [&](size_t p, int) {
        uint32_t* off = off_.p + p * per;
        std::vector<uint32_t> cnt(per + 1, 0);
        for (size_t s = 0; s < slices; ++s)
            for (uint32_t i = 0; i < bufs[s][p].n; ++i) ++cnt[(bufs[s][p].p[i] >> lshift) + 1];
        for (size_t i = 0; i < per; ++i) { cnt[i + 1] += cnt[i]; off[i] = (uint32_t)(start[p] + cnt[i]); }
        uint64_t* out = ent_.p + start[p];
        std::vector<uint32_t> w(cnt.begin(), cnt.end() - 1);
        for (size_t s = 0; s < slices; ++s) {
            Buf& x = bufs[s][p];
            for (uint32_t i = 0; i < x.n; ++i) out[w[x.p[i] >> lshift]++] = x.p[i];
            free(x.p);
        }
        for (size_t i = 0; i < per; ++i) {
            uint64_t *b = out + cnt[i], *e = out + cnt[i + 1];
            if (e - b < 2) continue;
            if (e - b > 24) { std::sort(b, e); continue; }
            for (uint64_t* q = b + 1; q < e; ++q) {
                uint64_t v = *q, *r = q;
                while (r > b && r[-1] > v) { *r = r[-1]; --r; }
                *r = v;
            }
        }
    });
    off_.p[1ull << bbits] = (uint32_t)n_;
}
