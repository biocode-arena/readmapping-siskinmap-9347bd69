#include "reference.h"
#include "inflate.h"
#include <sys/mman.h>

void advise_huge(void* p, size_t bytes) {
#ifdef MADV_HUGEPAGE
    if (bytes >= (8u << 20)) madvise(p, bytes, MADV_HUGEPAGE);
#else
    (void)p; (void)bytes;
#endif
}

namespace {
// One stretch of sequence lines inside a parallel slice of the file.
struct Piece { size_t from, to; uint64_t bases; bool header; };
}

void Reference::load(const std::string& path, int threads) {
    MappedFile file(path);
    std::vector<uint8_t> plain;
    const uint8_t* d = file.data();
    size_t n = file.size();
    if (n >= 2 && d[0] == 0x1f && d[1] == 0x8b) {
        ByteSource src(d, n, path);
        size_t got = 0;
        for (;;) {
            plain.resize(got + (64u << 20));
            size_t r = src.read(plain.data() + got, 64u << 20);
            got += r;
            if (!r) break;
        }
        d = plain.data();
        n = got;
    }
    if (!n) throw std::runtime_error("empty reference " + path);

    // Pass 1: slice at line starts, record headers and count bases.
    size_t slices = std::max<size_t>(1, std::min<size_t>((size_t)threads * 8, n / (256u << 10)));
    std::vector<size_t> cut(slices + 1, n);
    cut[0] = 0;
    for (size_t i = 1; i < slices; ++i) {
        size_t p = std::max(cut[i - 1], n / slices * i);
        const void* e = p < n ? memchr(d + p, '\n', n - p) : nullptr;
        cut[i] = e ? (size_t)((const uint8_t*)e - d) + 1 : n;
    }
    std::vector<std::vector<Piece>> pieces(slices);
    parallel_for(threads, slices, [&](size_t s, int) {
        size_t p = cut[s], end = cut[s + 1];
        auto& v = pieces[s];
        while (p < end) {
            const uint8_t* e = (const uint8_t*)memchr(d + p, '\n', end - p);
            size_t stop = e ? (size_t)(e - d) : end;
            if (d[p] == '>') v.push_back({p, stop, 0, true});
            else {
                size_t q = stop;
                while (q > p && (d[q - 1] == '\r' || d[q - 1] == ' ')) --q;
                if (v.empty() || v.back().header) v.push_back({p, stop, 0, false});
                v.back().to = stop;
                v.back().bases += q - p;
            }
            p = stop + 1;
        }
    });
    uint64_t at = 0;
    std::vector<std::vector<uint64_t>> dest(slices);
    for (size_t s = 0; s < slices; ++s)
        for (auto& pc : pieces[s]) {
            if (pc.header) {
                size_t a = pc.from + 1, b;
                while (a < pc.to && (d[a] == ' ' || d[a] == '\t')) ++a;
                for (b = a; b < pc.to && d[b] > ' ';) ++b;
                if (!ctg_.empty()) at += kGap;
                ctg_.push_back({std::string((const char*)d + a, b - a), at, 0});
            } else if (pc.bases) {
                if (ctg_.empty()) throw std::runtime_error("reference sequence precedes the first header");
                ctg_.back().len += pc.bases;
                bases_ += pc.bases;
            }
            dest[s].push_back(at);
            at += pc.bases;
        }
    if (ctg_.empty()) throw std::runtime_error("no sequences in " + path);
    size_ = at;
    if (size_ >= (1ull << 32) - 4 * kGap) throw std::runtime_error("reference exceeds the 4 Gb limit of the index");
    seq_.alloc(size_ + 2 * kGap);
    uint8_t* out = seq_.p + kGap;

    // Pass 2: encode.
    uint8_t conv[256];
    for (int i = 0; i < 256; ++i) conv[i] = kBases.code[i] < 4 ? kBases.code[i] : (uint8_t)kRefN;
    parallel_for(threads, slices, [&](size_t s, int) {
        for (size_t k = 0; k < pieces[s].size(); ++k) {
            const Piece& pc = pieces[s][k];
            if (pc.header) continue;
            uint8_t* o = out + dest[s][k];
            for (size_t p = pc.from; p < pc.to;) {
                const uint8_t* e = (const uint8_t*)memchr(d + p, '\n', pc.to - p);
                size_t stop = e ? (size_t)(e - d) : pc.to, q = stop;
                while (q > p && (d[q - 1] == '\r' || d[q - 1] == ' ')) --q;
                for (size_t i = p; i < q; ++i) *o++ = conv[d[i]];
                p = stop + 1;
            }
        }
    });
    memset(seq_.p, kPad, kGap);
    for (auto& c : ctg_) memset(out + c.start + c.len, kPad, kGap);
}
