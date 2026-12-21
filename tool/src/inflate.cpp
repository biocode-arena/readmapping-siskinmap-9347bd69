#include "inflate.h"
#include <cstring>
#include <fcntl.h>
#include <stdexcept>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

MappedFile::MappedFile(const std::string& path) {
    int fd = open(path.c_str(), O_RDONLY);
    if (fd < 0) throw std::runtime_error("cannot open " + path);
    struct stat sb;
    if (fstat(fd, &sb) == 0 && S_ISREG(sb.st_mode)) {
        size_ = (size_t)sb.st_size;
        if (size_) {
            void* p = mmap(nullptr, size_, PROT_READ, MAP_PRIVATE, fd, 0);
            if (p != MAP_FAILED) {
                data_ = (const uint8_t*)p;
                mapped_ = true;
                madvise(p, size_, MADV_WILLNEED);
            }
        }
    }
    if (!mapped_) {  // pipes, or file systems without mmap
        std::vector<uint8_t> buf;
        size_t n = 0;
        for (;;) {
            if (buf.size() - n < (1u << 20)) buf.resize(buf.size() * 2 + (1u << 20));
            ssize_t r = ::read(fd, buf.data() + n, buf.size() - n);
            if (r < 0) { close(fd); throw std::runtime_error("cannot read " + path); }
            if (r == 0) break;
            n += (size_t)r;
        }
        uint8_t* p = new uint8_t[n + 1];
        memcpy(p, buf.data(), n);
        data_ = p;
        size_ = n;
    }
    close(fd);
}

MappedFile::~MappedFile() {
    if (mapped_) munmap((void*)data_, size_);
    else delete[] data_;
}

namespace {
constexpr size_t kWindow = 32768;
constexpr size_t kChunk = 1u << 18;           // decoded bytes per refill of the window
constexpr size_t kSlack = 320;                // room for overlong copies
constexpr int kLitRoot = 11, kDistRoot = 9;

// Table entry layout (32 bit):
//   bits 0..4   code bits to drop
//   bits 5..7   kind: 0 literal, 1 base+extra, 2 end of block, 3 subtable, 4 invalid, 5 two literals
//   bits 8..12  number of extra bits (kind 1) / subtable index bits (kind 3)
//   bits 13..15 unused
//   bits 16..31 literal(s), base value or subtable offset
enum { kLit = 0, kBase = 1, kEnd = 2, kSub = 3, kBad = 4, kLit2 = 5 };
inline uint32_t entry(int kind, int nbits, int extra, uint32_t v) {
    return (uint32_t)nbits | (uint32_t)kind << 5 | (uint32_t)extra << 8 | v << 16;
}
const uint16_t kLenBase[29] = {3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258};
const uint8_t kLenExtra[29] = {0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0};
const uint16_t kDistBase[30] = {1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577};
const uint8_t kDistExtra[30] = {0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13};

inline uint64_t load64(const uint8_t* p) { uint64_t v; memcpy(&v, p, 8); return v; }
inline uint32_t reverse_bits(uint32_t c, int n) {
    uint32_t r = 0;
    for (int i = 0; i < n; ++i) r |= ((c >> i) & 1u) << (n - 1 - i);
    return r;
}
}  // namespace

ByteSource::ByteSource(const uint8_t* data, size_t size, std::string name)
    : in_(data), end_(data + size), begin_(data), name_(std::move(name)) {
    gz_ = size >= 2 && data[0] == 0x1f && data[1] == 0x8b;
    if (gz_) {
        win_.resize(kWindow + kChunk + kSlack);
        wr_ = rd_ = kWindow;
        uint8_t l[288];
        for (int i = 0; i < 288; ++i) l[i] = i < 144 ? 8 : i < 256 ? 9 : i < 280 ? 7 : 8;
        build(fixed_lit_, l, 288, kLitRoot, false);
        uint8_t d[32];
        memset(d, 5, sizeof d);
        build(fixed_dist_, d, 32, kDistRoot, true);
    }
}

void ByteSource::fail(const char* what) const {
    throw std::runtime_error(name_ + ": corrupt gzip stream (" + what + ")");
}

uint32_t ByteSource::take(int n) {
    refill();
    if (nbits_ < n) fail("truncated");
    uint32_t v = (uint32_t)(bits_ & ((1ull << n) - 1));
    bits_ >>= n;
    nbits_ -= n;
    return v;
}

void ByteSource::align_byte() {
    int drop = nbits_ & 7;
    bits_ >>= drop;
    nbits_ -= drop;
    in_ -= nbits_ / 8;  // give whole bytes back
    bits_ = 0;
    nbits_ = 0;
}

bool ByteSource::member_header() {
    // Trailing zero padding after the last member is tolerated.
    while (in_ < end_ && *in_ == 0) ++in_;
    if (in_ >= end_) return false;
    if (end_ - in_ < 18 || in_[0] != 0x1f || in_[1] != 0x8b || in_[2] != 8) fail("bad member header");
    int flg = in_[3];
    const uint8_t* p = in_ + 10;
    if (flg & 4) {
        if (end_ - p < 2) fail("truncated header");
        size_t x = p[0] | p[1] << 8;
        p += 2;
        if ((size_t)(end_ - p) < x) fail("truncated header");
        p += x;
    }
    for (int f = 8; f <= 16; f <<= 1)
        if (flg & f) {
            while (p < end_ && *p) ++p;
            ++p;
        }
    if (flg & 2) p += 2;
    if (p >= end_) fail("truncated header");
    in_ = p;
    member_out_ = 0;
    last_ = false;
    return true;
}

void ByteSource::build(Table& t, const uint8_t* lens, int n, int root, bool is_dist) {
    int count[16] = {0};
    for (int i = 0; i < n; ++i) ++count[lens[i]];
    count[0] = 0;
    int maxlen = 15;
    while (maxlen > 0 && !count[maxlen]) --maxlen;
    uint32_t next[17] = {0}, code = 0;
    int64_t space = 1ll << 15;
    for (int l = 1; l <= 15; ++l) {
        code = (code + (uint32_t)count[l - 1]) << 1;
        next[l] = code;
        space -= (int64_t)count[l] << (15 - l);
    }
    if (space < 0) throw std::runtime_error("corrupt gzip stream (oversubscribed code)");
    t.bits = root;
    t.e.assign((size_t)1 << root, entry(kBad, 1, 0, 0));
    // Longest code below each root prefix decides the subtable width.
    std::vector<uint8_t> need;
    std::vector<uint32_t> codes((size_t)n);
    if (maxlen > root) need.assign((size_t)1 << root, 0);
    for (int i = 0; i < n; ++i) {
        int l = lens[i];
        if (!l) continue;
        codes[(size_t)i] = reverse_bits(next[l]++, l);
        if (l > root) {
            uint8_t& w = need[codes[(size_t)i] & ((1u << root) - 1)];
            if (l - root > w) w = (uint8_t)(l - root);
        }
    }
    for (int i = 0; i < n; ++i) {
        int l = lens[i];
        if (!l) continue;
        uint32_t c = codes[(size_t)i];
        auto make = [&](int nb) {
            if (is_dist) return i < 30 ? entry(kBase, nb, kDistExtra[i], kDistBase[i]) : entry(kBad, nb, 0, 0);
            if (i < 256) return entry(kLit, nb, 0, (uint32_t)i);
            if (i == 256) return entry(kEnd, nb, 0, 0);
            return i < 286 ? entry(kBase, nb, kLenExtra[i - 257], kLenBase[i - 257]) : entry(kBad, nb, 0, 0);
        };
        if (l <= root) {
            for (uint32_t x = c; x < (1u << root); x += 1u << l) t.e[x] = make(l);
        } else {
            uint32_t pre = c & ((1u << root) - 1);
            int w = need[pre];
            if ((t.e[pre] >> 5 & 7) != kSub) {
                uint32_t off = (uint32_t)t.e.size();
                t.e.resize(off + ((size_t)1 << w), entry(kBad, 1, 0, 0));
                t.e[pre] = entry(kSub, root, w, off);
            }
            uint32_t off = t.e[pre] >> 16;
            for (uint32_t x = c >> root; x < (1u << w); x += 1u << (l - root)) t.e[off + x] = make(l - root);
        }
    }
    if (!is_dist) {
        // Fuse two short literals into one lookup.
        std::vector<uint32_t> base(t.e.begin(), t.e.begin() + (1 << root));
        for (uint32_t x = 0; x < (1u << root); ++x) {
            uint32_t a = base[x];
            if ((a >> 5 & 7) != kLit) continue;
            int la = a & 31;
            uint32_t b = base[x >> la];
            int lb = b & 31;
            if ((b >> 5 & 7) == kLit && la + lb <= root)
                t.e[x] = entry(kLit2, la + lb, 0, (a >> 16) | (b >> 16) << 8);
        }
    }
}

void ByteSource::read_dynamic() {
    int hlit = (int)take(5) + 257, hdist = (int)take(5) + 1, hclen = (int)take(4) + 4;
    static const uint8_t order[19] = {16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15};
    uint8_t cl[19] = {0};
    for (int i = 0; i < hclen; ++i) cl[order[i]] = (uint8_t)take(3);
    // Small direct table for the code-length code.
    int count[8] = {0};
    for (int i = 0; i < 19; ++i) ++count[cl[i]];
    count[0] = 0;
    uint32_t next[9] = {0}, code = 0;
    for (int l = 1; l <= 7; ++l) { code = (code + (uint32_t)count[l - 1]) << 1; next[l] = code; }
    uint16_t tab[128];
    memset(tab, 0, sizeof tab);
    for (int i = 0; i < 19; ++i)
        if (cl[i]) {
            uint32_t c = reverse_bits(next[cl[i]]++, cl[i]);
            for (uint32_t x = c; x < 128; x += 1u << cl[i]) tab[x] = (uint16_t)(cl[i] | i << 4);
        }
    uint8_t lens[320 + 140] = {0};
    int n = 0, total = hlit + hdist;
    while (n < total) {
        refill();
        uint16_t t = tab[bits_ & 127];
        int l = t & 15, sym = t >> 4;
        if (!l || l > nbits_) fail("bad code lengths");
        bits_ >>= l;
        nbits_ -= l;
        if (sym < 16) { lens[n++] = (uint8_t)sym; continue; }
        int rep;
        uint8_t v = 0;
        if (sym == 16) {
            if (!n) fail("bad repeat");
            v = lens[n - 1];
            rep = 3 + (int)take(2);
        } else rep = sym == 17 ? 3 + (int)take(3) : 11 + (int)take(7);
        if (n + rep > total) fail("bad repeat");
        while (rep--) lens[n++] = v;
    }
    build(lit_, lens, hlit, kLitRoot, false);
    build(dist_, lens + hlit, hdist, kDistRoot, true);
    cl_ = &lit_;
    cd_ = &dist_;
}

void ByteSource::block_header() {
    last_ = take(1);
    switch (take(2)) {
    case 0: {
        align_byte();
        if (end_ - in_ < 4) fail("truncated");
        uint32_t len = in_[0] | in_[1] << 8, nlen = in_[2] | in_[3] << 8;
        if ((len ^ nlen) != 0xffff) fail("bad stored block");
        in_ += 4;
        stored_left_ = len;
        st_ = kStored;
        break;
    }
    case 1: cl_ = &fixed_lit_; cd_ = &fixed_dist_; st_ = kHuff; break;
    case 2: read_dynamic(); st_ = kHuff; break;
    default: fail("bad block type");
    }
}

// Decode until the window holds `limit` bytes or the input ends.
void ByteSource::run(size_t limit) {
    uint8_t* const w = win_.data();
    while (wr_ < limit && st_ != kDone) {
        if (st_ == kMember) {
            if (!member_header()) { st_ = kDone; break; }
            st_ = kBlock;
        }
        if (st_ == kBlock) block_header();
        if (st_ == kStored) {
            size_t n = std::min(stored_left_, limit - wr_);
            if ((size_t)(end_ - in_) < n) fail("truncated");
            memcpy(w + wr_, in_, n);
            in_ += n;
            wr_ += n;
            member_out_ += n;
            stored_left_ -= n;
            if (!stored_left_) st_ = last_ ? kMember : kBlock;
            if (st_ == kMember) {
                if (end_ - in_ < 8) fail("truncated trailer");
                in_ += 8;
            }
            continue;
        }
        const uint32_t* const lt = cl_->e.data();
        const uint32_t* const dt = cd_->e.data();
        const uint64_t lm = (1u << kLitRoot) - 1, dm = (1u << kDistRoot) - 1;
        uint64_t b = bits_;
        int nb = nbits_;
        const uint8_t* in = in_;
        uint8_t* out = w + wr_;
        uint8_t* const out0 = out;
        uint8_t* const out_lim = w + limit;
        bool eob = false;
        // Fast path: at least 8 readable input bytes, so refills are branch-free.
        while (out < out_lim && !eob) {
            if (end_ - in >= 8) {
                b |= load64(in) << nb;
                in += (63 - nb) >> 3;
                nb |= 56;
            } else {
                while (nb <= 56 && in < end_) { b |= (uint64_t)*in++ << nb; nb += 8; }
            }
            uint32_t e = lt[b & lm];
            int kind = e >> 5 & 7;
            // up to three literal lookups fit into one refill together with nothing else
            if (kind == kLit || kind == kLit2) {
                uint16_t v = (uint16_t)(e >> 16);
                memcpy(out, &v, 2);
                out += 1 + (kind == kLit2);
                b >>= e & 31; nb -= e & 31;
                e = lt[b & lm]; kind = e >> 5 & 7;
                if (kind == kLit || kind == kLit2) {
                    v = (uint16_t)(e >> 16);
                    memcpy(out, &v, 2);
                    out += 1 + (kind == kLit2);
                    b >>= e & 31; nb -= e & 31;
                    e = lt[b & lm]; kind = e >> 5 & 7;
                    if (kind == kLit || kind == kLit2) {
                        v = (uint16_t)(e >> 16);
                        memcpy(out, &v, 2);
                        out += 1 + (kind == kLit2);
                        b >>= e & 31; nb -= e & 31;
                        if (nb < 0) fail("truncated");
                        continue;
                    }
                }
                if (end_ - in >= 8) {
                    b |= load64(in) << nb;
                    in += (63 - nb) >> 3;
                    nb |= 56;
                } else {
                    while (nb <= 56 && in < end_) { b |= (uint64_t)*in++ << nb; nb += 8; }
                }
            }
            if (kind == kSub) {
                b >>= kLitRoot; nb -= kLitRoot;
                e = lt[(e >> 16) + (b & ((1u << (e >> 8 & 31)) - 1))];
                kind = e >> 5 & 7;
            }
            b >>= e & 31; nb -= e & 31;
            if (kind == kLit) { *out++ = (uint8_t)(e >> 16); if (nb < 0) fail("truncated"); continue; }
            if (kind == kEnd) { eob = true; break; }
            if (kind != kBase) fail("bad symbol");
            int x = e >> 8 & 31;
            size_t len = (e >> 16) + (b & ((1u << x) - 1));
            b >>= x; nb -= x;
            uint32_t d = dt[b & dm];
            if ((d >> 5 & 7) == kSub) {
                b >>= kDistRoot; nb -= kDistRoot;
                d = dt[(d >> 16) + (b & ((1u << (d >> 8 & 31)) - 1))];
            }
            if ((d >> 5 & 7) != kBase) fail("bad distance");
            b >>= d & 31; nb -= d & 31;
            x = d >> 8 & 31;
            size_t dist = (d >> 16) + (b & ((1u << x) - 1));
            b >>= x; nb -= x;
            if (nb < 0) fail("truncated");
            if (dist > member_out_ + (size_t)(out - out0) || dist > (size_t)(out - w)) fail("distance too far");
            const uint8_t* s = out - dist;
            uint8_t* const stop = out + len;
            if (dist >= 16) {
                do { memcpy(out, s, 16); out += 16; s += 16; } while (out < stop);
            } else if (dist >= 8) {
                do { memcpy(out, s, 8); out += 8; s += 8; } while (out < stop);
            } else if (dist == 1) {
                memset(out, *s, len);
            } else {
                do *out++ = *s++; while (out < stop);
            }
            out = stop;
        }
        // Normalise the bit buffer (the branch-free refill leaves stray high bits).
        if (nb < 0) fail("truncated");
        if (nb < 64) b &= (1ull << nb) - 1;
        bits_ = b;
        nbits_ = nb;
        in_ = in;
        member_out_ += (size_t)(out - out0);
        wr_ = (size_t)(out - w);
        if (eob) {
            st_ = last_ ? kMember : kBlock;
            if (last_) {
                align_byte();
                if (end_ - in_ < 8) fail("truncated trailer");
                uint32_t isize = in_[4] | in_[5] << 8 | in_[6] << 16 | (uint32_t)in_[7] << 24;
                if (isize != (uint32_t)member_out_) fail("length mismatch");
                in_ += 8;
            }
        }
    }
}

size_t ByteSource::read(uint8_t* out, size_t cap) {
    if (!gz_) {
        size_t n = std::min(cap, (size_t)(end_ - in_));
        memcpy(out, in_, n);
        in_ += n;
        return n;
    }
    size_t done = 0;
    while (done < cap) {
        if (rd_ == wr_) {
            if (st_ == kDone) break;
            if (wr_ >= kWindow + 1 && wr_ > kWindow) {  // slide: keep the last 32 KiB
                memmove(win_.data(), win_.data() + wr_ - kWindow, kWindow);
                wr_ = rd_ = kWindow;
            }
            run(kWindow + kChunk);
            continue;
        }
        size_t n = std::min(cap - done, wr_ - rd_);
        memcpy(out + done, win_.data() + rd_, n);
        rd_ += n;
        done += n;
    }
    return done;
}
