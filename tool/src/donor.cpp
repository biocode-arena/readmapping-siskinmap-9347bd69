#include "donor.h"
#include <cmath>

void Evidence::append(const Evidence& o) {
    snp.insert(snp.end(), o.snp.begin(), o.snp.end());
    gap.insert(gap.end(), o.gap.begin(), o.gap.end());
    beg.insert(beg.end(), o.beg.begin(), o.beg.end());
    end.insert(end.end(), o.end.begin(), o.end.end());
}

void DonorModel::allocate() {
    blocks_.assign(used_ + 1, Block{});
    cov_.assign((size_t)(used_ + 1) << kBlock, 0);
    set_tables();
}

void DonorModel::set_tables() {
    log_err_ = std::log(p_.err / 3);
    log_ok_ = std::log(1 - p_.err);
    log_ref_ = std::log(1 - p_.hom - p_.het - p_.two);
    log_hom_ = std::log(p_.hom / 3);
    log_het_ = std::log(p_.het / 3);
    log_two_ = std::log(p_.two / 3);
    for (int c = 0; c <= kMaxCov; ++c) {
        const int n[4] = {c, 0, 0, 0};
        double p[4];
        alleles(n, c, 0, p);
        unseen_[c] = (float)p[1];
    }
}

void DonorModel::add_interval(int64_t beg, int64_t end, int sign, int part, int parts) {
    beg = std::max<int64_t>(beg, 0);
    for (int64_t x = beg; x < end;) {
        const int64_t stop = std::min(end, ((x >> kBlock) + 1) << kBlock);
        const uint32_t s = slot(x);
        if (s && (int)(s % (uint32_t)parts) == part) {
            uint16_t* c = &cov_[(size_t)s << kBlock];
            const int a = (int)(x & 127), b = (int)(stop - 1 - (x - a)) + 1;
            for (int i = a; i < b; ++i) c[i] = (uint16_t)(c[i] + sign);
            Block& k = blocks_[s];
            k.touched = true;
            for (Site& t : k.sites) if (t.off >= a && t.off < b) t.stale = true;
        }
        x = stop;
    }
}

DonorModel::Site& DonorModel::site(Block& b, int off) {
    const uint64_t bit = 1ull << (off & 63);
    const int w = off >> 6;
    const int rank = (w ? __builtin_popcountll(b.mask[0]) : 0) + __builtin_popcountll(b.mask[w] & (bit - 1));
    if (!(b.mask[w] & bit)) {
        b.mask[w] |= bit;
        Site s{};
        s.off = (uint8_t)off;
        b.sites.insert(b.sites.begin() + rank, s);
    }
    return b.sites[(size_t)rank];
}

void DonorModel::add_base(int64_t pos, int base, int sign, int part, int parts) {
    const uint32_t s = slot(pos);
    if (!s || (int)(s % (uint32_t)parts) != part) return;
    Block& b = blocks_[s];
    Site& t = site(b, (int)(pos & 127));
    t.ref = ref_[pos];
    t.n[base] = (uint16_t)(t.n[base] + sign);
    t.stale = true;
    b.touched = true;
}

void DonorModel::add_gap(int64_t pos, int len, int sign, int part, int parts) {
    const uint32_t s = slot(pos);
    if (!s || (int)(s % (uint32_t)parts) != part) return;
    for (Gap& g : blocks_[s].gaps) if (g.pos == pos && g.len == len) { g.n = (int16_t)(g.n + sign); return; }
    blocks_[s].gaps.push_back({(uint32_t)pos, (int16_t)len, (int16_t)sign});
}

void DonorModel::refresh_slot(uint32_t s) {
    Block& b = blocks_[s];
    b.touched = false;
    for (Site& t : b.sites) {
        if (!t.stale) continue;
        t.stale = false;
        int n[4], alt = 0;
        for (int x = 0; x < 4; ++x) alt += n[x] = x == t.ref ? 0 : t.n[x];
        const int cov = std::max<int>(cov_[((size_t)s << kBlock) + t.off], alt);
        if (t.ref < 4) n[t.ref] = cov - alt;
        double p[4];
        alleles(n, cov, t.ref, p);
        for (int x = 0; x < 4; ++x) t.p[x] = (float)p[x];
    }
}

void DonorModel::refresh(int part, int parts) {
    for (uint32_t s = part ? (uint32_t)part : (uint32_t)parts; s <= used_; s += (uint32_t)parts) if (blocks_[s].touched) refresh_slot(s);
}

// Posterior over the ten diploid genotypes, summarised as allele probabilities.
// classes: posterior of homozygous alternative, ref/alt and alt/alt.
void DonorModel::alleles(const int n[4], int cov, int ref, double p[4], double* classes) const {
    static const double lh = std::log(0.5);
    static const int A[10] = {0, 1, 2, 3, 0, 0, 0, 1, 1, 2}, B[10] = {0, 1, 2, 3, 1, 2, 3, 2, 3, 3};
    double l[10], top = -1e300;
    for (int g = 0; g < 4; ++g) l[g] = (g == ref ? log_ref_ : log_hom_) + n[g] * log_ok_ + (cov - n[g]) * log_err_;
    for (int g = 4; g < 10; ++g) l[g] = (A[g] == ref || B[g] == ref ? log_het_ : log_two_) + (n[A[g]] + n[B[g]]) * lh + (cov - n[A[g]] - n[B[g]]) * log_err_;
    for (double x : l) top = std::max(top, x);
    double sum = 0, c[3] = {0, 0, 0};
    p[0] = p[1] = p[2] = p[3] = 0;
    for (int g = 0; g < 10; ++g) {
        if (l[g] - top < -25) continue;
        const double w = std::exp(l[g] - top);
        sum += w;
        p[A[g]] += 0.5 * w;
        p[B[g]] += 0.5 * w;
        if (g >= 4) c[A[g] == ref || B[g] == ref ? 1 : 2] += w;
        else if (g != ref) c[0] += w;
    }
    for (int b = 0; b < 4; ++b) p[b] /= sum;
    if (classes) for (int i = 0; i < 3; ++i) classes[i] = c[i] / sum;
}

// Expectation-maximisation of variant and error rates on well covered positions.
void DonorModel::fit_rates() {
    constexpr int kLow = 4;
    double span = 0, bases = 0;
    for (uint16_t c : cov_) if (c >= kLow) { ++span; bases += c; }
    const int high = std::max(60, (int)(3 * bases / std::max(1.0, span)));  // leaves out collapsed sequence
    span = bases = 0;
    for (uint16_t c : cov_) if (c >= kLow && c <= high) { ++span; bases += c; }
    if (span < 5000) { p_ = thin_; set_tables(); return; }
    for (int it = 0; it < 6; ++it) {
        double sum[3] = {0, 0, 0}, bad = 0;
        for (uint32_t s = 1; s <= used_; ++s)
            for (const Site& t : blocks_[s].sites) {
                const int cov = cov_[((size_t)s << kBlock) + t.off];
                if (cov < kLow || cov > high || t.ref > 3) continue;
                int n[4], alt = 0;
                for (int x = 0; x < 4; ++x) alt += n[x] = x == t.ref ? 0 : t.n[x];
                if (alt > cov) continue;
                n[t.ref] = cov - alt;
                double p[4], c[3];
                alleles(n, cov, t.ref, p, c);
                for (int i = 0; i < 3; ++i) sum[i] += c[i];
                bad += (1 - c[0] - c[1] - c[2]) * alt;
            }
        p_.hom = std::clamp((sum[0] + 1) / (span + 1000), 1e-5, 0.05);
        p_.het = std::clamp((sum[1] + 1) / (span + 1000), 1e-5, 0.05);
        p_.two = std::clamp((sum[2] + 0.1) / (span + 1000), 1e-7, 0.05);
        p_.err = std::clamp((bad + 1) / (bases + 100), 0.001, 0.05);
        set_tables();
    }
    double gh = 0, gt = 0;
    for (uint32_t s = 1; s <= used_; ++s)
        for (const Gap& g : blocks_[s].gaps) {
            const int cov = coverage(g.pos);
            if (cov >= kLow && cov <= high && g.n >= 2) (g.n * 4 >= cov * 3 ? gh : gt) += 1;
        }
    p_.gap_hom = std::clamp((gh + 1) / (span + 2000), 1e-5, 0.01);
    p_.gap_het = std::clamp((gt + 1) / (span + 2000), 1e-5, 0.01);
    for (Block& b : blocks_) for (Site& t : b.sites) t.stale = b.touched = true;
}

double DonorModel::gap_allele(int n, int cov) const {
    static const double miss = std::log(0.03), hit = std::log(0.97), spurious = std::log(0.001), clean = std::log(0.999), half = std::log(0.5);
    n = std::min(n, cov);
    const double r = std::log(1 - p_.gap_hom - p_.gap_het) + n * spurious + (cov - n) * clean;
    const double a = std::log(p_.gap_hom) + n * hit + (cov - n) * miss;
    const double h = std::log(p_.gap_het) + cov * half;
    const double t = std::max(r, std::max(a, h));
    const double pr = std::exp(r - t), pa = std::exp(a - t), ph = std::exp(h - t);
    return (pa + 0.5 * ph) / (pr + pa + ph);
}
