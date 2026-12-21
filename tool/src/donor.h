// Donor evidence: alleles seen in confidently placed reads inside repeated
// sequence.  It predicts what a read from each repeat copy should look like and
// lets ambiguous pairs be re-scored against the sampled genome instead of the
// reference alone.
#pragma once
#include "common.h"

// Raw observations from confidently placed reads, in no particular order.
struct Evidence {
    std::vector<uint64_t> snp;       // reference position << 2 | observed base
    std::vector<uint64_t> gap;       // reference position << 16 | (length + 32768), insertions positive
    std::vector<uint32_t> beg, end;  // covered intervals
    void append(const Evidence& o);
};

struct DonorParams {
    // Rates per base of homozygous substitutions, reference/alternative
    // heterozygotes and heterozygotes of two different alternatives.
    double hom = 0.001, het = 0.001, two = 0.0002;
    double divergence() const { return hom + 0.5 * het + two; }  // expected mismatch rate of a read
    double gap_hom = 0.0002, gap_het = 0.0002;
    double err = 0.01;                   // error rate of counted observations
};

// Allele counts over the blocks of the genome that deferred pairs may map to.
class DonorModel {
public:
    static constexpr int kBlock = 7;  // log2 block length
    struct Site { uint16_t n[4]; uint8_t off, ref; bool stale; float p[4]; };  // n[ref] is unused
    struct Gap { uint32_t pos; int16_t len; int16_t n; };
    struct Block {
        uint64_t mask[2] = {0, 0};  // offsets that have a Site
        std::vector<Site> sites;    // ordered by offset
        std::vector<Gap> gaps;
        bool touched = false;
    };

    DonorModel(const uint8_t* ref, uint64_t genome) : ref_(ref), slot_((genome >> kBlock) + 2, 0) {}
    // Register blocks before any evidence is added.
    void cover(int64_t from, int64_t to) {
        for (int64_t b = std::max<int64_t>(from, 0) >> kBlock; b <= std::max<int64_t>(to, 0) >> kBlock; ++b) if (!slot_[(size_t)b]) slot_[(size_t)b] = ++used_;
    }
    void allocate();
    // Dense index of the block holding pos; 0 when it is not registered.
    uint32_t slot(int64_t pos) const { return slot_[(size_t)(std::max<int64_t>(pos, 0) >> kBlock)]; }
    uint32_t slots() const { return used_ + 1; }

    // Updates are applied by `parts` workers, each owning the slots congruent to `part`.
    void add_interval(int64_t beg, int64_t end, int sign, int part, int parts);
    void add_base(int64_t pos, int base, int sign, int part, int parts);
    void add_gap(int64_t pos, int len, int sign, int part, int parts);
    void refresh(int part, int parts);  // recompute probabilities of changed sites
    void refresh_slot(uint32_t s);

    const Block& block(uint32_t s) const { return blocks_[s]; }
    int coverage(int64_t pos) const { return cov_[((size_t)slot(pos) << kBlock) + ((size_t)pos & 127)]; }
    // Starting rates, used as they are when coverage is too thin for fitting.
    void set_rates(const DonorParams& p) { thin_ = p; }
    void fit_rates();
    const DonorParams& params() const { return p_; }

    // Allele probabilities of error-free reads given counts (reference included).
    void alleles(const int n[4], int cov, int ref, double p[4], double* classes = nullptr) const;
    // Probability of a base that differs from a reference allele seen in all cov reads.
    float unseen(int cov) const { return unseen_[std::min(cov, kMaxCov)]; }
    // Probability that a read of this locus carries a gap seen in n of cov reads.
    double gap_allele(int n, int cov) const;

private:
    void set_tables();
    Site& site(Block& b, int off);
    static constexpr int kMaxCov = 63;
    const uint8_t* ref_;
    std::vector<uint32_t> slot_;
    uint32_t used_ = 0;
    std::vector<Block> blocks_;
    std::vector<uint16_t> cov_;
    DonorParams p_, thin_;
    double log_err_ = 0, log_ok_ = 0, log_ref_ = 0, log_hom_ = 0, log_het_ = 0, log_two_ = 0;
    float unseen_[kMaxCov + 1];
};
