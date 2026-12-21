// Long-read (ONT, HiFi) mapping: seed chaining, gap filling, end extension.
#pragma once
#include "align.h"
#include "fastq.h"
#include "index.h"
#include "path_aligner.h"
#include "reference.h"

struct LongParams {
    // Costs for judging finished alignments, phred units.
    int match = 6, mis = 17, gap_open = 13, gap_ext = 4;
    int soft_occ = 64;        // seeds up to this frequency are always used
    int hard_occ = 512;       // limit when a read has too few rarer seeds
    int look_back = 60;       // predecessors examined per anchor
    int max_gap = 8000;       // largest distance bridged between anchors
    int max_align = 6;        // loci aligned base by base
    double near = 0.80;       // chain score relative to the best that warrants alignment
};
LongParams long_params(bool hifi);
SeedParams long_seeds(bool hifi, uint64_t genome);

class LongMapper {
public:
    LongMapper(const Reference& ref, const SeedIndex& idx, const LongParams& p) : ref_(ref), idx_(idx), p_(p) {}
    void map(const FastqBatch& b, std::vector<char>& out);

private:
    struct Chain { int score; int first, count; bool rev; int qs, qe; int64_t rs, re; };  // anchors in chained_
    struct Hit { bool rev = false; int64_t rs = 0, re = 0; int qs = 0, qe = 0; int score = 0; std::vector<uint32_t> ops; };

    void find_anchors(int n);
    void sort_anchors();
    void chain();
    bool align_chain(const Chain& c, int n, Hit& h);
    void fill(const uint8_t* q, int m, const uint8_t* t, int n, std::vector<uint32_t>& ops);
    int extend(const uint8_t* q, int m, const uint8_t* t, int64_t n, bool left, std::vector<uint32_t>& ops, int64_t& tused);
    void judge(Hit& h) const;
    void write(const FastqBatch& b, size_t i, const Hit* h, int mapq, std::vector<char>& out) const;

    const Reference& ref_;
    const SeedIndex& idx_;
    const LongParams p_;
    struct Seed { uint64_t hash; int32_t q; bool rev; uint32_t occ; const uint64_t* ent; };
    std::vector<Seed> seeds_;
    std::vector<uint8_t> code_[2];
    std::vector<uint64_t> anchors_, scratch_, chained_;  // strand << 63 | ref << 31 | oriented read position
    std::vector<int32_t> f_, prev_;
    std::vector<Chain> chains_;
    std::vector<uint8_t> qrev_, trev_;
    std::vector<uint32_t> tmp_;
    PathAligner path_;
};
