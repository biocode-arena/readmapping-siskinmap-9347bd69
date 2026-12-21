// Reference genome: one code byte per base, contigs separated by padding.
#pragma once
#include "common.h"

struct Contig { std::string name; uint64_t start; uint64_t len; };

class Reference {
public:
    static constexpr size_t kGap = 512;  // padding before, between and after contigs
    void load(const std::string& path, int threads);
    const uint8_t* seq() const { return seq_.p + kGap; }  // global coordinate 0
    uint64_t size() const { return size_; }               // including padding
    uint64_t bases() const { return bases_; }
    const std::vector<Contig>& contigs() const { return ctg_; }
    // Contig whose sequence (or following padding) contains global position g.
    int contig_of(uint64_t g) const {
        size_t lo = 0, hi = ctg_.size();
        while (hi - lo > 1) { size_t m = (lo + hi) / 2; if (ctg_[m].start <= g) lo = m; else hi = m; }
        return (int)lo;
    }
private:
    RawArray<uint8_t> seq_;
    uint64_t size_ = 0, bases_ = 0;
    std::vector<Contig> ctg_;
};
