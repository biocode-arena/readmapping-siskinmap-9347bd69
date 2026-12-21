// Short-read (Illumina) mapping: seeding, verification, mate rescue, pairing.
#pragma once
#include "align.h"
#include "donor.h"
#include "fastq.h"
#include "index.h"
#include "reference.h"

struct InsertModel {
    std::vector<int16_t> cost;  // phred cost of template length t relative to the mode
    int hi() const { return (int)cost.size() - 1; }
    void flat(int max_len) { cost.assign((size_t)max_len + 1, 0); }
    void learn(const std::vector<uint64_t>& hist);
};

struct ShortParams {
    ScoreModel score;
    InsertModel insert;
    int improper = 70;     // phred cost of an unconstrained mate pair
    int null_score = 94;   // expected best random score, 10*log10(2 * genome * length)
    int soft_occ = 128;    // seeds up to this frequency are always expanded
    int hard_occ = 1024;   // fallback frequency limit for repetitive reads
    int max_cand = 48;
    int max_rescue = 12;
    int defer_below = 30;  // pairs with a mate below this MAPQ are revisited
    int trust = 13;        // minimum MAPQ of reads that contribute donor evidence
    int rounds = 30;       // refinement rounds per trust level
    int defer_span = 90;   // candidates this far below the best are dropped on deferral
    int refined_cap = 45;  // highest MAPQ of reads settled by donor evidence
    // Pilot estimates, zero when unknown: donor divergence, sequencing error of
    // counted bases, and gaps per base.
    double divergence = 0, noise = 0, gap_rate = 0;
};

// Tallies from confidently placed pilot pairs, used to fit the run-time model.
struct PilotStats {
    std::vector<uint64_t> insert = std::vector<uint64_t>(4096, 0);
    uint64_t qual_n[64] = {0}, qual_mis[64] = {0};
    uint64_t columns = 0, gap_opens = 0, gap_bases = 0, pairs = 0;
    void merge(const PilotStats& o);
};
void fit_model(const PilotStats& st, ShortParams& p);
ShortParams default_short_params(const Reference& ref);

constexpr int kEdge = 3;       // aligned bases ignored at either end when collecting alleles
constexpr int kGapFlank = 10;  // aligned bases needed on both sides to judge an indel
constexpr int kCountQual = 18; // base quality of counted alleles

struct Placement {
    int64_t g;             // reference coordinate of oriented read base 0
    int16_t below, above;  // extent of seed diagonals below and above g
    int32_t hits;
    bool rev, gapped;
    int score, qs, qe;
    int64_t rs, re;
    uint32_t cig_at, ncig;
    uint32_t mis_at, nmis;  // mismatch list, filled for deferred pairs
    int64_t five(int len) const { return rev ? re + (len - qe) : rs - qs; }  // unclipped 5' end
};
// Walks aligned columns: run(q, ref, len) for M and gap(q, ref, signed length) for indels.
template <class Run, class Gap>
void walk(const Placement& c, const std::vector<uint32_t>& cigs, Run run, Gap gap) {
    if (!c.gapped) { run(c.qs, c.rs, c.qe - c.qs); return; }
    int q = c.qs;
    int64_t t = c.rs;
    for (uint32_t k = 0; k < c.ncig; ++k) {
        const int len = (int)(cigs[c.cig_at + k] >> 4);
        const uint32_t op = cigs[c.cig_at + k] & 15;
        if (op == kM) { run(q, t, len); q += len; t += len; }
        else if (op == kI) { gap(q, t, len); q += len; }
        else { gap(q, t, -len); t += len; }
    }
}

struct Choice { int a = -1, b = -1; bool proper = false; int qa = 0, qb = 0, total = 0; };

// Ambiguous pairs of one input batch, kept with their candidate placements.
struct DeferredBatch {
    struct Mismatch { uint32_t pos; uint8_t base, qual; };
    struct Pair {
        std::vector<Placement> cand[2];
        std::vector<uint32_t> cigs[2];
        std::vector<Mismatch> mis[2];
        std::vector<int> tuned[2];  // candidate scores under the current donor model
        Choice choice;
    };
    FastqBatch text[2];
    std::vector<Pair> pairs;
    uint64_t index = 0;
    size_t bytes = 0, quota = SIZE_MAX;  // approximate footprint and its limit
};

class ShortMapper {
public:
    ShortMapper(const Reference& ref, const SeedIndex& idx, const ShortParams& p);
    // Maps records [from, to) of a batch (b may be null for single-end input).
    void map(const FastqBatch& a, const FastqBatch* b, size_t from, size_t to, std::vector<char>* out, PilotStats* stats,
             DeferredBatch* later = nullptr, Evidence* seen = nullptr);
    // Best placement of a pair and posterior qualities from candidate scores.
    Choice choose(const DeferredBatch& d, size_t i);
    void write_deferred(DeferredBatch& d, std::vector<char>& out);

private:
    struct Seed { uint64_t hash; int32_t q; bool rev; uint32_t occ; const uint64_t* ent; };
    typedef Placement Cand;
    struct Read {
        const char* name; uint32_t name_len;
        const uint8_t *seq, *qual;
        int len;
        uint8_t* code[2];
        int16_t* mis[2];
        std::vector<Seed> seeds;
        std::vector<Cand> cand;
        int best;              // best single-end score
        bool truncated;        // some seeds were too frequent to expand
        std::vector<uint32_t> cigs;
    };

    void reserve(size_t longest);
    void prepare(Read& r, const FastqBatch& f, size_t i, int slot, bool seeds = true);
    void encode(Read& r) const;
    void defer(const Read& a, const Read& b, const Choice& ch, DeferredBatch& d);
    void add_evidence(const Read& r, const Cand& c, Evidence& e) const;
    void look_up(Read& r);
    void collect(Read& r);
    void verify(Read& r, Cand& c);
    void verify_all(Read& r);
    void drop_duplicates(Read& r);
    bool rescue(const Read& anchor, const Cand& c, Read& mate);
    int insert_len(const Read& a, const Cand& ca, const Read& b, const Cand& cb) const;
    template <class F> void each_proper(const Read& a, const Read& b, F f);
    Choice pair_up(Read& a, Read& b);
    Choice choose(Read& a, Read& b);
    int single_choice(Read& r, int& mapq);
    void tally(const Read& a, const Read& b, const Choice& ch, PilotStats& st);
    bool fit_contig(Read& r, Cand& c) const;
    void write_pair(Read& a, Read& b, const Choice& ch, std::vector<char>& out);
    void write_record(const Read& r, const Cand* c, int flag, int mapq, const Read* mate, const Cand* mc, int64_t tlen, std::vector<char>& out);

    const Reference& ref_;
    const SeedIndex& idx_;
    const ShortParams& p_;
    static constexpr int kGroup = 32;
    std::vector<Read> reads_;
    std::vector<uint8_t> code_buf_;
    std::vector<int16_t> mis_buf_;
    size_t stride_ = 0;
    std::vector<uint64_t> hits_;
    std::vector<int64_t> five_;
    std::vector<uint16_t> mm_;
    std::vector<uint16_t> votes_;
    std::vector<uint16_t> word_;
    BandAligner<Lanes16> narrow_;
    BandAligner<Lanes32> wide_;
    GappedResult gr_;
};
