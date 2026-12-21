// Second pass over ambiguous pairs: donor-aware rounds, then block moves that
// repair stretches assigned to the wrong repeat copy.
#pragma once
#include "donor.h"
#include "short_mapper.h"
#include <memory>

typedef std::vector<std::unique_ptr<DeferredBatch>> DeferredSet;

class PairRefiner {
public:
    PairRefiner(const Reference& ref, const SeedIndex& idx, const ShortParams& p, DeferredSet& set, const Evidence& known, int threads, bool verbose);
    void run();
    // Formats every deferred pair in input order.
    std::vector<char> format();

private:
    typedef DeferredBatch::Pair Pair;
    // A switch point between two repeat copies suggested by disagreeing mates.
    struct Switch {
        int64_t from;    // position on copy A
        int dir;         // side of `from` in question, +1 or -1
        int sign;        // orientation of copy B relative to A
        int64_t shift;   // position on B = shift + sign * position on A
        int64_t extent;  // length of the stretch on A
        int support;
    };
    struct Change { uint32_t pair; Choice from, to; };

    Pair& pair(uint32_t i) { return where_[i].first->pairs[where_[i].second]; }
    int read_len(uint32_t i, int m) const { return (int)where_[i].first->text[m].rec[where_[i].second].len; }
    static int64_t centre(const Placement& c) { return (c.rs + c.re) / 2; }
    static int64_t locus(const Pair& p) { return (centre(p.cand[0][(size_t)p.choice.a]) + centre(p.cand[1][(size_t)p.choice.b])) / 2; }

    void set_rates();
    void load(const Evidence& known);
    void contribute(uint32_t i, const Choice& ch, int trust, int sign, int part, int parts);
    void apply(const std::vector<Change>& ch, int trust_from, int trust_to);
    float delta(uint32_t i, int m, const Placement& c, bool own) const;
    size_t round(int trust);
    void settle(int trust, int max_rounds, size_t least);
    void raise(int from, int to);
    void touch_all();

    // Block moves run as transactions that can be undone.
    void begin();
    int64_t gain() const;
    void rollback(int trust);
    std::vector<Switch> find_switches(bool exchange);
    std::vector<uint32_t> located(int64_t lo, int64_t hi) const;
    void propose(const Switch& s, int64_t lo, int64_t hi, std::vector<Switch>& out) const;
    bool swap_copies(const Switch& s, int trust);
    bool regrow(const Switch& s, int trust);
    bool judge(int trust);
    void untangle(int trust);

    const Reference& ref_;
    const ShortParams& p_;
    DeferredSet& set_;
    int threads_;
    bool verbose_;
    Team team_;
    std::vector<std::unique_ptr<ShortMapper>> mappers_;
    std::vector<std::pair<DeferredBatch*, uint32_t>> where_;
    DonorModel donor_;
    std::vector<uint32_t> list_at_, list_;  // pairs with a candidate in each block
    std::vector<uint8_t> dirty_;            // per block: evidence changed since the last round
    std::vector<uint32_t> dirty_list_, work_;
    std::vector<uint8_t> queued_;
    uint64_t scored_ = 0;                   // pairs re-scored so far, the measure of work
    std::vector<std::pair<int64_t, uint32_t>> by_pos_;
    // Undo log of the running transaction.
    bool logging_ = false;
    std::vector<uint32_t> stamp_;
    uint32_t epoch_ = 0;
    std::vector<std::pair<uint32_t, Choice>> log_;
    // Per-quality terms of the donor-aware base score.
    float slope_[64], floor_[64], pen_[64];
};
