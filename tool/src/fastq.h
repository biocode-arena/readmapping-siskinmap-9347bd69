// FASTQ batching: one producer thread per file, fixed number of records per batch.
#pragma once
#include "common.h"
#include "inflate.h"
#include <condition_variable>
#include <deque>
#include <memory>

struct FastqRecord {
    uint32_t name, name_len;  // offsets into the batch text, without '@' and comment
    uint32_t seq, len, qual;
};

struct FastqBatch {
    std::vector<uint8_t> text;
    std::vector<FastqRecord> rec;
    double file_part = 0;  // share of the input file consumed when this batch was cut
    const char* name(size_t i) const { return (const char*)text.data() + rec[i].name; }
    const uint8_t* seq(size_t i) const { return text.data() + rec[i].seq; }
    const uint8_t* qual(size_t i) const { return text.data() + rec[i].qual; }
};

// Splits a byte stream into batches holding `max_records` records, or fewer
// when `max_bytes` is exceeded (long reads).
class FastqReader {
public:
    FastqReader(const std::string& path, size_t max_records, size_t max_bytes)
        : file_(path), src_(file_.data(), file_.size(), path), path_(path), max_rec_(max_records), max_bytes_(max_bytes) {}
    std::unique_ptr<FastqBatch> next();  // nullptr at end
private:
    MappedFile file_;
    ByteSource src_;
    std::string path_;
    size_t max_rec_, max_bytes_;
    std::vector<uint8_t> carry_;
    bool eof_ = false;
    uint64_t count_ = 0;
};

// Bounded FIFO between a reader thread and the workers.
template <class T>
class Channel {
public:
    explicit Channel(size_t cap) : cap_(cap) {}
    bool push(T v) {
        std::unique_lock<std::mutex> l(mu_);
        not_full_.wait(l, [&] { return q_.size() < cap_ || closed_; });
        if (closed_) return false;
        q_.push_back(std::move(v));
        not_empty_.notify_one();
        return true;
    }
    bool pop(T& v) {
        std::unique_lock<std::mutex> l(mu_);
        not_empty_.wait(l, [&] { return !q_.empty() || closed_; });
        if (q_.empty()) return false;
        v = std::move(q_.front());
        q_.pop_front();
        not_full_.notify_one();
        return true;
    }
    void close() {
        std::lock_guard<std::mutex> l(mu_);
        closed_ = true;
        not_empty_.notify_all();
        not_full_.notify_all();
    }
private:
    std::mutex mu_;
    std::condition_variable not_full_, not_empty_;
    std::deque<T> q_;
    size_t cap_;
    bool closed_ = false;
};
