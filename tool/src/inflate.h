// Streaming gzip/DEFLATE decoder (RFC 1951/1952), written for this project.
#pragma once
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

// Whole-file read-only mapping.
class MappedFile {
public:
    explicit MappedFile(const std::string& path);
    ~MappedFile();
    MappedFile(const MappedFile&) = delete;
    MappedFile& operator=(const MappedFile&) = delete;
    const uint8_t* data() const { return data_; }
    size_t size() const { return size_; }
private:
    const uint8_t* data_ = nullptr;
    size_t size_ = 0;
    bool mapped_ = false;
};

// Pull interface over a plain or gzip-compressed byte buffer.  read() fills at
// most `cap` bytes and returns the number produced (0 only at end of input).
class ByteSource {
public:
    ByteSource(const uint8_t* data, size_t size, std::string name);
    size_t read(uint8_t* out, size_t cap);
    // Input bytes read so far.
    size_t consumed() const { return (size_t)(in_ - begin_); }

private:
    struct Table { std::vector<uint32_t> e; int bits = 0; };
    void refill() {
        while (nbits_ <= 56 && in_ < end_) { bits_ |= (uint64_t)*in_++ << nbits_; nbits_ += 8; }
    }
    uint32_t take(int n);
    void align_byte();
    bool member_header();
    void block_header();
    void read_dynamic();
    static void build(Table& t, const uint8_t* lens, int n, int root, bool is_dist);
    void run(size_t limit);
    [[noreturn]] void fail(const char* what) const;

    const uint8_t *in_, *end_, *begin_;
    std::string name_;
    bool gz_ = false;
    // decoder state
    enum State { kMember, kBlock, kStored, kHuff, kDone } st_ = kMember;
    uint64_t bits_ = 0;
    int nbits_ = 0;
    bool last_ = false;
    size_t stored_left_ = 0;
    uint64_t member_out_ = 0;
    Table lit_, dist_, fixed_lit_, fixed_dist_;
    const Table *cl_ = nullptr, *cd_ = nullptr;
    // output window: decoded bytes are produced here and copied out
    std::vector<uint8_t> win_;
    size_t wr_ = 0, rd_ = 0;
    size_t pend_len_ = 0, pend_dist_ = 0;
};
