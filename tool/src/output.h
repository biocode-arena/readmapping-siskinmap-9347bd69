// Ordered, parallel writer: batches arrive in any order and land in index order.
#pragma once
#include "common.h"
#include <map>
#include <memory>

class OrderedWriter {
public:
    explicit OrderedWriter(const std::string& path);
    ~OrderedWriter();
    void put(uint64_t index, std::vector<char>&& data);
    void finish();
private:
    void write_at(const std::vector<char>& d, uint64_t off);
    int fd_ = -1;
    bool seekable_ = false;
    std::string path_;
    std::mutex mu_;
    std::map<uint64_t, std::vector<char>> waiting_;
    uint64_t next_ = 0, offset_ = 0;
};
