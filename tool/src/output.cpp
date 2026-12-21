#include "output.h"
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

OrderedWriter::OrderedWriter(const std::string& path) : path_(path) {
    fd_ = open(path.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
    if (fd_ < 0) throw std::runtime_error("cannot write " + path);
    struct stat sb;
    seekable_ = fstat(fd_, &sb) == 0 && S_ISREG(sb.st_mode);
}

OrderedWriter::~OrderedWriter() { if (fd_ >= 0) close(fd_); }

void OrderedWriter::write_at(const std::vector<char>& d, uint64_t off) {
    size_t done = 0;
    while (done < d.size()) {
        const ssize_t r = seekable_ ? pwrite(fd_, d.data() + done, d.size() - done, (off_t)(off + done))
                                    : write(fd_, d.data() + done, d.size() - done);
        if (r <= 0) throw std::runtime_error("write error on " + path_);
        done += (size_t)r;
    }
}

void OrderedWriter::put(uint64_t index, std::vector<char>&& data) {
    std::vector<std::pair<uint64_t, std::vector<char>>> mine;
    {
        std::lock_guard<std::mutex> g(mu_);
        waiting_.emplace(index, std::move(data));
        for (auto it = waiting_.begin(); it != waiting_.end() && it->first == next_; it = waiting_.erase(it), ++next_) {
            mine.emplace_back(offset_, std::move(it->second));
            offset_ += mine.back().second.size();
        }
        if (!seekable_) {  // pipes need the lock to keep the order
            for (auto& m : mine) write_at(m.second, 0);
            return;
        }
    }
    for (auto& m : mine) write_at(m.second, m.first);
}

void OrderedWriter::finish() {
    if (!waiting_.empty()) throw std::runtime_error("internal error: missing output batch");
    if (close(fd_) != 0) { fd_ = -1; throw std::runtime_error("write error on " + path_); }
    fd_ = -1;
}
