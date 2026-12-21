#include "fastq.h"

std::unique_ptr<FastqBatch> FastqReader::next() {
    auto b = std::make_unique<FastqBatch>();
    std::vector<uint8_t>& t = b->text;
    t.swap(carry_);
    size_t have = t.size(), pos = 0;
    b->rec.reserve(std::min<size_t>(max_rec_, 65536));
    // Offsets of the four line starts of the record being assembled.
    size_t line[5];
    int nl = 0;
    line[0] = 0;
    bool more = true;
    while (more) {
        // Consume complete lines already in memory.
        while (pos < have) {
            const uint8_t* e = (const uint8_t*)memchr(t.data() + pos, '\n', have - pos);
            size_t stop;
            if (!e) {
                if (!eof_) break;
                stop = have;  // last line without newline
            } else stop = (size_t)(e - t.data());
            if (nl == 0 && stop == line[0]) {  // blank line between records
                pos = line[0] = stop + 1;
                continue;
            }
            line[++nl] = stop + 1;
            pos = stop + 1;
            if (nl < 4) continue;
            nl = 0;
            FastqRecord r;
            const uint8_t* d = t.data();
            auto trimmed = [&](size_t a, size_t next_line) {
                size_t z = std::min(next_line - 1, have);
                while (z > a && d[z - 1] == '\r') --z;
                return z;
            };
            if (d[line[0]] != '@' || d[line[2]] != '+')
                throw std::runtime_error(path_ + ": malformed FASTQ near record " + std::to_string(count_ + 1));
            r.name = (uint32_t)line[0] + 1;
            size_t z = r.name, ze = trimmed(line[0], line[1]);
            while (z < ze && d[z] > ' ') ++z;
            r.name_len = (uint32_t)(z - r.name);
            r.seq = (uint32_t)line[1];
            r.len = (uint32_t)(trimmed(line[1], line[2]) - line[1]);
            r.qual = (uint32_t)line[3];
            if (trimmed(line[3], line[4]) - line[3] != r.len)
                throw std::runtime_error(path_ + ": quality and sequence lengths differ near record " + std::to_string(count_ + 1));
            b->rec.push_back(r);
            ++count_;
            line[0] = std::min(pos, have);
            pos = line[0];
            if (b->rec.size() >= max_rec_ || line[0] >= max_bytes_) { more = false; break; }
        }
        if (!more) break;
        if (eof_) {
            if (nl) throw std::runtime_error(path_ + ": truncated FASTQ record");
            break;
        }
        size_t want = std::max<size_t>(256u << 10, 0);
        if (have + want >= (1ull << 32)) throw std::runtime_error(path_ + ": FASTQ record too large");
        if (t.capacity() < have + want) t.reserve(std::max(have + want, t.capacity() * 2));
        t.resize(have + want);
        size_t got = src_.read(t.data() + have, want);
        have += got;
        t.resize(have);
        if (got < want) eof_ = true;
    }
    if (line[0] < have && nl == 0) carry_.assign(t.begin() + (ptrdiff_t)line[0], t.begin() + (ptrdiff_t)have);
    else carry_.clear();
    t.resize(line[0]);
    b->file_part = file_.size() ? (double)src_.consumed() / (double)file_.size() : 1.0;
    if (b->rec.empty()) return nullptr;
    return b;
}
