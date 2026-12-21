// Siskinmap: seed-and-verify read mapper for Illumina, ONT and HiFi reads.
#include "fastq.h"
#include "index.h"
#include "long_mapper.h"
#include "output.h"
#include "reference.h"
#include "refine.h"
#include "short_mapper.h"
#include <fstream>
#include <sstream>

namespace {
struct Sample { std::string tech; std::vector<std::string> files; };

std::vector<Sample> read_manifest(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open manifest " + path);
    const size_t slash = path.rfind('/');
    const std::string dir = slash == std::string::npos ? "" : path.substr(0, slash + 1);
    std::vector<Sample> out;
    std::string line;
    int ct = 1, cf = 2;
    bool first = true;
    while (std::getline(in, line)) {
        while (!line.empty() && (line.back() == '\r' || line.back() == '\n')) line.pop_back();
        if (line.empty() || line[0] == '#') continue;
        std::vector<std::string> f;
        std::stringstream ss(line);
        for (std::string x; std::getline(ss, x, '\t');) f.push_back(x);
        if (first) {
            first = false;
            bool header = false;
            for (size_t i = 0; i < f.size(); ++i) {
                if (f[i] == "tech") { ct = (int)i; header = true; }
                if (f[i] == "files") { cf = (int)i; header = true; }
            }
            if (header) continue;
        }
        if ((int)f.size() <= std::max(ct, cf)) throw std::runtime_error("malformed manifest line: " + line);
        Sample s;
        s.tech = f[(size_t)ct];
        for (auto& c : s.tech) c = (char)tolower(c);
        std::stringstream fs(f[(size_t)cf]);
        for (std::string x; std::getline(fs, x, ',');)
            if (!x.empty()) s.files.push_back(x[0] == '/' ? x : dir + x);
        if (s.files.empty()) throw std::runtime_error("manifest row without files");
        out.push_back(s);
    }
    if (out.empty()) throw std::runtime_error("empty manifest " + path);
    return out;
}

bool g_verbose = false;
double g_start = 0;
void note(const char* what) {
    if (g_verbose) fprintf(stderr, "[%8.3f] %s\n", now_s() - g_start, what);
}

struct PairBatch { std::unique_ptr<FastqBatch> a, b; uint64_t index; };

SeedParams short_seeds(uint64_t genome) {
    // Seeds long enough to be specific for the genome, denser on small genomes.
    SeedParams p;
    if (genome < 200000000ull) { p.k = 17; p.s = 15; }
    else if (genome < 1000000000ull) { p.k = 19; p.s = 17; }
    else { p.k = 21; p.s = 17; }
    return p;
}

void run_short(const Reference& ref, const SeedIndex& idx, const Sample& s, OrderedWriter& w, uint64_t& index, int threads) {
    const bool paired = s.files.size() >= 2;
    for (size_t f = 0; f < s.files.size(); f += paired ? 2 : 1) {
        if (paired && f + 1 >= s.files.size()) throw std::runtime_error("odd number of paired FASTQ files");
        constexpr size_t kRecords = 2048;
        const size_t depth = 512;
        FastqReader ra(s.files[f], kRecords, 1u << 30);
        std::unique_ptr<FastqReader> rb;
        if (paired) rb = std::make_unique<FastqReader>(s.files[f + 1], kRecords, 1u << 30);
        Channel<std::unique_ptr<FastqBatch>> qa(depth), qb(depth);
        std::exception_ptr err;
        std::mutex emu;
        auto fail = [&] {
            { std::lock_guard<std::mutex> g(emu); if (!err) err = std::current_exception(); }
            qa.close();
            qb.close();
        };
        auto produce = [&](FastqReader& r, Channel<std::unique_ptr<FastqBatch>>& q) {
            try {
                while (auto b = r.next()) if (!q.push(std::move(b))) return;
                q.close();
            } catch (...) { fail(); }
        };
        std::thread ta([&] { produce(ra, qa); });
        std::thread tb([&] { if (paired) produce(*rb, qb); });

        std::mutex pull;
        uint64_t seq = 0;
        auto next_pair = [&](PairBatch& p) {
            std::lock_guard<std::mutex> g(pull);
            const bool ga = qa.pop(p.a);
            const bool gb = paired ? qb.pop(p.b) : ga;
            if (!ga && !gb) return false;
            { std::lock_guard<std::mutex> g2(emu); if (err) return false; }
            if (ga != gb || (paired && p.a->rec.size() != p.b->rec.size())) throw std::runtime_error("paired FASTQ files differ in length");
            p.index = seq++;
            return true;
        };
        try {
            // Pilot: fit error and insert models on the first batches.
            ShortParams params = default_short_params(ref);
            std::vector<PairBatch> head;
            for (int i = 0; i < 4; ++i) { PairBatch p; if (!next_pair(p)) break; head.push_back(std::move(p)); }
            if (paired) {
                PilotStats all;
                std::mutex mu;
                const size_t step = 256;
                std::vector<std::pair<size_t, size_t>> jobs;
                for (size_t h = 0; h < head.size(); ++h)
                    for (size_t i = 0; i < head[h].a->rec.size(); i += step) jobs.push_back({h, i});
                parallel_for(threads, jobs.size(), [&](size_t j, int) {
                    ShortMapper m(ref, idx, params);
                    PilotStats st;
                    auto& p = head[jobs[j].first];
                    m.map(*p.a, p.b.get(), jobs[j].second, std::min(p.a->rec.size(), jobs[j].second + step), nullptr, &st);
                    std::lock_guard<std::mutex> g(mu);
                    all.merge(st);
                });
                fit_model(all, params);
                if (g_verbose) {
                    fprintf(stderr, "pilot: %lu pairs, gap open %d ext %d, max insert %d, mismatch scores Q10 %d Q20 %d Q30 %d Q40 %d\n",
                            (unsigned long)all.pairs, params.score.gap_open, params.score.gap_ext, params.insert.hi(),
                            params.score.mis[10], params.score.mis[20], params.score.mis[30], params.score.mis[40]);
                }
            }
            note("model fitted");
            // Spread the memory allowance for deferred pairs evenly over the input.
            constexpr double kDeferBytes = 6e9;
            const double batches = head.empty() ? 1 : (double)head.size() / std::max(1e-9, head.back().a->file_part);
            const size_t quota = (size_t)(kDeferBytes / std::max(1.0, batches));
            std::atomic<size_t> hnext{0};
            const uint64_t base = index;
            DeferredSet later;
            Evidence known;
            std::mutex lmu;
            on_threads(threads, [&](int) {
                try {
                    ShortMapper m(ref, idx, params);
                    Evidence seen;
                    for (;;) {
                        PairBatch p;
                        const size_t h = hnext.fetch_add(1);
                        if (h < head.size()) p = std::move(head[h]);
                        else if (!next_pair(p)) break;
                        std::vector<char> out;
                        out.reserve(p.a->rec.size() * (paired ? 2 : 1) * 400);
                        auto d = std::make_unique<DeferredBatch>();
                        d->index = p.index;
                        d->quota = quota;
                        m.map(*p.a, p.b.get(), 0, p.a->rec.size(), &out, nullptr, paired ? d.get() : nullptr, &seen);
                        w.put(base + p.index, std::move(out));
                        if (!d->pairs.empty()) { std::lock_guard<std::mutex> g(lmu); later.push_back(std::move(d)); }
                    }
                    std::lock_guard<std::mutex> g(lmu);
                    known.append(seen);
                } catch (...) { fail(); }
            });
            note("first pass done");
            if (!err && !later.empty()) {
                PairRefiner fine(ref, idx, params, later, known, threads, g_verbose);
                fine.run();
                w.put(base + seq, fine.format());
                ++seq;
            }
        } catch (...) { fail(); }
        ta.join();
        tb.join();
        if (err) std::rethrow_exception(err);
        index += seq;
    }
}

// ONT and HiFi: single files of long reads, batched by size.
void run_long(const Reference& ref, const SeedIndex& idx, const Sample& s, OrderedWriter& w, uint64_t& index, int threads) {
    const LongParams params = long_params(s.tech == "hifi");
    for (const std::string& file : s.files) {
        FastqReader reader(file, 512, 2u << 20);
        Channel<std::unique_ptr<FastqBatch>> queue(64);
        std::exception_ptr err;
        std::mutex mu, pull;
        auto fail = [&] {
            { std::lock_guard<std::mutex> g(mu); if (!err) err = std::current_exception(); }
            queue.close();
        };
        std::thread producer([&] {
            try {
                while (auto b = reader.next()) if (!queue.push(std::move(b))) return;
                queue.close();
            } catch (...) { fail(); }
        });
        uint64_t seq = 0;
        const uint64_t base = index;
        on_threads(threads, [&](int) {
            try {
                LongMapper m(ref, idx, params);
                for (;;) {
                    std::unique_ptr<FastqBatch> b;
                    uint64_t at;
                    { std::lock_guard<std::mutex> g(pull); if (!queue.pop(b)) break; at = seq++; }
                    std::vector<char> out;
                    out.reserve(b->text.size() + b->text.size() / 4 + 4096);
                    m.map(*b, out);
                    w.put(base + at, std::move(out));
                }
            } catch (...) { fail(); }
        });
        producer.join();
        if (err) std::rethrow_exception(err);
        index += seq;
    }
}

int run(int argc, char** argv) {
    if (argc != 5) {
        fprintf(stderr, "usage: %s <ref.fa> <manifest.tsv> <out.sam> <threads>\n", argv[0]);
        return 2;
    }
    g_verbose = getenv("SISKIN_VERBOSE") != nullptr;
    g_start = now_s();
    const int threads = std::clamp(atoi(argv[4]), 1, 256);
    const std::vector<Sample> samples = read_manifest(argv[2]);
    Reference ref;
    ref.load(argv[1], threads);
    note("reference loaded");
    OrderedWriter w(argv[3]);
    uint64_t index = 0;
    {
        std::string h = "@HD\tVN:1.6\tSO:unsorted\n";
        for (auto& c : ref.contigs()) h += "@SQ\tSN:" + c.name + "\tLN:" + std::to_string(c.len) + "\n";
        h += "@PG\tID:siskinmap\tPN:Siskinmap\tVN:0.1.0\n";
        w.put(index++, std::vector<char>(h.begin(), h.end()));
    }
    std::unique_ptr<SeedIndex> idx;
    for (auto& s : samples) {
        const bool is_long = s.tech == "ont" || s.tech == "hifi";
        if (!is_long && s.tech != "illumina") throw std::runtime_error("unsupported technology: " + s.tech);
        const SeedParams sp = is_long ? long_seeds(s.tech == "hifi", ref.bases()) : short_seeds(ref.bases());
        if (!idx || idx->params().k != sp.k || idx->params().s != sp.s) {
            idx = std::make_unique<SeedIndex>();
            idx->build(ref, sp, threads);
            note("index built");
        }
        if (is_long) run_long(ref, *idx, s, w, index, threads);
        else run_short(ref, *idx, s, w, index, threads);
        note("sample mapped");
    }
    w.finish();
    note("done");
    fflush(stderr);
    _Exit(0);  // skip freeing large arrays
}
}  // namespace

int main(int argc, char** argv) {
    try { return run(argc, argv); }
    catch (const std::exception& e) { fprintf(stderr, "siskinmap: error: %s\n", e.what()); return 1; }
}
