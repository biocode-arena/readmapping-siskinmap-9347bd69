// Shared helpers: base codes, threading, timing.
#pragma once
#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <mutex>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

// Base codes: 0..3 = ACGT.  Ambiguous read bases, ambiguous reference bases and
// inter-contig padding use distinct codes so that they never compare equal.
enum : uint8_t { kReadN = 4, kRefN = 5, kPad = 6 };

struct BaseTables {
    uint8_t code[256];
    char comp[256];
    constexpr BaseTables() : code(), comp() {
        for (int i = 0; i < 256; ++i) { code[i] = 4; comp[i] = 'N'; }
        code['A'] = code['a'] = 0; code['C'] = code['c'] = 1;
        code['G'] = code['g'] = 2; code['T'] = code['t'] = 3;
        const char* f = "ACGTRYMKBDHVSWN";
        const char* r = "TGCAYRKMVHDBSWN";
        for (int i = 0; f[i]; ++i) { comp[(int)f[i]] = r[i]; comp[f[i] + 32] = r[i]; }
    }
};
inline constexpr BaseTables kBases{};

inline double now_s() {
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}

inline void cpu_relax() {
#if defined(__x86_64__) || defined(__i386__)
    __builtin_ia32_pause();
#else
    std::atomic_signal_fence(std::memory_order_seq_cst);
#endif
}

// Reusable worker team; the calling thread acts as worker 0.
class Team {
public:
    explicit Team(int n) {
        for (int i = 1; i < n; ++i) th_.emplace_back([this, i] { loop(i); });
    }
    ~Team() {
        { std::lock_guard<std::mutex> g(mu_); quit_ = true; ++gen_; }
        cv_.notify_all();
        for (auto& t : th_) t.join();
    }
    int size() const { return (int)th_.size() + 1; }
    // Runs fn(worker) for workers 0..n-1; the first exception is rethrown.
    template <class F>
    void run(int n, F fn) {
        n = std::min(n, size());
        if (n <= 1) { fn(0); return; }
        call_ = [](void* f, int i) { (*(F*)f)(i); };
        arg_ = &fn;
        active_ = n;
        left_.store((int)th_.size());
        err_ = nullptr;
        { std::lock_guard<std::mutex> g(mu_); ++gen_; }
        cv_.notify_all();
        guarded(0);
        for (int spin = 0; left_.load(std::memory_order_acquire) > 0; ++spin) if (spin > 2000) std::this_thread::yield();
        if (err_) std::rethrow_exception(err_);
    }
    // Dynamic loop over [0, count): fn(index, worker).
    template <class F>
    void each(int n, size_t count, F fn) {
        std::atomic<size_t> next{0};
        run((int)std::min<size_t>((size_t)n, std::max<size_t>(count, 1)), [&](int w) {
            for (size_t i; (i = next.fetch_add(1)) < count;) fn(i, w);
        });
    }
private:
    void guarded(int i) {
        try { call_(arg_, i); }
        catch (...) { std::lock_guard<std::mutex> g(mu_); if (!err_) err_ = std::current_exception(); }
    }
    void loop(int i) {
        uint64_t seen = 0;
        for (;;) {
            for (int spin = 0; spin < 3000 && gen_.load(std::memory_order_acquire) == seen; ++spin) cpu_relax();
            {
                std::unique_lock<std::mutex> l(mu_);
                cv_.wait(l, [&] { return gen_.load() != seen; });
                seen = gen_.load();
                if (quit_) return;
            }
            if (i < active_) guarded(i);
            left_.fetch_sub(1, std::memory_order_release);
        }
    }
    std::vector<std::thread> th_;
    std::mutex mu_;
    std::condition_variable cv_;
    std::atomic<uint64_t> gen_{0};
    std::atomic<int> left_{0};
    bool quit_ = false;
    void (*call_)(void*, int) = nullptr;
    void* arg_ = nullptr;
    int active_ = 0;
    std::exception_ptr err_;
};

// Run fn(worker) on n threads; the first exception is rethrown in the caller.
template <class F>
void on_threads(int n, F fn) {
    if (n <= 1) { fn(0); return; }
    std::exception_ptr err;
    std::mutex mu;
    std::vector<std::thread> th;
    for (int i = 0; i < n; ++i)
        th.emplace_back([&, i] {
            try { fn(i); }
            catch (...) { std::lock_guard<std::mutex> g(mu); if (!err) err = std::current_exception(); }
        });
    for (auto& t : th) t.join();
    if (err) std::rethrow_exception(err);
}

// Dynamic parallel loop over [0, count).
template <class F>
void parallel_for(int threads, size_t count, F fn) {
    std::atomic<size_t> next{0};
    on_threads((int)std::min<size_t>((size_t)threads, std::max<size_t>(count, 1)), [&](int w) {
        for (size_t i; (i = next.fetch_add(1)) < count;) fn(i, w);
    });
}

// Vector that leaves new elements uninitialised (large arrays, first touch by workers).
template <class T>
struct RawArray {
    T* p = nullptr;
    size_t n = 0;
    RawArray() = default;
    RawArray(const RawArray&) = delete;
    RawArray& operator=(const RawArray&) = delete;
    ~RawArray() { std::free(p); }
    void alloc(size_t count);
    T& operator[](size_t i) { return p[i]; }
    const T& operator[](size_t i) const { return p[i]; }
};
void advise_huge(void* p, size_t bytes);
template <class T>
void RawArray<T>::alloc(size_t count) {
    std::free(p);
    n = count;
    size_t bytes = (count * sizeof(T) + (2u << 20)) & ~((size_t)(2u << 20) - 1);
    p = (T*)std::aligned_alloc(2u << 20, bytes);
    if (!p) throw std::bad_alloc();
    advise_huge(p, bytes);
}

inline char* put_uint(char* o, uint64_t v) {
    char t[20];
    int n = 0;
    do { t[n++] = (char)('0' + v % 10); v /= 10; } while (v);
    while (n) *o++ = t[--n];
    return o;
}
inline char* put_int(char* o, int64_t v) {
    if (v < 0) { *o++ = '-'; v = -v; }
    return put_uint(o, (uint64_t)v);
}
