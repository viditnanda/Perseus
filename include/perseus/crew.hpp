// crew.hpp -- a fixed set of threads that repeatedly run one function together (fork-join with little latency).
#pragma once
#include <thread>
#include <atomic>
#include <mutex>
#include <condition_variable>
#include <functional>
#include <vector>
#include <exception>
#include <algorithm>

namespace perseus {

class Crew {
public:
    explicit Crew(int threads) : nt(std::max(1, threads)) { for (int t = 1; t < nt; ++t) pool.emplace_back([this, t] { loop(t); }); }
    ~Crew() { { std::lock_guard<std::mutex> g(mu); quit = true; ++round; } cv.notify_all(); for (auto& t : pool) t.join(); }
    Crew(const Crew&) = delete; Crew& operator=(const Crew&) = delete;
    int size() const { return nt; }
    // f(t) on every thread t = 0 .. size() - 1; returns when all are done, and rethrows the first exception
    void run(const std::function<void(int)>& f) {
        if (nt == 1) { f(0); return; }
        { std::lock_guard<std::mutex> g(mu); job = &f; left.store(nt - 1, std::memory_order_relaxed); err = nullptr; ++round; }
        cv.notify_all(); call(0);
        for (int spin = 0; left.load(std::memory_order_acquire) > 0; ++spin) if (spin > 200) std::this_thread::yield();
        if (err) std::rethrow_exception(err);
    }
    // f(i, t) for i in [0, n), handed out in chunks
    template <class F> void each(size_t n, size_t chunk, F f) {
        if (nt == 1 || n <= chunk) { for (size_t i = 0; i < n; ++i) f(i, 0); return; }
        std::atomic<size_t> next{0};
        run([&](int t) { for (size_t a; (a = next.fetch_add(chunk)) < n;) for (size_t i = a, b = std::min(n, a + chunk); i < b; ++i) f(i, t); });
    }
private:
    int nt; std::vector<std::thread> pool; std::mutex mu; std::condition_variable cv;
    const std::function<void(int)>* job = nullptr; std::atomic<unsigned> round{0}; std::atomic<int> left{0}; bool quit = false; std::exception_ptr err;
    void call(int t) { try { (*job)(t); } catch (...) { std::lock_guard<std::mutex> g(mu); if (!err) err = std::current_exception(); } }
    void loop(int t) {
        unsigned seen = 0;
        for (;;) {
            for (int spin = 0; spin < 2000 && round.load(std::memory_order_acquire) == seen; ++spin) if (spin > 200) std::this_thread::yield();
            { std::unique_lock<std::mutex> l(mu); cv.wait(l, [&] { return round.load() != seen; }); seen = round.load(); if (quit) return; }
            call(t); left.fetch_sub(1, std::memory_order_release);
        }
    }
};

}  // namespace perseus
