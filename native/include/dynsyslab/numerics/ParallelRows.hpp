#pragma once
// Independent pieces of one computation on several threads. The pieces must not depend on each other, so the result is the same with
// any number of threads.
#include <algorithm>
#include <atomic>
#include <cstddef>
#include <exception>
#include <mutex>
#include <thread>
#include <vector>

namespace dynsyslab::numerics {

// body(i) for i = 0 ... count-1; threads 0: half of the processor's. The first exception is thrown again here.
template <class Body> void parallelRows(std::size_t count, const Body& body, std::size_t threads = 0) {
    if (!threads) threads = std::max(1u, std::thread::hardware_concurrency() / 2);
    threads = std::min(threads, count);
    if (threads < 2) { for (std::size_t i = 0; i < count; ++i) body(i); return; }
    std::atomic<std::size_t> next{0};
    std::exception_ptr failure;
    std::mutex lock;
    const auto work = [&] {
        try { for (std::size_t i; (i = next++) < count;) body(i); }
        catch (...) {
            next = count;
            const std::lock_guard<std::mutex> guard(lock);
            if (!failure) failure = std::current_exception();
        }
    };
    std::vector<std::thread> others;
    others.reserve(threads - 1);
    try { for (std::size_t t = 1; t < threads; ++t) others.emplace_back(work); } catch (...) {}   // fewer threads do it as well
    work();
    for (auto& t : others) t.join();
    if (failure) std::rethrow_exception(failure);
}

}  // namespace dynsyslab::numerics
