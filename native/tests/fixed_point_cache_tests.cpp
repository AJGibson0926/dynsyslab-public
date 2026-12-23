// Gate of certify/FixedPointCache.hpp: hit and miss, bitwise equality with the uncached certificate, thread safety (one
// computation for many simultaneous callers), the on-disk round trip and key separation by Setup.
#include "../src/certify/FixedPointCache.hpp"

#include <cstring>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <sstream>
#include <stdexcept>
#include <thread>
#include <vector>

namespace {
using namespace dynsyslab::core::certify;
void require(bool ok, const char* m) { if (!ok) throw std::runtime_error(m); }
std::uint64_t bits(double x) { std::uint64_t u; std::memcpy(&u, &x, sizeof u); return u; }
bool same(const FixedPoint& a, const FixedPoint& b) {
    if (bits(a.radius) != bits(b.radius) || bits(a.Y) != bits(b.Y) || bits(a.Z) != bits(b.Z) || bits(a.phi.err) != bits(b.phi.err)) return false;
    if (a.phi.a.size() != b.phi.a.size()) return false;
    for (std::size_t k = 0; k < a.phi.a.size(); ++k)
        if (bits(a.phi.a[k].m.hi) != bits(b.phi.a[k].m.hi) || bits(a.phi.a[k].m.lo) != bits(b.phi.a[k].m.lo) || bits(a.phi.a[k].r) != bits(b.phi.a[k].r)) return false;
    return true;
}
double seconds(std::chrono::steady_clock::time_point t0) { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); }
}  // namespace

int main() {
    try {
        auto& cache = FixedPointCache::instance();
        cache.setDirectory("");
        cache.clearMemory();
        const Setup s = defaultSetup(10);
        auto t0 = std::chrono::steady_clock::now();
        const FixedPoint ref = certifyFixedPointUncached(s);
        const double tCompute = seconds(t0);

        // 1. miss, then hit, bitwise equal to the uncached result.
        const auto s0 = cache.stats();
        const FixedPoint a = certifyFixedPoint(s);
        const FixedPoint b = certifyFixedPoint(s);
        const auto s1 = cache.stats();
        require(s1.misses == s0.misses + 1 && s1.memoryHits == s0.memoryHits + 1, "hit/miss counts");
        require(same(a, ref) && same(b, ref), "cached result differs from the uncached one");

        // 2. another Setup is another key.
        Setup s2 = s; s2.k.c = 0.75;
        require(FixedPointCache::keyOf(s) != FixedPointCache::keyOf(s2), "key ignores c");
        require(FixedPointCache::keyOf(s) != FixedPointCache::keyOf(defaultSetup(11)), "key ignores terms");

        // 3. thread safety: 8 callers on a new key compute once.
        cache.clearMemory();
        const auto m0 = cache.stats();
        std::vector<FixedPoint> out(8);
        std::vector<std::thread> pool;
        for (int i = 0; i < 8; ++i) pool.emplace_back([&, i] { out[std::size_t(i)] = certifyFixedPoint(s); });
        for (auto& t : pool) t.join();
        const auto m1 = cache.stats();
        require(m1.misses == m0.misses + 1 && m1.memoryHits == m0.memoryHits + 7, "concurrent callers computed more than once");
        for (const auto& o : out) require(same(o, ref), "thread result differs");

        // 4. text round trip is bitwise exact.
        std::stringstream text;
        FixedPointCache::write(text, FixedPointCache::keyOf(s), ref);
        FixedPoint back;
        require(FixedPointCache::read(text, FixedPointCache::keyOf(s), back) && same(back, ref), "text round trip");
        std::stringstream wrong;
        FixedPointCache::write(wrong, FixedPointCache::keyOf(s), ref);
        require(!FixedPointCache::read(wrong, FixedPointCache::keyOf(s2), back), "a file of another key was accepted");

        // 5. disk store: a fresh memory reads the file instead of computing.
        const auto dir = std::filesystem::temp_directory_path() / "dynsyslab-fp-cache-test";
        std::filesystem::remove_all(dir);
        cache.setDirectory(dir.string());
        cache.clearMemory();
        const auto d0 = cache.stats();
        const FixedPoint w = certifyFixedPoint(s);                    // miss: computes, writes
        cache.clearMemory();
        t0 = std::chrono::steady_clock::now();
        const FixedPoint r = certifyFixedPoint(s);                    // disk hit
        const double tDisk = seconds(t0);
        const auto d1 = cache.stats();
        require(d1.misses == d0.misses + 1 && d1.diskHits == d0.diskHits + 1, "disk hit/miss counts");
        require(same(w, ref) && same(r, ref), "disk round trip is not bitwise exact");
        cache.setDirectory("");
        std::filesystem::remove_all(dir);
        std::printf("fixed point cache gate passed (compute %.2f s, disk hit %.4f s)\n", tCompute, tDisk);
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "FAILED: %s\n", e.what());
        return 1;
    }
}
