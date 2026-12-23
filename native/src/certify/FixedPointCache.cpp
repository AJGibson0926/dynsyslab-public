// Process-wide cache of certified fixed points: see FixedPointCache.hpp.
#include "FixedPointCache.hpp"

#include <cstring>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <future>
#include <istream>
#include <map>
#include <mutex>
#include <ostream>
#include <sstream>

namespace dynsyslab::core::certify {
namespace {
std::uint64_t toBits(double x) { std::uint64_t u; std::memcpy(&u, &x, sizeof u); return u; }
std::string hex(double x) {
    char b[17]; std::snprintf(b, sizeof b, "%016llx", static_cast<unsigned long long>(toBits(x))); return b;
}
bool unhex(const std::string& s, double& x) {
    if (s.size() != 16) return false;
    char* end = nullptr;
    const unsigned long long v = std::strtoull(s.c_str(), &end, 16);
    if (end != s.c_str() + 16) return false;
    const std::uint64_t u = v; std::memcpy(&x, &u, sizeof x);
    return true;
}
std::string fileHash(const std::string& key) {   // FNV-1a 64: names the file; the key inside decides a hit
    std::uint64_t h = 1469598103934665603ull;
    for (unsigned char c : key) { h ^= c; h *= 1099511628211ull; }
    char b[17]; std::snprintf(b, sizeof b, "%016llx", static_cast<unsigned long long>(h)); return b;
}
}  // namespace

struct FixedPointCache::Impl {
    mutable std::mutex mutex;
    std::map<std::string, std::shared_future<FixedPoint>> entries;
    std::string dir;
    Stats stats;
};

FixedPointCache::FixedPointCache() : impl_(new Impl) {
    if (const char* e = std::getenv("DYNSYSLAB_FIXED_POINT_CACHE")) impl_->dir = e;
}
FixedPointCache& FixedPointCache::instance() { static FixedPointCache* c = new FixedPointCache; return *c; }

std::string FixedPointCache::keyOf(const Setup& s) {
    std::ostringstream k;
    k << kFixedPointCacheVersion << " L=" << s.L << " length=" << s.A.D.length << " rho=" << hex(s.A.D.rho) << " c=" << hex(s.k.c)
      << " power=" << s.k.power << " weightU=" << hex(s.A.weightU);
    return k.str();
}

void FixedPointCache::write(std::ostream& out, const std::string& key, const FixedPoint& fp) {
    out << "dynsyslab-fixed-point 1\nkey " << key << "\n" << hex(fp.radius) << " " << hex(fp.Y) << " " << hex(fp.Z) << " " << hex(fp.phi.err)
        << " " << fp.phi.a.size() << "\n";
    for (const auto& a : fp.phi.a) out << hex(a.m.hi) << " " << hex(a.m.lo) << " " << hex(a.r) << "\n";
}

bool FixedPointCache::read(std::istream& in, const std::string& key, FixedPoint& fp) {
    std::string line, w1, w2;
    if (!std::getline(in, line) || line != "dynsyslab-fixed-point 1") return false;
    if (!std::getline(in, line) || line != "key " + key) return false;
    std::string r, y, z, e; std::size_t n = 0;
    if (!(in >> r >> y >> z >> e >> n) || n > 100000) return false;
    FixedPoint out;
    if (!unhex(r, out.radius) || !unhex(y, out.Y) || !unhex(z, out.Z) || !unhex(e, out.phi.err)) return false;
    out.phi.a.resize(n);
    for (auto& a : out.phi.a) {
        std::string h, l, rr;
        if (!(in >> h >> l >> rr) || !unhex(h, a.m.hi) || !unhex(l, a.m.lo) || !unhex(rr, a.r)) return false;
    }
    fp = std::move(out);
    return true;
}

void FixedPointCache::setDirectory(const std::string& dir) { std::lock_guard<std::mutex> g(impl_->mutex); impl_->dir = dir; }
void FixedPointCache::clearMemory() { std::lock_guard<std::mutex> g(impl_->mutex); impl_->entries.clear(); }
FixedPointCache::Stats FixedPointCache::stats() const { std::lock_guard<std::mutex> g(impl_->mutex); return impl_->stats; }

FixedPoint FixedPointCache::get(const Setup& s, const std::function<FixedPoint()>& compute) {
    const std::string key = keyOf(s);
    std::promise<FixedPoint> promise;
    std::shared_future<FixedPoint> future;
    std::string dir;
    bool owner = false;
    {
        std::lock_guard<std::mutex> g(impl_->mutex);
        const auto it = impl_->entries.find(key);
        if (it != impl_->entries.end()) { ++impl_->stats.memoryHits; future = it->second; }
        else { future = promise.get_future().share(); impl_->entries.emplace(key, future); dir = impl_->dir; owner = true; }
    }
    if (!owner) return future.get();   // another thread computes (or computed) this key; a failure rethrows here
    try {
        FixedPoint fp;
        bool fromDisk = false;
        std::filesystem::path file;
        if (!dir.empty()) {
            file = std::filesystem::path(dir) / (fileHash(key) + ".fp");
            std::ifstream in(file);
            if (in && read(in, key, fp)) fromDisk = true;
        }
        if (!fromDisk) {
            fp = compute();
            if (!dir.empty()) {
                std::error_code ec;
                std::filesystem::create_directories(dir, ec);
                const auto tmp = file.string() + ".tmp" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + "." + std::to_string(std::uintptr_t(&fp));
                { std::ofstream out(tmp); write(out, key, fp); }
                std::filesystem::rename(tmp, file, ec);
                if (ec) std::filesystem::remove(tmp, ec);
            }
        }
        { std::lock_guard<std::mutex> g(impl_->mutex); ++(fromDisk ? impl_->stats.diskHits : impl_->stats.misses); }
        promise.set_value(fp);
        return fp;
    } catch (...) {
        { std::lock_guard<std::mutex> g(impl_->mutex); impl_->entries.erase(key); }
        promise.set_exception(std::current_exception());
        throw;
    }
}

}  // namespace dynsyslab::core::certify
