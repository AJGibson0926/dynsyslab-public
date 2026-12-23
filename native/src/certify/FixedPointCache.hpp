#pragma once
// One process-wide, thread-safe cache of certified Feigenbaum fixed points (certify/Certificates.hpp), keyed by the whole
// Setup (terms, rho, length, c, power, weightU: doubles by their bit patterns) and a version string of the certificate code.
// certifyFixedPoint(s) is a pure function of s, takes 4 to 9 minutes at the term counts of the campaigns and is called from
// about fifteen places; each of them now goes through this cache. A hit returns exactly the stored value, so the
// double-double and wide results are bitwise unchanged (the wide certificate starts from the cached double-double one).
//
// Optional on-disk store: set the environment variable DYNSYSLAB_FIXED_POINT_CACHE to a directory (recommended:
// research/_cache/fixed-point, git-ignored) or call setDirectory(). Each entry is one text file named by a hash of its key
// that holds the key itself and every double as 16 hex digits, so a round trip is bitwise exact; a file whose key differs,
// or that does not parse, is a miss. Files are written to a temporary name and renamed, so a concurrent reader never sees a
// partial file. Bump kFixedPointCacheVersion whenever the algorithm behind certifyFixedPoint changes, which retires old files.
#include "Certificates.hpp"

#include <functional>
#include <iosfwd>
#include <string>

namespace dynsyslab::core::certify {

inline constexpr const char* kFixedPointCacheVersion = "fp-dd-1";

class FixedPointCache {
public:
    struct Stats { std::size_t memoryHits{}, diskHits{}, misses{}; };
    static FixedPointCache& instance();
    // The cached value for s; on a miss `compute` runs (once even when several threads ask for the same key at once).
    FixedPoint get(const Setup& s, const std::function<FixedPoint()>& compute);
    void setDirectory(const std::string& dir);   // "" turns the on-disk store off
    void clearMemory();                          // forget the in-memory entries (the files stay)
    [[nodiscard]] Stats stats() const;
    [[nodiscard]] static std::string keyOf(const Setup& s);
    // Text form used by the store (exposed for the round-trip test).
    static void write(std::ostream& out, const std::string& key, const FixedPoint& fp);
    static bool read(std::istream& in, const std::string& key, FixedPoint& fp);
private:
    FixedPointCache();
    struct Impl;
    Impl* impl_;   // never freed: the cache lives as long as the process
};

// The computation behind certifyFixedPoint, without the cache (tests and benchmarks).
FixedPoint certifyFixedPointUncached(const Setup& s);

}  // namespace dynsyslab::core::certify
