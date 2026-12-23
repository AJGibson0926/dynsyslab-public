// numerics/Interval.hpp: the bit-step neighbours equal std::nextafter on every kind of double, and the basic operations enclose.
#include <dynsyslab/numerics/Interval.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <random>
#include <stdexcept>

using namespace dynsyslab::numerics;
namespace {
void require(bool ok, const char* m) { if (!ok) throw std::runtime_error(m); }

void neighbours(double x) {
    const double infinity = std::numeric_limits<double>::infinity();
    if (std::isnan(x)) { require(std::isnan(roundUp(x)) && std::isnan(roundDown(x)), "NaN stays NaN"); return; }
    require(roundUp(x) == std::nextafter(x, infinity), "roundUp is the next double above");
    require(roundDown(x) == std::nextafter(x, -infinity), "roundDown is the next double below");
}
}  // namespace

int main() {
    try {
        using L = std::numeric_limits<double>;
        for (const double x : {0.0, L::denorm_min(), 2 * L::denorm_min(), L::min(), std::nextafter(L::min(), 0.0), 1.0, 2.0, std::nextafter(2.0, 0.0),
                               L::max(), L::infinity(), L::quiet_NaN()}) {
            neighbours(x);
            neighbours(-x);
        }
        std::mt19937_64 random(20261223);
        for (int i = 0; i < 2000000; ++i) {      // every bit pattern is as likely: all exponents, denormals, NaN
            const std::uint64_t bits = random();
            double x;
            std::memcpy(&x, &bits, sizeof x);
            neighbours(x);
        }
        std::uniform_real_distribution<double> value(-3, 3), share(0, 1);
        for (int i = 0; i < 200000; ++i) {       // points of the factors give points of the result, exactly (fma: the product's error)
            const double a = value(random), b = value(random), c = value(random), d = value(random);
            const Interval u(std::min(a, b), std::max(a, b)), v(std::min(c, d), std::max(c, d));
            const double x = std::clamp(u.lo + share(random) * (u.hi - u.lo), u.lo, u.hi), y = std::clamp(v.lo + share(random) * (v.hi - v.lo), v.lo, v.hi);
            const auto p = u * v;
            require(std::fma(x, y, -p.lo) >= 0 && std::fma(x, y, -p.hi) <= 0, "the product encloses");
            const double corner = u.hi * v.hi;
            require(p.contains(corner) && std::fma(u.hi, v.hi, -p.lo) >= 0 && std::fma(u.hi, v.hi, -p.hi) <= 0, "also at a corner");
        }
        std::puts("interval rounding and products ok");
    } catch (const std::exception& e) { std::fprintf(stderr, "interval: %s\n", e.what()); return 1; }
}
