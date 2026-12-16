// Evaluation of the one-dimensional maps (core/IntervalMaps.hpp): f, f', the carried gap to the trapping ends, laps and
// lifts. The catalogue and the exact facts are in IntervalMapCatalogue.cpp.
#include <dynsyslab/core/IntervalMaps.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
constexpr double kPi = 3.141592653589793238462643383279502884;
constexpr double kTiny = 1e-300;

std::uint64_t splitmix(std::uint64_t& state) {
    std::uint64_t z = (state += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}
double uniform(std::uint64_t& state) { return static_cast<double>(splitmix(state) >> 11) * 0x1.0p-53; }

bool powerOfTwo(double b) { int e = 0; return std::frexp(b, &e) == 0.5; }

// |x|^z - 1 for |x| = 1 - e without cancellation near e = 0.
double powerMinusOne(double e, double z) { return std::expm1(z * std::log1p(-e)); }
double logAbs(double x, double e) { return e < 0.5 ? std::log1p(-e) : std::log(std::max(std::abs(x), kTiny)); }

// A point of a symmetric domain [-1, 1] from its value and its distance e to the nearer end.
MapPoint symmetric(double value, double e) {
    e = std::max(e, 0.0);
    return {value < 0 ? -(1 - e) : 1 - e, e, value < 0};
}
}  // namespace

IntervalMap::IntervalMap(std::string identifier, std::map<std::string, double> parameters)
    : identifier_(std::move(identifier)) {
    const auto& descriptor = intervalMapDescriptor(identifier_);
    for (const auto& p : descriptor.parameters) {
        const auto found = parameters.find(p.name);
        const double value = found == parameters.end() ? p.value : found->second;
        if (!std::isfinite(value) || value < p.minimum || value > p.maximum)
            throw std::invalid_argument(identifier_ + ": parameter " + p.name + " must lie in [" + std::to_string(p.minimum)
                                        + ", " + std::to_string(p.maximum) + "]");
        parameters_[p.name] = value;
    }
    const auto& id = identifier_;
    if (id == "cubic_map" || id == "chebyshev_map" || id == "unimodal_map" || id == "lorenz_map") { lower_ = -1; upper_ = 1; }
    circle_ = id == "doubling_map" || id == "beta_transformation" || id == "gauss_map" || id == "circle_map"
           || id == "manneville_pomeau";
    if (id == "doubling_map") parameters_["b"] = std::round(parameters_["b"]);
    if (id == "chebyshev_map") parameters_["n"] = std::round(parameters_["n"]);
    // Doubles are rationals, whose continued fractions end: plain Gauss orbits reach 0 within a few dozen steps.
    jitter_ = id == "gauss_map" || (id == "doubling_map" && powerOfTwo(parameters_["b"])) || (id == "tent_map" && parameters_["s"] == 2.0)
           || (id == "beta_transformation" && parameters_["beta"] == std::round(parameters_["beta"]) && powerOfTwo(parameters_["beta"]));
}

double IntervalMap::parameter(const std::string& name) const {
    const auto found = parameters_.find(name);
    if (found == parameters_.end()) throw std::invalid_argument(identifier_ + " has no parameter " + name);
    return found->second;
}

MapPoint IntervalMap::point(double x) const {
    if (lower_ == -1) return symmetric(x, 1 - std::abs(x));
    const bool low = x < 0.5 * (lower_ + upper_);
    return {x, low ? x - lower_ : upper_ - x, low};
}

MapPoint IntervalMap::reduce(double x) const {
    if (circle_) { x -= std::floor(x); if (x >= 1) x = 0; }
    else x = std::clamp(x, lower_, upper_);
    return point(x);
}

double IntervalMap::lift(double x) const {
    const auto& id = identifier_;
    if (id == "circle_map")
        return x + parameter("omega") - parameter("k") / (2 * kPi) * std::sin(2 * kPi * x);
    if (id == "doubling_map") return parameter("b") * x;
    if (id == "beta_transformation") return parameter("beta") * x;
    if (id == "manneville_pomeau") return x + std::pow(x, 1 + parameter("alpha"));
    if (id == "gauss_map") return 1 / std::max(x, kTiny);
    return apply(x);
}

double IntervalMap::apply(double x) const {
    const auto& id = identifier_;
    if (id == "tent_map") return parameter("s") * std::min(x, 1 - x);
    if (circle_) { const double y = lift(x); return y - std::floor(y); }
    if (id == "logistic_map") return parameter("r") * x * (1 - x);
    if (id == "sine_map") return parameter("a") * std::sin(kPi * x);
    if (id == "cubic_map") { const double a = parameter("a"); return a * x * x * x + (1 - a) * x; }
    if (id == "chebyshev_map") return std::cos(parameter("n") * std::acos(std::clamp(x, -1.0, 1.0)));
    if (id == "unimodal_map") return 1 - parameter("a") * std::pow(std::abs(x), parameter("z"));
    if (id == "lorenz_map") {
        if (x == 0) return 0;
        return (x > 0 ? 1 : -1) * (parameter("a") * std::pow(std::abs(x), parameter("nu")) - 1);
    }
    throw std::invalid_argument("unknown interval map " + id);
}

double IntervalMap::derivative(double x) const {
    const auto& id = identifier_;
    if (id == "logistic_map") return parameter("r") * (1 - 2 * x);
    if (id == "tent_map") return x < 0.5 ? parameter("s") : -parameter("s");
    if (id == "doubling_map") return parameter("b");
    if (id == "beta_transformation") return parameter("beta");
    if (id == "gauss_map") return -1 / std::max(x * x, kTiny);
    if (id == "sine_map") return parameter("a") * kPi * std::cos(kPi * x);
    if (id == "cubic_map") { const double a = parameter("a"); return 3 * a * x * x + 1 - a; }
    if (id == "circle_map") return 1 - parameter("k") * std::cos(2 * kPi * x);
    if (id == "manneville_pomeau") { const double a = parameter("alpha"); return 1 + (1 + a) * std::pow(x, a); }
    if (id == "chebyshev_map") {
        const double n = parameter("n"), t = std::acos(std::clamp(x, -1.0, 1.0)), s = std::sin(t);
        return std::abs(s) < 1e-300 ? n * n * (x > 0 ? 1 : (static_cast<long>(n) % 2 ? 1 : -1)) : n * std::sin(n * t) / s;
    }
    if (id == "unimodal_map") {
        const double a = parameter("a"), z = parameter("z");
        return -a * z * (x < 0 ? -1 : 1) * std::pow(std::abs(x), z - 1);
    }
    if (id == "lorenz_map") {
        const double nu = parameter("nu");
        return parameter("a") * nu * std::pow(std::max(std::abs(x), kTiny), nu - 1);
    }
    throw std::invalid_argument("unknown interval map " + id);
}

double IntervalMap::logDerivative(const MapPoint& p) const {
    const auto& id = identifier_;
    const double floor = std::log(kTiny);
    if (id == "logistic_map") {   // |f'| = 2 r |x - 1/2|
        const double u = p.atLower ? p.x - 0.5 : 0.5 - p.gap;
        return std::max(std::log(2 * parameter("r") * std::abs(u)), floor);
    }
    if (id == "sine_map") {
        const double u = p.atLower ? p.x - 0.5 : 0.5 - p.gap;
        return std::max(std::log(parameter("a") * kPi * std::abs(std::sin(kPi * u))), floor);
    }
    if (id == "unimodal_map") {
        const double a = parameter("a"), z = parameter("z");
        return std::max(std::log(a * z) + (z - 1) * logAbs(p.x, p.gap), floor);
    }
    if (id == "lorenz_map") {
        const double a = parameter("a"), nu = parameter("nu");
        return std::log(a * nu) + (nu - 1) * std::max(logAbs(p.x, p.gap), floor);
    }
    return std::max(std::log(std::abs(derivative(p.x))), floor);
}

MapPoint IntervalMap::step(const MapPoint& p, std::uint64_t& jitter) const {
    const auto& id = identifier_;
    MapPoint next;
    if (id == "logistic_map") {   // 1 - f(x) = (1 - r/4) + r (x - 1/2)^2
        const double r = parameter("r");
        const double below = p.atLower ? 1 - p.x : p.gap, above = p.atLower ? p.x : 1 - p.gap;
        const double u = p.atLower ? p.x - 0.5 : 0.5 - p.gap;
        const double value = r * above * below, top = (1 - 0.25 * r) + r * u * u;
        next = value > 0.5 ? MapPoint{1 - top, std::max(top, 0.0), false} : MapPoint{value, value, true};
    } else if (id == "sine_map") {   // 1 - a sin(pi x) = (1 - a) + 2 a sin^2(pi u / 2)
        const double a = parameter("a"), u = p.atLower ? p.x - 0.5 : 0.5 - p.gap;
        const double value = a * std::sin(kPi * (p.atLower ? p.x : p.gap));
        const double s = std::sin(0.5 * kPi * u), top = (1 - a) + 2 * a * s * s;
        next = value > 0.5 ? MapPoint{1 - top, std::max(top, 0.0), false} : MapPoint{value, value, true};
    } else if (id == "unimodal_map") {   // after Lyapunov averages carrying 1 - |x| (research/koopman-renormalization)
        const double a = parameter("a"), z = parameter("z");
        const double y = p.gap < 0.5 ? 1 + powerMinusOne(p.gap, z) : std::pow(std::abs(p.x), z);   // |x|^z, and
        const double ym1 = p.gap < 0.5 ? powerMinusOne(p.gap, z) : y - 1;                            // |x|^z - 1, each exact
        const double value = 1 - a * y;
        next = value >= 0 ? symmetric(value, a * y) : symmetric(value, (2 - a) - a * ym1);
    } else if (id == "cubic_map") {   // 1 -+ f(x) = (1 -+ x)(a (x +- 1/2)^2 + 1 - a/4)
        const double a = parameter("a");
        const double onePlus = p.atLower ? p.gap : 2 - p.gap, oneMinus = p.atLower ? 2 - p.gap : p.gap;
        const double x = p.x;
        const double plus = onePlus * (a * (x - 0.5) * (x - 0.5) + 1 - 0.25 * a);    // 1 + f
        const double minus = oneMinus * (a * (x + 0.5) * (x + 0.5) + 1 - 0.25 * a);  // 1 - f
        const double value = a * x * x * x + (1 - a) * x;
        next = value < 0 ? symmetric(value, plus) : symmetric(value, minus);
    } else if (id == "chebyshev_map") {   // angles: x = cos t, T_n(x) = cos(n t)
        const double n = parameter("n");
        const double half = std::asin(std::sqrt(std::max(0.5 * p.gap, 0.0)));   // t/2 near +1, (pi - t)/2 near -1
        const double t = p.atLower ? kPi - 2 * half : 2 * half;
        double phi = std::fmod(n * t, 2 * kPi);
        if (phi > kPi) phi = 2 * kPi - phi;
        const double value = std::cos(phi);
        const double s = value >= 0 ? std::sin(0.5 * phi) : std::cos(0.5 * phi);
        next = symmetric(value, 2 * s * s);
    } else if (id == "lorenz_map") {   // f = sign(x)(a |x|^nu - 1)
        const double a = parameter("a"), nu = parameter("nu");
        const double sign = p.x < 0 ? -1 : 1;
        const double y = p.gap < 0.5 ? 1 + powerMinusOne(p.gap, nu) : std::pow(std::abs(p.x), nu);
        const double ym1 = p.gap < 0.5 ? powerMinusOne(p.gap, nu) : y - 1;
        const double grow = a * y;   // in [0, a]
        const double value = sign * (grow - 1);
        next = grow < 1 ? symmetric(value, grow) : symmetric(value, (2 - a) - a * ym1);
        if (p.x == 0) { const double t = uniform(jitter) * 0x1.0p-50; next = symmetric(t, 1 - t); }   // the jump itself: leave it to one side
    } else if (id == "tent_map") {
        const double s = parameter("s"), below = p.atLower ? p.x : p.gap;   // min(x, 1 - x)
        next = point(s * below);
    } else next = reduce(lift(p.x));
    if (jitter_) next = reduce(next.x + (2 * uniform(jitter) - 1) * 0x1.0p-50 * (upper_ - lower_));
    if (circle_ && next.x == 0) next = reduce(uniform(jitter));   // landed exactly on 0: restart the pseudo-orbit
    return next;
}

std::vector<double> IntervalMap::cuts() const {
    const auto& id = identifier_;
    std::vector<double> result;
    if (id == "logistic_map" || id == "tent_map" || id == "sine_map") result = {0.5};
    else if (id == "doubling_map") for (int k = 1; k < static_cast<int>(parameter("b")); ++k) result.push_back(k / parameter("b"));
    else if (id == "beta_transformation") for (int k = 1; k / parameter("beta") < 1; ++k) result.push_back(k / parameter("beta"));
    else if (id == "cubic_map") {
        const double a = parameter("a");
        if (a > 1) { const double c = std::sqrt((a - 1) / (3 * a)); result = {-c, c}; }
    } else if (id == "chebyshev_map") {
        const int n = static_cast<int>(parameter("n"));
        for (int k = n - 1; k >= 1; --k) result.push_back(std::cos(k * kPi / n));
    } else if (id == "unimodal_map" || id == "lorenz_map") result = {0.0};
    else if (id == "manneville_pomeau") {   // c + c^(1 + alpha) = 1
        double lo = 0, hi = 1;
        for (int i = 0; i < 100; ++i) { const double m = 0.5 * (lo + hi); (lift(m) < 1 ? lo : hi) = m; }
        result = {0.5 * (lo + hi)};
    } else if (id == "circle_map") {   // turning points (K > 1) and the points where the lift crosses an integer
        const std::size_t grid = 4096;
        std::vector<double> turns;
        const double k = parameter("k");
        if (k > 1) {
            const double t = std::acos(1 / k) / (2 * kPi);
            turns = {t, 1 - t};
        }
        result = turns;
        for (std::size_t i = 0; i < grid; ++i) {
            double a = double(i) / grid, b = double(i + 1) / grid;
            const double fa = std::floor(lift(a)), fb = std::floor(lift(b - 1e-15));
            if (fa == fb) continue;
            const double level = std::max(fa, fb);
            const bool rising = fb > fa;
            for (int j = 0; j < 80; ++j) { const double m = 0.5 * (a + b); ((lift(m) < level) == rising ? a : b) = m; }
            result.push_back(0.5 * (a + b));
        }
        std::sort(result.begin(), result.end());
        result.erase(std::remove_if(result.begin(), result.end(), [](double c) { return c <= 0 || c >= 1; }), result.end());
    }
    return result;
}

double IntervalMap::limitBelow(double cut) const {
    if (identifier_ == "lorenz_map" && cut == 0) return 1;
    if (circle_) { const double y = lift(cut); const double r = y - std::floor(y); return r < 1e-12 ? 1.0 : r; }
    return apply(cut);
}

double IntervalMap::limitAbove(double cut) const {
    if (identifier_ == "lorenz_map" && cut == 0) return -1;
    if (circle_) { const double y = lift(cut); const double r = y - std::floor(y); return 1 - r < 1e-12 ? 0.0 : r; }
    return apply(cut);
}

std::optional<double> IntervalMap::turningPoint() const {
    const auto& id = identifier_;
    if (id == "logistic_map" || id == "tent_map" || id == "sine_map") return 0.5;
    if (id == "unimodal_map") return 0.0;
    if (id == "chebyshev_map" && parameter("n") == 2) return 0.0;
    return std::nullopt;
}

std::vector<MapPoint> intervalMapPoints(const IntervalMap& map, double x0, std::size_t transient, std::size_t count,
                                        std::uint64_t seed) {
    std::vector<MapPoint> result;
    result.reserve(count);
    auto p = map.point(x0);
    std::uint64_t jitter = seed;
    for (std::size_t n = 0; n < transient + count; ++n) {
        if (n >= transient) result.push_back(p);
        p = map.step(p, jitter);
    }
    return result;
}

std::vector<double> intervalMapOrbit(const IntervalMap& map, double x0, std::size_t transient, std::size_t count,
                                     std::uint64_t seed) {
    std::vector<double> result;
    result.reserve(count);
    for (const auto& p : intervalMapPoints(map, x0, transient, count, seed)) result.push_back(p.x);
    return result;
}

}  // namespace dynsyslab::core
