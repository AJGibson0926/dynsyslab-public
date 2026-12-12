// Multiple shooting for periodic orbits of any stability of a driven system, with multipliers, search and continuation
// (ForcedOrbitShooting.hpp). Method references: Keller 1968; Lust 2001, Int. J. Bifurcation Chaos 11:2389; Doedel et al.,
// AUTO-07P (2007). Crisis exponent: Grebogi, Ott, Romeiras & Yorke 1987, Phys. Rev. A 36:5365.
#include <dynsyslab/core/ForcedOrbitShooting.hpp>
#include <dynsyslab/numerics/Eigensystem.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;
using Points = std::vector<std::vector<double>>;

double wrapAngle(double a) { return a - 2 * kPi * std::round(a / (2 * kPi)); }

std::vector<double> difference(const std::vector<double>& a, const std::vector<double>& b, const StroboscopicSettings& s) {
    std::vector<double> d(a.size());
    for (std::size_t j = 0; j < a.size(); ++j) d[j] = a[j] - b[j];
    for (const auto i : s.angles) if (i < d.size()) d[i] = wrapAngle(d[i]);
    return d;
}

double norm(const std::vector<double>& v) { double s = 0; for (const double x : v) s += x * x; return std::sqrt(s); }

std::vector<double> wrapPoint(std::vector<double> x, const StroboscopicSettings& s) {
    for (const auto i : s.angles) if (i < x.size()) x[i] = wrapAngle(x[i]);
    return x;
}

// Dense LU with partial pivoting (the block-cyclic shooting matrix is small: n p unknowns).
std::vector<double> luSolve(std::vector<double> a, std::vector<double> b, std::size_t n) {
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t p = c;
        for (std::size_t r = c + 1; r < n; ++r) if (std::abs(a[r * n + c]) > std::abs(a[p * n + c])) p = r;
        if (a[p * n + c] == 0) throw std::runtime_error("multiple shooting: singular Newton matrix (a multiplier is 1)");
        if (p != c) { for (std::size_t k = 0; k < n; ++k) std::swap(a[p * n + k], a[c * n + k]); std::swap(b[p], b[c]); }
        const double pivot = a[c * n + c];
        for (std::size_t r = c + 1; r < n; ++r) {
            const double f = a[r * n + c] / pivot;
            if (f == 0) continue;
            for (std::size_t k = c; k < n; ++k) a[r * n + k] -= f * a[c * n + k];
            b[r] -= f * b[c];
        }
    }
    for (std::size_t c = n; c-- > 0;) {
        for (std::size_t k = c + 1; k < n; ++k) b[c] -= a[c * n + k] * b[k];
        b[c] /= a[c * n + c];
    }
    return b;
}

struct Evaluation {
    std::vector<double> residual;   // F_0, ..., F_{p-1}
    Points blocks;                  // DP(x_i)
    double size{}, largest{};       // 2-norm of F, largest per-period norm
};

Evaluation evaluate(const ODESystem& system, const SinusoidalDriver& driver, const StroboscopicSettings& s, const Points& x) {
    const std::size_t p = x.size(), n = x.front().size();
    Evaluation e;
    e.residual.resize(n * p);
    double total = 0;
    for (std::size_t i = 0; i < p; ++i) {
        std::vector<double> block;
        const auto image = stroboscopicMap(system, driver, s, x[i], &block);
        const auto d = difference(image, x[(i + 1) % p], s);
        const double r = norm(d);
        e.largest = std::max(e.largest, r);
        total += r * r;
        std::copy(d.begin(), d.end(), e.residual.begin() + std::ptrdiff_t(i * n));
        e.blocks.push_back(std::move(block));
    }
    e.size = std::sqrt(total);
    return e;
}

std::vector<double> multiply(const std::vector<double>& a, const std::vector<double>& b, std::size_t n) {
    std::vector<double> c(n * n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t k = 0; k < n; ++k)
            for (std::size_t j = 0; j < n; ++j) c[i * n + j] += a[i * n + k] * b[k * n + j];
    return c;
}

}  // namespace

std::vector<std::complex<double>> productMultipliers(const Points& blocks, std::size_t n) {
    if (blocks.empty()) throw std::invalid_argument("product multipliers: no blocks");
    std::vector<double> m = blocks.front();
    for (std::size_t i = 1; i < blocks.size(); ++i) m = multiply(blocks[i], m, n);
    if (n != 2) return numerics::eigensystem(m, n, false).eigenvalues;
    double det = 1;   // per-period determinants keep the small multiplier's relative accuracy
    for (const auto& b : blocks) det *= b[0] * b[3] - b[1] * b[2];
    const double tr = m[0] + m[3], disc = tr * tr / 4 - det;
    if (disc < 0) return {{tr / 2, std::sqrt(-disc)}, {tr / 2, -std::sqrt(-disc)}};
    const double big = tr / 2 + std::copysign(std::sqrt(disc), tr);
    return {{big, 0.0}, {big != 0 ? det / big : 0.0, 0.0}};
}

ForcedOrbit forcedOrbitShooting(const ODESystem& system, const SinusoidalDriver& driver, const StroboscopicSettings& s,
                                Points x, std::size_t period, double tolerance, std::size_t maxIterations) {
    if (period == 0 || x.empty()) throw std::invalid_argument("multiple shooting: period and guess must be nonempty");
    const std::size_t n = x.front().size();
    if (x.size() == 1)
        while (x.size() < period) x.push_back(stroboscopicMap(system, driver, s, x.back()));
    if (x.size() != period) throw std::invalid_argument("multiple shooting: give one guess point or one per period");
    const std::size_t size = n * period;
    if (size > 4096) throw std::invalid_argument("multiple shooting: n * period must not exceed 4096");
    for (auto& q : x) q = wrapPoint(q, s);
    Evaluation e = evaluate(system, driver, s, x);
    std::size_t it = 0;
    for (; it < maxIterations && e.largest > tolerance; ++it) {
        std::vector<double> a(size * size, 0.0), rhs(size);
        for (std::size_t i = 0; i < period; ++i) {
            const std::size_t next = (i + 1) % period;
            for (std::size_t r = 0; r < n; ++r) {
                for (std::size_t c = 0; c < n; ++c) a[(i * n + r) * size + i * n + c] += e.blocks[i][r * n + c];
                a[(i * n + r) * size + next * n + r] -= 1;
                rhs[i * n + r] = -e.residual[i * n + r];
            }
        }
        const auto dx = luSolve(std::move(a), std::move(rhs), size);
        bool improved = false;
        double lambda = 1;
        for (int halving = 0; halving < 12; ++halving, lambda /= 2) {   // damped Newton on the 2-norm of F
            Points trial = x;
            for (std::size_t i = 0; i < period; ++i)
                for (std::size_t r = 0; r < n; ++r) trial[i][r] += lambda * dx[i * n + r];
            for (auto& q : trial) q = wrapPoint(q, s);
            try {
                Evaluation t = evaluate(system, driver, s, trial);
                if (std::isfinite(t.size) && t.size < e.size) { x = std::move(trial); e = std::move(t); improved = true; break; }
            } catch (const std::exception&) {}
        }
        if (!improved) break;
    }
    if (!(e.largest <= tolerance))
        throw std::runtime_error("multiple shooting: Newton did not converge (residual " + std::to_string(e.largest) + ")");
    ForcedOrbit orbit;
    orbit.period = period;
    orbit.points = x;
    orbit.residual = e.largest;
    orbit.iterations = it;
    orbit.monodromy = e.blocks.front();
    for (std::size_t i = 1; i < period; ++i) orbit.monodromy = multiply(e.blocks[i], orbit.monodromy, n);
    orbit.multipliers = productMultipliers(e.blocks, n);
    return orbit;
}

OrbitStability orbitStability(const ForcedOrbit& orbit, double margin) {
    OrbitStability out;
    std::size_t stable = 0;
    for (const auto& m : orbit.multipliers) {
        if (std::abs(m) > 1 + margin) ++out.unstable;
        else if (std::abs(m) < 1 - margin) ++stable;
    }
    const std::size_t n = orbit.multipliers.size();
    out.type = out.unstable + stable < n ? "nonhyperbolic" : out.unstable == 0 ? "sink" : stable == 0 ? "source" : "saddle";
    out.crisisExponent = std::numeric_limits<double>::quiet_NaN();
    if (n == 2 && out.type == "saddle" && orbit.multipliers[0].imag() == 0 && orbit.multipliers[1].imag() == 0) {
        const double a = std::abs(orbit.multipliers[0].real()), b = std::abs(orbit.multipliers[1].real());
        const double au = std::max(a, b), as = std::min(a, b);
        out.crisisExponent = 0.5 + std::log(au) / std::abs(std::log(as));
    }
    return out;
}

std::size_t minimalPeriod(const ForcedOrbit& orbit, const StroboscopicSettings& s, double tolerance) {
    const std::size_t p = orbit.points.size();
    for (std::size_t d = 1; d < p; ++d)
        if (p % d == 0 && norm(difference(orbit.points[d], orbit.points[0], s)) < tolerance) return d;
    return p;
}

std::vector<ForcedOrbit> findForcedOrbits(const ODESystem& system, const SinusoidalDriver& driver, const StroboscopicSettings& s,
                                          const Points& seeds, std::size_t period, const OrbitSearchOptions& o) {
    std::vector<ForcedOrbit> found;
    for (const auto& seed : seeds) {
        ForcedOrbit orbit;
        try { orbit = forcedOrbitShooting(system, driver, s, {seed}, period, o.tolerance, o.maxIterations); }
        catch (const std::exception&) { continue; }
        if (o.minimalOnly && minimalPeriod(orbit, s, std::max(1e3 * o.tolerance, 1e-7)) != period) continue;
        bool known = false;
        for (const auto& f : found)
            for (const auto& q : f.points) known = known || norm(difference(q, orbit.points[0], s)) < o.distinctRadius;
        if (!known) found.push_back(std::move(orbit));
    }
    return found;
}

OrbitContinuation continueForcedOrbit(const ODESystem& system, const SinusoidalDriver& base, const StroboscopicSettings& s,
                                      const ForcedOrbit& start, double from, double to, double maxStep, double tolerance) {
    if (!(maxStep > 0)) throw std::invalid_argument("orbit continuation: maxStep must be positive");
    auto at = [&](double a) { SinusoidalDriver d = base; d.amplitude = a; return d; };
    OrbitContinuation out;
    out.orbit = start;
    out.reached = from;
    const double sign = to >= from ? 1.0 : -1.0;
    double h = std::min(maxStep, std::abs(to - from));
    Points previous;
    double previousAmplitude = from;
    const std::size_t p = start.points.size();
    while (sign * (to - out.reached) > 0) {
        const double b = sign * (to - out.reached) <= h ? to : out.reached + sign * h;
        if (b == out.reached) {
            out.stopReason = "amplitude step is below floating-point resolution";
            return out;
        }
        Points guess = out.orbit.points;
        if (!previous.empty()) {   // secant predictor
            const double t = (b - out.reached) / (out.reached - previousAmplitude);
            for (std::size_t i = 0; i < p; ++i) {
                const auto d = difference(out.orbit.points[i], previous[i], s);
                for (std::size_t j = 0; j < d.size(); ++j) guess[i][j] += t * d[j];
            }
        }
        bool ok = false;
        try {
            auto o = forcedOrbitShooting(system, at(b), s, guess, p, tolerance);
            double shift = 0;   // reject a jump to another branch
            for (std::size_t i = 0; i < p; ++i) shift = std::max(shift, norm(difference(o.points[i], guess[i], s)));
            if (shift < 0.05 && minimalPeriod(o, s) == minimalPeriod(out.orbit, s)) {
                previous = out.orbit.points;
                previousAmplitude = out.reached;
                out.orbit = std::move(o);
                out.reached = b;
                ++out.steps;
                h = std::min(1.5 * h, maxStep);
                ok = true;
            }
        } catch (const std::exception&) {}
        if (!ok) {
            h /= 2;
            if (h < 1e-9 * maxStep) { out.stopReason = "step fell below 1e-9 maxStep (fold or lost branch)"; return out; }
        }
    }
    out.complete = true;
    return out;
}

}  // namespace dynsyslab::core
