// Period-doubling cascades of a driven system (ForcedPeriodicOrbits.hpp): follow an attracting period-p orbit in the driver
// amplitude, or in a system parameter (DrivenFamily), in either direction, locate each flip (a multiplier through -1) by the
// Illinois method, and switch to the doubled orbit. Successive flip parameters give Feigenbaum's ratios (Feigenbaum 1978,
// J. Stat. Phys. 19:25); a window's cascade starts at the window's period (Metropolis, Stein & Stein 1973; its ratios tend
// to the same delta). Levels found are kept when a deeper one fails. Orbits are solved by single shooting on P^p or by
// multiple shooting (ForcedOrbitShooting.hpp; Lust 2001).
#include <dynsyslab/core/ForcedOrbitShooting.hpp>
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace dynsyslab::core {
namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;

double norm(const std::vector<double>& v) { double s = 0; for (const double x : v) s += x * x; return std::sqrt(s); }

double splitting(const ForcedOrbit& o, const StroboscopicSettings& s) {   // |x_0 - x_{p/2}|, angles wrapped
    std::vector<double> d = o.points[o.points.size() / 2];
    for (std::size_t i = 0; i < d.size(); ++i) d[i] -= o.points[0][i];
    for (const auto i : s.angles) if (i < d.size()) d[i] -= 2 * kPi * std::round(d[i] / (2 * kPi));
    return norm(d);
}

// The real multiplier nearest -1 and its eigenvector; +inf when there is no real multiplier.
double flipValue(const ForcedOrbit& o, std::vector<double>* vector) {
    const std::size_t n = o.points.front().size();
    double best = std::numeric_limits<double>::infinity();
    for (const auto& l : o.multipliers) {
        if (std::abs(l.imag()) > 1e-9 * (1 + std::abs(l.real()))) continue;
        if (std::abs(l.real() + 1) < std::abs(best + 1)) best = l.real();
    }
    if (!vector || !std::isfinite(best)) return best;
    // Null vector of M - best I: the row of the 2 x 2 (or the largest cofactor row in general) by inverse iteration.
    std::vector<double> a = o.monodromy, v(n, 1.0);
    for (std::size_t i = 0; i < n; ++i) a[i * n + i] -= best * (1 + 1e-12) + 1e-14;
    for (int it = 0; it < 3; ++it) {   // (M - (best + eps) I) w = v, normalized
        std::vector<double> m = a, b = v;
        for (std::size_t c = 0; c < n; ++c) {
            std::size_t p = c;
            for (std::size_t r = c + 1; r < n; ++r) if (std::abs(m[r * n + c]) > std::abs(m[p * n + c])) p = r;
            if (m[p * n + c] == 0) m[p * n + c] = 1e-300;
            if (p != c) { for (std::size_t k = 0; k < n; ++k) std::swap(m[p * n + k], m[c * n + k]); std::swap(b[p], b[c]); }
            for (std::size_t r = c + 1; r < n; ++r) {
                const double f = m[r * n + c] / m[c * n + c];
                for (std::size_t k = c; k < n; ++k) m[r * n + k] -= f * m[c * n + k];
                b[r] -= f * b[c];
            }
        }
        for (std::size_t c = n; c-- > 0;) {
            for (std::size_t k = c + 1; k < n; ++k) b[c] -= m[c * n + k] * b[k];
            b[c] /= m[c * n + c];
        }
        const double l = norm(b);
        for (std::size_t i = 0; i < n; ++i) v[i] = b[i] / l;
    }
    *vector = v;
    return best;
}

}  // namespace

FlipCascadeResult flipCascadeReport(const ODESystem& system, const SinusoidalDriver& base, const StroboscopicSettings& s,
                                    const std::vector<double>& start, const FlipCascadeOptions& o) {
    const std::shared_ptr<const ODESystem> shared(&system, [](const ODESystem*) {});   // borrowed, not owned
    return flipCascadeReport([&](double a) { SinusoidalDriver d = base; d.amplitude = a; return std::make_pair(shared, d); },
                             s, start, o);
}

FlipCascadeResult flipCascadeReport(const DrivenFamily& family, const StroboscopicSettings& s, const std::vector<double>& start,
                                    const FlipCascadeOptions& o) {
    if (o.amplitudeEnd == o.amplitudeStart || !(o.initialStep > 0) || o.startPeriod == 0)
        throw std::invalid_argument("flip cascade: needs amplitudeStart != amplitudeEnd, a positive initialStep and startPeriod >= 1");
    const double dir = o.amplitudeEnd > o.amplitudeStart ? 1.0 : -1.0;
    FlipCascadeResult result;
    std::size_t period = o.startPeriod;
    double a = o.amplitudeStart;
    auto stop = [&](const std::string& reason, double where) {
        result.stopReason = reason;
        result.stoppedAt = where;
        result.stoppedPeriod = period;
        return result;
    };
    auto solve = [&](double amp, const std::vector<std::vector<double>>& guess) {
        const auto [system, driver] = family(amp);
        if (o.multipleShooting) return forcedOrbitShooting(*system, driver, s, guess, period, o.orbitTolerance, o.maxNewtonIterations);
        return forcedPeriodicOrbit(*system, driver, s, guess.front(), period, o.orbitTolerance, o.maxNewtonIterations);
    };
    std::vector<double> x = start;
    ForcedOrbit orbit;
    try {
        const auto [system, driver] = family(a);
        for (std::size_t k = 0; k < o.settlePeriods; ++k) x = stroboscopicMap(*system, driver, s, x);
        orbit = solve(a, {x});
    } catch (const std::exception& e) {
        return stop(std::string("start orbit not found: ") + e.what(), a);
    }
    if (const auto d = minimalPeriod(orbit, s); d != period)
        return stop("start orbit has minimal period " + std::to_string(d) + ", not " + std::to_string(period), a);
    double h = o.initialStep;
    const double cap = std::abs(o.amplitudeEnd - o.amplitudeStart) / 4;
    while (result.flips.size() < o.levels) {
        double g = flipValue(orbit, nullptr) + 1;
        if (!(g > 0)) return stop("the followed orbit is not attracting across -1 (no real multiplier above -1)", a);
        // March until the multiplier passes -1.
        double b = a, gb = g;
        ForcedOrbit ob;
        bool bracketed = false, ended = false;
        for (int tries = 0; tries < 400 && !bracketed; ++tries) {
            if (a == o.amplitudeEnd) { ended = true; break; }
            b = a + dir * h;
            if (dir * (b - o.amplitudeEnd) > 0) b = o.amplitudeEnd;   // the last step lands on the end
            try { ob = solve(b, orbit.points); } catch (const std::exception&) { h /= 2; continue; }
            gb = flipValue(ob, nullptr) + 1;
            if (gb < 0) { bracketed = true; break; }
            a = b; g = gb; orbit = ob;
            h = std::min(1.25 * h, std::max(cap, o.initialStep));
        }
        if (ended) return stop("amplitude range ended before the next flip", a);
        if (!bracketed) return stop("no flip found in 400 marching steps", a);
        // Illinois regula falsi on g(A) = (multiplier nearest -1) + 1; lo is the attracting side.
        double lo = a, hi = b, glo = g, ghi = gb;
        ForcedOrbit olo = orbit, ohi = ob;
        int side = 0;
        std::string refineFailure;
        for (int it = 0; it < 100 && std::abs(hi - lo) > o.parameterTolerance * std::abs(hi); ++it) {
            double m = (lo * ghi - hi * glo) / (ghi - glo);
            if (!(m > std::min(lo, hi) && m < std::max(lo, hi))) m = 0.5 * (lo + hi);
            ForcedOrbit om;
            try { om = solve(m, olo.points); }
            catch (const std::exception& e) { refineFailure = e.what(); break; }
            const double gm = flipValue(om, nullptr) + 1;
            if (gm > 0) { lo = m; glo = gm; olo = om; if (side == -1) ghi /= 2; side = -1; }
            else { hi = m; ghi = gm; ohi = om; if (side == 1) glo /= 2; side = 1; }
        }
        FlipBifurcation flip;
        flip.period = period;
        flip.amplitude = std::abs(glo) <= std::abs(ghi) ? lo : hi;
        flip.orbit = std::abs(glo) <= std::abs(ghi) ? olo : ohi;
        flipValue(flip.orbit, &flip.flipVector);
        result.flips.push_back(flip);
        if (!refineFailure.empty())
            return stop("Newton failed while refining the flip of period " + std::to_string(period) + " (kept with bracket width " +
                            std::to_string(std::abs(hi - lo)) + "): " + refineFailure, flip.amplitude);
        if (result.flips.size() == o.levels) break;
        // The next gap: Feigenbaum's ratio once two gaps are known, else a fraction of the distance travelled.
        const std::size_t k = result.flips.size();
        const double gap = k >= 2 ? std::abs(result.flips[k - 1].amplitude - result.flips[k - 2].amplitude) / 4.669
                                  : std::abs(result.flips.back().amplitude - o.amplitudeStart) / 4.669;
        if (gap < 1e3 * o.parameterTolerance * std::abs(flip.amplitude)) return stop("next gap below the parameter tolerance", flip.amplitude);
        // Switch to the doubled orbit just past the flip: Newton on period 2p from the old orbit plus the flip direction.
        const double past = flip.amplitude + dir * 0.2 * gap;
        ForcedOrbit old;
        try { old = solve(past, ohi.points); }
        catch (const std::exception& e) { return stop(std::string("Newton failed on the old orbit past the flip: ") + e.what(), past); }
        std::vector<double> v;
        flipValue(old, &v);
        if (v.empty()) return stop("no real multiplier near -1 past the flip", past);
        period *= 2;
        bool found = false;
        for (double size = 1e-4; size < 1.0 && !found; size *= 1.5)
            for (const double sign : {1.0, -1.0}) {
                std::vector<double> guess = old.points.front();
                for (std::size_t i = 0; i < guess.size(); ++i) guess[i] += sign * size * v[i];
                try {
                    auto candidate = solve(past, {guess});
                    if (splitting(candidate, s) > 1e-7) { orbit = std::move(candidate); found = true; break; }
                } catch (const std::exception&) {}
            }
        if (!found) return stop("doubled orbit not found past the flip", past);
        a = past;
        h = gap / 8;
    }
    return stop("levels reached", result.flips.empty() ? a : result.flips.back().amplitude);
}

std::vector<FlipBifurcation> flipCascade(const ODESystem& system, const SinusoidalDriver& driver, const StroboscopicSettings& s,
                                         const std::vector<double>& start, const FlipCascadeOptions& o) {
    return flipCascadeReport(system, driver, s, start, o).flips;
}

}  // namespace dynsyslab::core
