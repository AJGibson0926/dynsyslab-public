// Period-doubling cascades of a driven system (ForcedPeriodicOrbits.hpp): follow an attracting period-p orbit in the driver
// amplitude, or in a system parameter (DrivenFamily), in either direction, locate each flip (a multiplier through -1) by the
// Illinois method, and switch to the doubled orbit. Successive flip parameters give Feigenbaum's ratios (Feigenbaum 1978,
// J. Stat. Phys. 19:25); a window's cascade starts at the window's period (Metropolis, Stein & Stein 1973; its ratios tend
// to the same delta). Levels found are kept when a deeper one fails. Orbits are solved by single shooting on P^p (Newton with
// a capped step) or by multiple shooting (ForcedOrbitShooting.hpp; Lust 2001).
//
// Flips are bracketed on the sign of chi = det(DP^p + I) (FlipCascadeSupport.hpp). At small damping per orbit period the
// multipliers of a newborn orbit are a complex pair that meets the negative axis only just before the next flip; a bracket on
// the real multiplier nearest -1 stepped over that short window and missed flips (pipeline gap G2). The doubled orbit is seeded
// along the -1 eigenvector of the old orbit past the flip, and the nearest converged cycle of minimal period 2p inside the
// stability window is kept. Each flip reports ln |det DP^p| along its orbit: s = -ln det is the area shrink per orbit period,
// the variable of the dissipative crossover of the ratios (Zisook 1981, Phys. Rev. A 24:1640; van der Weele, Capel, Calkoen &
// Post 1986, Physica A 135; Quispel 1985, Phys. Lett. A 107; docs/architecture/CASCADE_ANALYSIS.md).
#include <dynsyslab/core/ForcedOrbitShooting.hpp>
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>

#include "FlipCascadeSupport.hpp"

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

double distance(const std::vector<double>& x, const std::vector<double>& y, const StroboscopicSettings& s) {
    std::vector<double> d = y;
    for (std::size_t i = 0; i < d.size(); ++i) d[i] -= x[i];
    for (const auto i : s.angles) if (i < d.size()) d[i] -= 2 * kPi * std::round(d[i] / (2 * kPi));
    return norm(d);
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
        return detail::cappedPeriodicOrbit(*system, driver, s, guess.front(), period, o.orbitTolerance, o.maxNewtonIterations,
                                           o.newtonStepCap, nullptr);
    };
    // The flip test: chi = det(DP^p + I) (default) or 1 + (the real multiplier nearest -1); positive on the attracting side.
    auto test = [&](const ForcedOrbit& orbit) {
        if (o.determinantBracket) return detail::flipDeterminant(orbit.monodromy, orbit.points.front().size());
        return detail::nearestFlipMultiplier(orbit, nullptr) + 1;
    };
    // A march step whose orbit jumped away from the followed one (single shooting) is refused and the step shortened.
    const double jump = o.newtonStepCap > 0 && !o.multipleShooting ? 5 * o.newtonStepCap : std::numeric_limits<double>::infinity();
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
    double largest = std::max(cap, o.initialStep);   // the march's longest step (an eighth of the predicted gap after level 1)
    while (result.flips.size() < o.levels) {
        double g = test(orbit);
        if (!(g > 0)) return stop("the followed orbit is not attracting across -1 (no real multiplier above -1)", a);
        // March until the test changes sign.
        double b = a, gb = g;
        ForcedOrbit ob;
        bool bracketed = false, ended = false;
        for (int tries = 0; tries < 4000 && !bracketed; ++tries) {
            if (a == o.amplitudeEnd) { ended = true; break; }
            b = a + dir * h;
            if (dir * (b - o.amplitudeEnd) > 0) b = o.amplitudeEnd;   // the last step lands on the end
            try { ob = solve(b, orbit.points); } catch (const std::exception&) { h /= 2; continue; }
            // A step may not move the orbit by more than half its splitting |x_0 - x_{p/2}| (the distance to the orbit it
            // doubled from), nor land on that orbit: near its birth the cycle moves like the square root of the parameter.
            const double split = period >= 2 && period % 2 == 0 ? splitting(orbit, s) : std::numeric_limits<double>::infinity();
            if (distance(orbit.points.front(), ob.points.front(), s) > std::min(jump, 0.5 * split) ||
                (period >= 2 && period % 2 == 0 && splitting(ob, s) <= 1e-7)) { h /= 4; continue; }
            gb = test(ob);
            if (gb < 0) { bracketed = true; break; }
            a = b; g = gb; orbit = ob;
            h = std::min(1.25 * h, largest);
            if (!(h > 1e-15 * (1 + std::abs(a)))) break;
        }
        if (ended) return stop("amplitude range ended before the next flip", a);
        if (!bracketed) return stop("no flip found in 4000 marching steps", a);
        // Illinois regula falsi on the test function; lo is the attracting side.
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
            if (period >= 2 && period % 2 == 0 && splitting(om, s) <= 1e-7) { refineFailure = "the orbit fell onto half its period"; break; }
            const double gm = test(om);
            if (gm > 0) { lo = m; glo = gm; olo = om; if (side == -1) ghi /= 2; side = -1; }
            else { hi = m; ghi = gm; ohi = om; if (side == 1) glo /= 2; side = 1; }
        }
        FlipBifurcation flip;
        flip.period = period;
        flip.amplitude = std::abs(glo) <= std::abs(ghi) ? lo : hi;
        flip.orbit = std::abs(glo) <= std::abs(ghi) ? olo : ohi;
        (void)detail::nearestFlipMultiplier(flip.orbit, &flip.flipVector);
        {
            const auto [system, driver] = family(flip.amplitude);
            flip.logDet = detail::orbitLogDeterminant(*system, driver, s, flip.orbit);
        }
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
        // Switch to the doubled orbit just past the flip: the old orbit there is a saddle with a multiplier below -1; seed
        // Newton on period 2p along its eigenvector, both ways at growing distances, and keep the nearest cycle of minimal
        // period 2p in the stability window (the newborn branch, not a distant coexisting cycle).
        const double past = flip.amplitude + dir * 0.2 * gap;
        ForcedOrbit old;
        try { old = solve(past, ohi.points); }
        catch (const std::exception& e) { return stop(std::string("Newton failed on the old orbit past the flip: ") + e.what(), past); }
        std::vector<double> v;
        (void)detail::nearestFlipMultiplier(old, &v);
        if (v.empty()) return stop("no real multiplier near -1 past the flip", past);
        period *= 2;
        bool found = false;
        double best = std::numeric_limits<double>::infinity();
        for (double size = 1e-5; size < 0.5 && !found; size *= 1.5)
            for (const double sign : {1.0, -1.0}) {
                std::vector<double> guess = old.points.front();
                for (std::size_t i = 0; i < guess.size(); ++i) guess[i] += sign * size * v[i];
                try {
                    auto candidate = solve(past, {guess});
                    if (splitting(candidate, s) <= 1e-7 || !detail::inStabilityWindow(candidate)) continue;
                    const double d = distance(old.points.front(), candidate.points.front(), s);
                    if (d < best) { best = d; orbit = std::move(candidate); }
                    found = true;
                } catch (const std::exception&) {}
            }
        if (!found) return stop("doubled orbit not found past the flip", past);
        a = past;
        h = gap / 8;
        // Marching steps of an eighth of the predicted gap once two gaps are known; after the first flip the gap is unknown
        // (the distance from the start says nothing about it), so the step may grow as on the first level.
        if (k >= 2) largest = h;
    }
    return stop("levels reached", result.flips.empty() ? a : result.flips.back().amplitude);
}

std::vector<FlipBifurcation> flipCascade(const ODESystem& system, const SinusoidalDriver& driver, const StroboscopicSettings& s,
                                         const std::vector<double>& start, const FlipCascadeOptions& o) {
    return flipCascadeReport(system, driver, s, start, o).flips;
}

}  // namespace dynsyslab::core
