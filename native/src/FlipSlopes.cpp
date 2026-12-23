// Multiplier slopes at flips and regularity of returns of planar cycles (core/FlipSlopes.hpp).
#include <dynsyslab/core/FlipSlopes.hpp>
#include <dynsyslab/core/ForcedOrbitShooting.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

double nearestMinusOne(const ForcedOrbit& o) {
    double best = std::numeric_limits<double>::quiet_NaN(), d = std::numeric_limits<double>::infinity();
    for (const auto& m : o.multipliers) {
        const double dist = std::abs(m + 1.0);
        if (dist < d) { d = dist; best = m.real(); }
    }
    return best;
}

double central(const DrivenFamily& family, const StroboscopicSettings& s, const FlipBifurcation& flip, double h, double tol) {
    double m[2];
    for (int i = 0; i < 2; ++i) {
        const auto sd = family(flip.amplitude + (i ? h : -h));
        const auto orbit = forcedOrbitShooting(*sd.first, sd.second, s, flip.orbit.points, flip.period, tol);
        m[i] = nearestMinusOne(orbit);
    }
    return (m[1] - m[0]) / (2 * h);
}

}  // namespace

MultiplierSlope flipMultiplierSlope(const DrivenFamily& family, const StroboscopicSettings& settings,
                                    const FlipBifurcation& flip, double step, double tolerance) {
    MultiplierSlope out;
    try {
        const double a = central(family, settings, flip, step, tolerance);
        const double b = central(family, settings, flip, step / 2, tolerance);
        out.slope = (4 * b - a) / 3;  // Richardson: both central differences carry h^2
        out.tolerance = std::abs(b - a);
        out.ok = std::isfinite(out.slope);
    } catch (const std::exception& e) {
        out.note = e.what();
    }
    return out;
}

RegularityReport regularityOfReturns(const ODESystem& system, const SinusoidalDriver& driver,
                                     const StroboscopicSettings& settings, const FlipBifurcation& flip,
                                     const RegularityOptions& opt) {
    const auto& pts = flip.orbit.points;
    const std::size_t p = pts.size();
    if (p == 0 || pts[0].size() != 2) throw std::invalid_argument("regularity of returns: a planar cycle is required");
    std::vector<std::array<double, 4>> dp(p);  // row-major DP at each cycle point
    double logDet = 0;
    for (std::size_t i = 0; i < p; ++i) {
        std::vector<double> mono;
        (void)stroboscopicMap(system, driver, settings, pts[i], &mono);
        for (int k = 0; k < 4; ++k) dp[i][k] = mono[k];
        logDet += std::log(std::abs(mono[0] * mono[3] - mono[1] * mono[2]));
    }
    RegularityReport rep;
    rep.period = p;
    rep.lambda = opt.lambda > 0 ? opt.lambda : std::exp(logDet / double(p));
    // E at every point by backward iteration: DP^{-1} expands the strongly contracting direction most, so a generic vector
    // converges to it, and no product of p matrices is formed (the small multiplier would underflow).
    std::vector<std::array<double, 2>> dir(p);
    std::array<double, 2> v{1.0, 0.37};
    for (int round = 0; round < 6; ++round)
        for (std::size_t k = p; k-- > 0;) {
            const auto& m = dp[k];
            const double det = m[0] * m[3] - m[1] * m[2];
            std::array<double, 2> w{(m[3] * v[0] - m[1] * v[1]) / det, (-m[2] * v[0] + m[0] * v[1]) / det};
            const double nrm = std::hypot(w[0], w[1]);
            v = {w[0] / nrm, w[1] / nrm};
            dir[k] = v;  // the direction at point k (a vector at point k+1 pulled back)
        }
    const double ll = std::log(rep.lambda);
    double lnL0 = 0, lnL1 = 0, rate0 = 0, rate1 = 0;
    for (std::size_t i = 0; i < p; ++i) {
        double c = 0, j = 0;  // ln |DF^m|E| and ln Jac^m
        for (std::size_t m = 1; m <= p; ++m) {
            const std::size_t k = (i + m - 1) % p;
            const auto& a = dp[k];
            const double d = (a[0] * a[3] - a[1] * a[2]);
            const auto& e = dir[k];
            c += std::log(std::hypot(a[0] * e[0] + a[1] * e[1], a[2] * e[0] + a[3] * e[1]));
            j += std::log(std::abs(d));
            const double x0 = c, x1 = 2 * c - j;
            const double mm = double(m);
            lnL0 = std::max({lnL0, (1 + opt.epsilon) * mm * ll - x0, x0 - (1 - opt.epsilon) * mm * ll});
            lnL1 = std::max({lnL1, (1 + opt.epsilon) * mm * ll - x1, x1 - (1 - opt.epsilon) * mm * ll});
            if (m == p && i == 0) { rate0 = x0 / mm; rate1 = x1 / mm; }
        }
    }
    rep.minL0 = std::exp(lnL0);
    rep.minL1 = std::exp(lnL1);
    rep.contractionRate = rate0;
    rep.dominationRate = rate1;
    double angle = 3.14159265358979;
    if (flip.flipVector.size() == 2) {
        const double n = std::hypot(flip.flipVector[0], flip.flipVector[1]);
        const double cross = std::abs(flip.flipVector[0] * dir[0][1] - flip.flipVector[1] * dir[0][0]) / n;
        angle = std::asin(std::min(1.0, cross));
    }
    rep.angle = angle;
    rep.regular = std::max(rep.minL0, rep.minL1) <= opt.maxL && angle > 1.0 / opt.maxL;
    return rep;
}

}  // namespace dynsyslab::core
