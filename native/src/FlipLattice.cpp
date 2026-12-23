// Flip lattice analysis (core/FlipLattice.hpp). Pure arithmetic on the lattice; the cycles are computed elsewhere.
#include <dynsyslab/core/FlipLattice.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

// The last value of a series and the largest difference between consecutive values over its last three terms.
void lastAndSpread(const std::vector<double>& v, double& last, double& spread) {
    std::vector<double> finite;
    for (const double x : v) if (std::isfinite(x)) finite.push_back(x);
    if (finite.empty()) return;
    last = finite.back();
    spread = 0;
    for (std::size_t i = finite.size() >= 3 ? finite.size() - 3 : 0; i + 1 < finite.size(); ++i)
        spread = std::max(spread, std::abs(finite[i + 1] - finite[i]));
}
}  // namespace

FlipLatticeAnalysis analyzeFlipLattice(const std::vector<FlipLatticeEntry>& e, const FlipLatticeOptions& o) {
    FlipLatticeAnalysis out;
    const std::size_t n = e.size();
    if (n < 3) throw std::invalid_argument("flip lattice: at least three flips are needed");
    for (std::size_t k = 0; k + 1 < n; ++k)
        if (!(e[k + 1].level == e[k].level + 1)) throw std::invalid_argument("flip lattice: levels must be consecutive");
    std::vector<double> inf, aSeries, thetaSeries, jac;
    // mu_inf from the universal delta at every consecutive pair; it is exact for a geometric lattice.
    for (std::size_t k = 0; k < n; ++k) {
        FlipLatticeRow r;
        r.level = e[k].level;
        r.mu = e[k].mu;
        r.slope = e[k].slope;
        if (k + 1 < n) r.muInfFromDelta = e[k + 1].mu + (e[k + 1].mu - e[k].mu) / (o.delta - 1);
        if (k >= 1 && k + 1 < n) {
            r.ratio = (e[k].mu - e[k - 1].mu) / (e[k + 1].mu - e[k].mu);
            r.muInfFromRatio = e[k + 1].mu + (e[k + 1].mu - e[k].mu) / (r.ratio - 1);
        }
        if (k + 1 < n && std::isfinite(e[k].slope) && std::isfinite(e[k + 1].slope))
            r.slopeRatio = std::abs(e[k + 1].slope / e[k].slope);
        if (std::isfinite(e[k].logDet) && std::isfinite(e[k].period) && e[k].period > 0) {
            r.logDetPerMap = e[k].logDet / e[k].period;
            r.predictedThin = std::exp(e[k].logDet);
            if (r.predictedThin <= o.thinBound && out.firstThinLevel == std::numeric_limits<std::size_t>::max())
                out.firstThinLevel = e[k].level;
        }
        out.rows.push_back(r);
    }
    // The limits use the levels of the window; mu_inf from the last pair inside it.
    std::size_t used = 0;
    for (std::size_t k = 0; k + 1 < n; ++k) {
        if (e[k].level < o.windowFirst || e[k].level > o.windowLast) continue;
        inf.push_back(out.rows[k].muInfFromDelta);
        ++used;
    }
    if (used < 2) throw std::invalid_argument("flip lattice: the window holds fewer than two pairs");
    lastAndSpread(inf, out.muInf, out.muInfSpread);
    for (std::size_t k = 0; k < n; ++k) {
        auto& r = out.rows[k];
        r.aFlip = std::pow(o.delta, double(e[k].level)) * std::abs(e[k].mu - out.muInf);
        if (std::isfinite(e[k].slope)) r.theta = std::abs(e[k].slope) * std::abs(out.muInf - e[k].mu);
        if (e[k].level < o.windowFirst || e[k].level > o.windowLast) continue;
        aSeries.push_back(r.aFlip);
        thetaSeries.push_back(r.theta);
        jac.push_back(r.logDetPerMap);
    }
    lastAndSpread(aSeries, out.aFlip, out.aFlipSpread);
    lastAndSpread(thetaSeries, out.theta, out.thetaSpread);
    double lastJac = kNaN, spread = kNaN;
    lastAndSpread(jac, lastJac, spread);
    out.jacobianPerMap = lastJac;
    out.jacobianSpread = spread;
    if (std::isfinite(o.referenceSlope) && std::isfinite(o.referenceMu) && std::isfinite(o.referenceMuInf)) {
        out.uE = o.referenceSlope * std::abs(o.referenceMu - o.referenceMuInf);
        out.uEOverBox = out.uE / o.boxRadius;
        out.boxDepthOffset = std::log(out.uEOverBox) / std::log(o.delta);
        for (auto& r : out.rows) {
            r.predictedSlopeU = out.uE / std::abs(r.mu - out.muInf);
            r.predictedBoxHalfWidth = o.boxRadius / r.predictedSlopeU;
        }
    }
    return out;
}

}  // namespace dynsyslab::core
