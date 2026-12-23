// Band merges as homoclinic tangencies (to O(b_k); HomoclinicTangency.hpp) on the Taylor period map, with the Lyapunov
// exponent at each (BandMergeLyapunov.hpp).
// Grebogi, Ott & Yorke 1983; Benettin et al. 1980; Huberman & Rudnick 1980.
#include <dynsyslab/core/BandMergeLyapunov.hpp>
#include <dynsyslab/core/AttractorCensus.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
constexpr double kFlipMergeRatio = 5.32441;   // u_E / u_F of Theorem T: delta / rho_inf
constexpr double kAlpha = 2.502907875;        // Feigenbaum's spatial scaling
}  // namespace

BandMergeLevels bandMergeLevels(TaylorPeriodMap& map, const BandMergeLevelOptions& o) {
    if (map.dimension() != 2) throw std::invalid_argument("band merge levels: the map must be planar");
    if (o.flips.size() < std::max<std::size_t>(4, o.levels)) throw std::invalid_argument("band merge levels: need at least max(4, levels) flips");
    if (o.start.size() != 2) throw std::invalid_argument("band merge levels: start state");
    const auto prediction = predictMerges(o.flips, o.levels);
    BandMergeLevels out;
    out.accumulation = prediction.accumulation;
    const PlanarFamily family = [&map](double a, double* z, double* j) {
        map.setAmplitude(a);
        std::vector<double> m;
        const auto y = map.flow({z[0], z[1]}, 1, j ? &m : nullptr);
        z[0] = y[0]; z[1] = y[1];
        if (j) for (std::size_t i = 0; i < 4; ++i) j[i] = m[i];
    };
    std::vector<double> x = o.start;
    const double ainf = prediction.accumulation;
    for (std::size_t k = 1; k <= o.levels; ++k) {
        BandMergeLevel level;
        level.level = k;
        level.saddlePeriod = std::size_t(1) << (k - 1);
        level.predicted = prediction.merges[k - 1];
        // 1. The cycle that flip k destabilizes, while it still attracts.
        const double ak = o.flips[k - 1];
        const double gap = k >= 2 ? ak - o.flips[k - 2] : (o.flips[1] - o.flips[0]) * 4.6692;
        const double as = ak - o.before * gap;
        map.setAmplitude(as);
        map.advance(x.data(), o.settle);
        auto cycle = periodMapCycle(map, x, level.saddlePeriod);
        if (!cycle.converged || cycle.period != level.saddlePeriod) {
            level.error = "the period-" + std::to_string(level.saddlePeriod) + " cycle was not found before flip " + std::to_string(k);
            out.levels.push_back(std::move(level));
            continue;
        }
        // 2. The tangency. Each point of the saddle orbit may lead the search to a different fold of W^u, and W^u(Q) has
        //    tangencies with W^s(Q) other than the first contact with the attractor; the merge is the tangency closest to
        //    the prediction from the flips. Theorem T (research/theory-compendium/PROOFS-2026-12-19.md) gives the cross-check
        //    (a_inf - a_k) / (m_k - a_inf) -> delta / rho_inf = 5.32441.
        level.theoremPrediction = ainf + (ainf - ak) / kFlipMergeRatio;
        auto t = o.tangency;
        t.period = level.saddlePeriod;
        t.saddleParameter = as;
        t.start = level.predicted;
        t.second = level.predicted + 1e-3 * (level.predicted - ainf);
        t.angles = map.settings().angles;
        //    The bands near Q shrink by |alpha| = 2.5029 per level (Feigenbaum 1978), so the fundamental domain does too; when
        //    no fold comes near W^s(Q), a domain 2.5 times nearer and then farther is tried.
        const std::size_t tries = std::min<std::size_t>(cycle.points.size(), std::max<std::size_t>(1, o.saddlePoints));
        const double segment = o.tangency.segment / std::pow(kAlpha, double(k - 1));
        std::string lastError;
        double bestMiss = std::numeric_limits<double>::infinity();
        for (std::size_t trial = 0; trial < 3 * tries; ++trial) {
            const std::size_t j = trial % tries, scale = trial / tries;
            if (scale > 0 && level.candidates) break;
            t.segment = segment * (scale == 0 ? 1.0 : scale == 1 ? 1 / 2.5 : 2.5);
            t.saddleGuess = cycle.points[j];
            try {
                const auto h = homoclinicTangency(family, t);
                ++level.candidates;
                const double miss = std::abs(h.parameter - level.predicted);
                if (miss < bestMiss) {
                    bestMiss = miss;
                    level.merge = h.parameter;
                    level.refinement = h.refinement;
                    level.saddle = h.saddle;
                    level.unstable = h.unstable;
                    level.stable = h.stable;
                }
                if (miss < o.acceptance * std::abs(level.predicted - ainf)) break;
            } catch (const std::exception& e) {
                lastError = e.what();
            }
        }
        if (!level.candidates) {
            level.error = lastError;
            out.levels.push_back(std::move(level));
            continue;
        }
        level.flipMergeRatio = (ainf - ak) / (level.merge - ainf);
        if (k < o.flips.size()) level.rho = (level.merge - ainf) / (ainf - o.flips[k]);
        // 3. Lyapunov exponent at the merge.
        if (o.lyapunov) {
            map.setAmplitude(level.merge);
            const auto starts = o.lyapunovStarts.empty() ? std::vector<std::vector<double>>{x} : o.lyapunovStarts;
            double sum = 0;
            for (const auto& s : starts) {
                const auto r = periodMapLyapunov(map, s, o.lyapunovOptions);
                level.lyapunov.push_back(r.exponent);
                level.standardError.push_back(r.standardError);
                sum += r.exponent;
            }
            level.scaledLyapunov = double(std::size_t(1) << k) * sum / double(starts.size());
        }
        // 4. Band counts on both sides, and the statistical bracket.
        const double eps = level.merge - ainf;
        if (o.bandCheck) {
            map.setAmplitude(ainf + (1 - o.checkOffset) * eps);
            level.bandsBelow = periodMapBandCount(map, x, o.settle, o.bandOptions).bands;
            map.setAmplitude(ainf + (1 + o.checkOffset) * eps);
            level.bandsAbove = periodMapBandCount(map, x, o.settle, o.bandOptions).bands;
        }
        if (o.statistical) {
            auto bo = o.bandOptions;
            bo.maxLevel = k;
            const auto separated = [&](double a) {
                map.setAmplitude(a);
                return periodMapBandCount(map, x, o.settle, bo).bands >= (std::size_t(1) << k);
            };
            const double epsT = level.theoremPrediction - ainf;
            const auto [lo, hi] = bandMergeBracket(separated, ainf + 0.8 * epsT, ainf + 1.25 * epsT, o.bisectionSteps);
            level.statisticalLow = lo;
            level.statisticalHigh = hi;
        }
        out.levels.push_back(std::move(level));
    }
    for (std::size_t k = 1; k + 1 < out.levels.size(); ++k) {
        const auto& a = out.levels[k - 1]; const auto& b = out.levels[k]; const auto& c = out.levels[k + 1];
        if (a.error.empty() && b.error.empty() && c.error.empty()) out.mergeRatios.push_back((a.merge - b.merge) / (b.merge - c.merge));
    }
    return out;
}

}  // namespace dynsyslab::core
