#pragma once
// Period doubling of an enclosed planar map without new integration: from a complex Taylor model of a map F on an affine
// polydisc chart A (core/ComplexPeriodMap.hpp), the model of F^2 on a smaller chart B, F^2 = F o F with both F's read off
// the same model. It is valid when B and F(B) lie inside A; compose() checks both and throws otherwise, so a returned model
// is always an enclosure. With B the next renormalization window (centre near the critical point, scale 1/alpha), the
// sequence F_n = (F_{n-1})^2 on B_n is the renormalization R F = Lambda^{-1} F^2 Lambda of Feigenbaum (1979), Collet, Eckmann
// & Koch (1981) and de Carvalho, Lyubich & Martens (J. Stat. Phys. 121:611, 2005) written in fixed physical coordinates with
// affine rescalings Lambda: the Henon-like chart of dCLM changes only the coordinates in which the result is read, not the
// map. Composition is the Taylor-model composition (Makino & Berz, Int. J. Pure Appl. Math. 4:379, 2003).
#include <dynsyslab/core/ComplexPeriodMap.hpp>

namespace dynsyslab::core {

struct ChartedMap {          // a planar map enclosed on a chart: x, v are the map's value at chart.center + matrix z
    PolydiscChart chart;
    CTM x, v;
};

// F^2 on chart `next`, from F enclosed on F.chart. Throws std::domain_error when `next` or F(next) leaves F.chart.
[[nodiscard]] ChartedMap squareOnChart(const ChartedMap& F, const PolydiscChart& next);
// F restricted to a chart inside F.chart (one composition).
[[nodiscard]] ChartedMap restrictToChart(const ChartedMap& F, const PolydiscChart& next);

}  // namespace dynsyslab::core
