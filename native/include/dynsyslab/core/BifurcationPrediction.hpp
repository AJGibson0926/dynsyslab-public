#pragma once
// Prediction of a whole bifurcation diagram from its first few period-doubling points.
//
// A dissipative system whose attracting orbits double and then turn chaotic belongs, near the accumulation point, to the
// universality class of the unimodal maps (Feigenbaum 1978, J. Stat. Phys. 19:25; Collet, Eckmann & Koch 1981, J. Stat.
// Phys. 25:1 for dissipative maps of the plane). One reference family, the logistic map f_r(x) = r x (1 - x), then serves
// as a template. Its order of windows is that of every unimodal family (Metropolis, Stein & Stein 1973, J. Combin. Theory
// A 15:25; Milnor & Thurston 1988, LNM 1342:465), and its critical-orbit curves Q_n(r) = f_r^n(1/2) bound the chaotic
// bands (the "Q curves" of Ross, Odell & Cremer, Shadow Curves in the bifurcation diagrams of one-dimensional maps).
//
// Only two things are fitted to the system, both from computed flips:
//   parameter   a(r) = a_inf + c1 (r - r_inf) + c2 (r - r_inf)^2, through the deepest three flips supplied (affine with two);
//   state       x_system = q0 + q1 x + q2 x^2 + (a - a_n) (q3 + q4 x) per component: the orbit's position drifts with the
//               parameter. Least squares on the cycles of the deepest three flips, each matched in time order.
// Far from the accumulation point the template is an approximation, not a theorem: it assumes the attractor stays in one
// unimodal family and it cannot see coexisting attractors. Compare with a computed diagram before relying on it.
#include <cstddef>
#include <string>
#include <vector>

namespace dynsyslab::core {

struct PredictionFlip {
    double amplitude{};                          // a_k: the parameter where the orbit of period 2^(k-1) doubles
    std::vector<std::vector<double>> cycle;      // its 2^(k-1) points in time order
};

struct PredictionOptions {
    double first{}, last{};                      // parameter interval of the diagram
    std::size_t columns{900}, transient{600}, samples{96}, critical{6};
};

struct PredictionMark { std::string name; double parameter{}; };

struct BifurcationPrediction {
    double accumulation{};
    std::vector<double> parameterMap;            // {a_inf, c1, c2}
    std::vector<std::vector<double>> stateMap;   // per component {q0, ..., q4}
    double reference{};                          // a_n of the state map
    double fitResidual{};                        // largest state error on the fitted cycles
    std::vector<PredictionMark> flips, merges, windows;   // flips from the first not supplied; band merges; superstable windows
    std::vector<double> parameters;              // the column grid (only columns inside the template's range)
    std::vector<std::vector<std::vector<double>>> orbit;     // [component][column][sample]
    std::vector<std::vector<std::vector<double>>> critical;  // [component][n][column], n = 0 is Q_1
    std::vector<std::vector<double>> saddle;     // [component][column]: the unstable fixed point P_1
    // The template parameter r of a system parameter, NaN outside the fitted range.
    [[nodiscard]] double templateParameter(double amplitude) const;
    [[nodiscard]] double systemParameter(double r) const;
};

// Needs two to six flips in order k = 1, 2, ..., each with its 2^(k-1) cycle points.
[[nodiscard]] BifurcationPrediction predictBifurcation(const std::vector<PredictionFlip>& flips, const PredictionOptions& options);

}  // namespace dynsyslab::core
