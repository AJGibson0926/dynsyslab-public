#pragma once
// Level frames of a forced oscillator near the accumulation amplitude, and the automatic tilt of the forward chart
// (floating point only: design values for core/CertificateDesign.hpp; nothing here is part of a proof).
// Port of research/koopman-renormalization/henon-like-study/{levels_wu,multipliers}.py and the tilt study of
// docs/architecture/FORWARD_CHART_CERTIFICATE.md ("Choosing the tilt").
//
//  - Saddles: the period-2^n orbit is found where it attracts (between flips n - 1 and n), by settling and Newton's
//    method on P^N(x) = x, then followed to the target amplitude by natural-parameter continuation.
//  - Level n (N = 2^n): the unstable manifold W^u of the period-N saddle nearest the previous critical point, from seeds
//    on one fundamental domain; its branch between the two folds fixes the window; the transversal sigma = Gamma(pi) is a
//    least-squares polynomial; f(pi) = pi(F(o + pi u + Gamma(pi) e)) on Chebyshev-Lobatto nodes; critical point c,
//    Lambda = f(c) - c and f~(t) = (f(c + Lambda t) - c) / Lambda, so f~(0) = 1, f~'(0) = 0 as for g (Collet & Eckmann
//    1980; Feigenbaum 1978). The frame (o, u, e) is the period-1 saddle and its eigenvectors, kept at every level.
//  - Distances to the Feigenbaum fixed point g (Lanford 1982): sup |f~ - g| on [-1, 1]; after the best conjugacy
//    h(t) = t + t (t - 1) p(t) (Feigenbaum 1979) by Gauss-Newton; and a Bernstein-ellipse estimate of the conjugated
//    difference on the disc |t| <= r (Trefethen, Approximation Theory and Approximation Practice, 2013, ch. 8).
//  - Tilt: e' = (e + t u) / |e + t u| (tiltedFrame). The forward chart (pi' o F, pi') needs dX/ds away from zero on
//    Psi'^{-1}(D x D); the tilt with the largest sampled min |dX/ds| is chosen (de Carvalho, Lyubich & Martens 2005 for
//    the Henon-like form that the chart must give).
// The oscillator is the one of ChartOracle: x'' + beta x' + a sin x + linear x + cubic x^3 - bias = kappa gamma
// cos(omega t + phase), integrated by fixed-step DOP853 with the variational equation (Hairer, Norsett & Wanner 1993, II.10).
#include <dynsyslab/core/CertificateDesign.hpp>

#include <array>
#include <limits>
#include <string>
#include <vector>

namespace dynsyslab::core {

// P^periods(x) of the oscillator of `map` (its frame is ignored) with DP^periods (row-major) when jacobian is given.
// With angle, x[0] is wrapped into [-pi, pi) after every period.
[[nodiscard]] std::array<double, 2> oscillatorPower(const ChartOracle& map, std::array<double, 2> x, double gamma, int periods,
                                                    int steps, bool angle, std::array<double, 4>* jacobian = nullptr);

struct LevelFrameOptions {
    int maxLevel{5};
    int steps{2048};                     // DOP853 steps per forcing period (as levels_wu.py; fewer make level 5's disc erratic)
    std::vector<double> flips;           // gamma_k of the 2^k -> 2^(k+1) flips, k = 0, 1, ... (at least maxLevel of them)
    std::array<double, 2> start{0, 0};   // a state attracted to the period-1 orbit just below the first flip
    bool angle{true};                    // x is an angle, compared modulo 2 pi
    double window{0};                    // |Lambda_0| guess; 0: the spread of the period-2 saddle along u
    int seeds{40};
    double reach{2.5};
    int nodes{41};
    int transversalDegree{6};
    bool autoDegree{true};               // if transversalDegree fails (or its conjugacy distance is >= 0.1), try lower degrees
    double discRadius{1.2};
    int conjugacyTerms{4};
};

struct LevelFrameRow {
    int n{}, N{};
    double jacobian{};                    // b_N = det DP^N = exp(-beta N 2 pi / omega)
    double unstableMultiplier{};          // a_u of the period-N saddle
    std::array<double, 2> anchor{};       // the saddle point nearest the previous critical point
    ForwardChartFrame frame;              // critical point, origin o, u, e, lambda = Lambda_n, piC (empty lambda at n = 0)
    double distanceRaw{std::numeric_limits<double>::quiet_NaN()};        // sup |f~ - g| on [-1, 1]
    double distanceConjugate{std::numeric_limits<double>::quiet_NaN()};  // after the best conjugacy
    double discConjugate{std::numeric_limits<double>::quiet_NaN()};      // estimate on |t| <= discRadius
    double fixedPointMultiplier{std::numeric_limits<double>::quiet_NaN()};  // f~'(x*) at f~'s fixed point (tends to g'(x*))
    double transversalResidual{std::numeric_limits<double>::quiet_NaN()};
    std::vector<double> nodesPi, nodesValue;   // the 1-D map f(pi) at the Lobatto nodes of the last pass (levels_wu f_nodes_*)
    std::vector<double> residual;         // h(f~(t)) - g(h(t)) at t = -1, -0.99, ..., 1 (empty at n = 0)
    std::vector<double> conjugacy;        // p of the best conjugacy h(t) = t + t (t - 1) p(t), ascending (design's "h")
    int branchPoints{0};
    int transversalDegree{0};             // the degree chosen for this level
};

// Rows for n = 0 .. maxLevel at amplitude gamma. Row 0 carries only the window (no reliable 1-D reduction at P itself).
// Throws when a saddle cannot be found or a branch has too few points; with `stopped`, a failure above level 1 instead
// ends the rows there and says why.
[[nodiscard]] std::vector<LevelFrameRow> levelFrames(const ChartOracle& map, double gamma, const LevelFrameOptions& options,
                                                     std::string* stopped = nullptr);

// The accumulation amplitude refined by the level frames themselves: starting from gamma0 (an extrapolation of the flips,
// good to about 1e-8), Newton steps on the unstable direction of renormalization at the deepest level reached (see
// LevelFrames.cpp). `step` is the forward-difference step in gamma. A step is kept only when it lowers that level's
// conjugacy distance; rows are those at the returned gamma.
struct AccumulationRefinement {
    double gamma{0};
    int level{0};                        // the level used (0: no refinement)
    std::vector<double> steps;           // the Newton steps tried
    std::vector<LevelFrameRow> rows;
};
[[nodiscard]] AccumulationRefinement refineAccumulation(const ChartOracle& map, double gamma0, double step,
                                                        const LevelFrameOptions& options, std::string* stopped = nullptr);

struct TiltOptions {
    std::vector<double> candidates;       // empty: -0.10, -0.09, ..., 0.10
    std::vector<double> y{-1.25, -0.75, -0.25, 0.25, 0.75, 1.25};   // real slices Y
    double sReal{12}, sImag{6};           // s samples on [-sReal, sReal] x [0, sImag] (the chart is real: conjugates follow)
    int nReal{25}, nImag{7};
    double c{0.7}, rho{1.5};              // D = {|x^2 - c| < rho}
};
struct TiltScore { double tilt{}, minSlope{}; int points{}; };
struct TiltChoice { double tilt{0}; std::vector<TiltScore> scores; };
// The tilt whose chart has the largest min |dX/ds| over the sampled points with X and Y in D (ties: the smaller |t|).
[[nodiscard]] TiltChoice chooseTilt(const ChartOracle& oracle, double gamma, const TiltOptions& options);

// The Feigenbaum fixed point g and g' on the real line (midpoints of the certified series; g' by the complex step).
[[nodiscard]] double feigenbaumReal(double x);
[[nodiscard]] double feigenbaumDerivative(double x);

}  // namespace dynsyslab::core
