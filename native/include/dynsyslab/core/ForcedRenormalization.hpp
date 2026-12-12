#pragma once
// The one-dimensional profile of a period-doubling renormalization of a strongly dissipative planar period map, measured
// against the Feigenbaum fixed point (FeigenbaumFixedPoint.hpp). Numerical evidence, not an enclosure.
//
// Setting. P is the stroboscopic map of a planar driven system (ForcedPeriodicOrbits.hpp) with |det DP| = b small, and x0
// a saddle of period p = 2^m with multipliers mu_u < -1 and mu_s = b^p / mu_u. Near the accumulation of a period-doubling
// cascade, P^p near the right cycle point is the m-th renormalization R^m P. For dissipative Henon-like maps
// R^m F = (f_m(x) - b^{2^m} a(x) y (1 + O(rho^m)), x) with f_m -> g* (de Carvalho, Lyubich & Martens 2005, J. Stat. Phys.
// 121:611, Thms 4.1 and 7.9), so the one-dimensional part f_m carries everything but terms of order b^{2^m}.
//
// Construction of f_m (the 1D reduction along the unstable manifold):
//  1. The local unstable manifold W of x0 is grown from seeds x0 + t v_u, t in one fundamental domain [t0, t0 |mu_u|),
//     iterated by P^p; each iterate is the next band of W, alternating sides. W is cut at its first turning point on
//     each side (the folds), where it stops being a graph over the unstable direction.
//  2. Coordinate s = l_u . (z - x0), with l_u the left eigenvector of mu_u (projection along the stable eigendirection).
//     The 1D map is s -> l_u . (P^p(z(s)) - x0) on W; P^p of a band is the next band, so it comes free.
//  3. Affine normalization: critical point s_c to 0, critical value to 1: h(x) = (f(s_c + A x) - s_c) / A,
//     A = f(s_c) - s_c. Then h(0) = 1, h'(0) = 0, h is defined on [h(1), 1] (the arc between the folds).
//  4. Aligned even form. A unimodal h equals 1 - k u_h(x)^2 with u_h(x) = sign(x) sqrt((1 - h(x)) / k), k = 1 - h(1), an
//     analytic diffeomorphism when the critical point is non-degenerate, so u_h h u_h^{-1}(y) = u_h(1 - k y^2) is even.
//     Composing with the same map u* of g* gives E(h) = w h w^{-1}, w = u*^{-1} u_h: even, analytically conjugate to h,
//     and E(g*) = g*. The even fixed-point theory (Lanford 1982) applies to E(h); h itself is not even, and its affine
//     renormalizations converge to g* only as fast as the coordinate-change eigenvalue -1/alpha allows.
//  5. Which cycle point: the box of R^m contains the critical point of the 1D model. It is the cycle point x_i at which
//     one application of P folds the arc (the projected image of W(x_i) under P is not monotone). The routine finds it
//     from x0's arc and recomputes there when needed.
#include <dynsyslab/core/FeigenbaumFixedPoint.hpp>
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>

#include <cstddef>
#include <vector>

namespace dynsyslab::core {

struct RenormalizationProfileOptions {
    std::size_t seeds{240};        // samples per fundamental domain of W
    double seedOffset{1e-6};       // t0, the first seed's distance from x0 along v_u
    std::size_t maxBands{120};     // iterates of the fundamental domain
    std::size_t gridPoints{201};   // samples of the normalized profiles
    bool locateCriticalBox{true};  // move to the cycle point whose box contains the critical point
};

struct RenormalizationProfile {
    ForcedOrbit orbit;                         // the saddle, points[0] = the cycle point used
    std::size_t cyclePoint{};                  // its index in the orbit first given
    double unstable{}, stable{};               // multipliers of D P^p
    std::vector<double> unstableVector, stableVector, leftUnstable, leftStable;
    std::vector<double> arc, image;            // s on W between the folds (sorted) and the 1D map there
    double criticalPoint{}, criticalValue{}, scale{};   // s_c, f(s_c), A
    double leftEnd{}, rightEnd{};              // ends of the arc in the normalized coordinate (about h(1) and 1)
    double normalizedFixedPoint{};             // x0 in the normalized coordinate
    std::vector<double> x, h;                  // the affinely normalized profile on [leftEnd, rightEnd]
    std::vector<double> y, even;               // the aligned even form E(h) on [0, 1]
    std::vector<double> evenCoefficients;      // its even Chebyshev coefficients, the order of the fixed point given
    double distanceAffine{};                   // max |h - g*| on [max(leftEnd, h(1)), 1]
    double distanceEven{};                     // max |E(h) - g*| on [0, 1]
    double unstableCoordinate{};               // l_delta . (evenCoefficients - a*): first-order coordinate along delta
    double foldGap{};                          // largest stable-coordinate offset of the folded strand from the arc, / |A|
    std::size_t periodsIntegrated{};           // cost: periods of P integrated (bands and orbit)
};

[[nodiscard]] RenormalizationProfile renormalizationProfile(const ODESystem& system, const SinusoidalDriver& driver,
                                                            const StroboscopicSettings& settings, const ForcedOrbit& saddle,
                                                            const FeigenbaumFixedPoint& fixed,
                                                            const RenormalizationProfileOptions& options = {});

}  // namespace dynsyslab::core
