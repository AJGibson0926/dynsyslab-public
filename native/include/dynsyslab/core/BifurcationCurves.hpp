#pragma once
// Two-parameter continuation of local bifurcation curves of periodic orbits of a map family F(x; p0, p1): the fold or
// pitchfork set (a multiplier +1, det(DF^k - I) = 0) and the flip set (a multiplier -1, det(DF^k + I) = 0) of a cycle of
// period k, followed in the plane of (p0, p1) by pseudo-arclength continuation (Keller 1977, "Numerical solution of
// bifurcation and nonlinear eigenvalue problems", in Applications of Bifurcation Theory, Academic Press; Kuznetsov 2004,
// Elements of Applied Bifurcation Theory, 3rd ed., sections 10.2 and 10.3, the minimally augmented "standard defining
// system" with the test function det(A -+ I) of a planar map; Govaerts 2000, Numerical Methods for Bifurcations of Dynamical
// Equilibria, SIAM, chapter 4).
//
// Unknowns z = (x, p0, p1) in R^{n+2}; equations F_k(x; p) - x - 2 pi w e_angle = 0 (n of them) and g = det(DF_k -+ I) = 0, with
// k applications of the base map. The tangent spans the kernel of the n+1 x n+2 Jacobian (state columns exact from the
// monodromy, the derivatives of g and the parameter columns by central differences). Each corrector is Newton's method on the
// square system closed by t . (z - z_pred) = 0. Points where dp0/ds changes sign are the curve's tips (extrema of p0: the
// bubble tips of the pendulum atlas, research/pendulum-atlas/ATLAS-PROOFS.md section 5); they are located by bisection on the
// arclength. Extrema of p1 are reported too.
//
// Numerical evidence, not a certificate: certified flip curves are core/CertifiedFlipCurves.hpp.
//
// The pitchfork of a symmetric cycle of a system with the half-period symmetry (HalfPeriodMap.hpp) is a flip of the half-period
// map G (G^2 = P, so a multiplier -1 of DG^m is a multiplier +1 of DP^m), and a fold of a symmetric cycle is a +1 of G: give
// the half-period map as the base map with the "flip" or "fold" test.
#include <dynsyslab/core/System.hpp>
#include <dynsyslab/core/TaylorPeriodMap.hpp>

#include <cstddef>
#include <functional>
#include <string>
#include <vector>

namespace dynsyslab::core {

// y = F_k(x; p0, p1), lifted (angles not wrapped), with the row-major Jacobian D_x F_k when jacobian is not null.
using ParametrizedMap = std::function<std::vector<double>(const std::vector<double>& x, double p0, double p1,
                                                          std::vector<double>* jacobian)>;

struct CurveSettings {
    std::string test{"flip"};               // "flip" (multiplier -1) or "fold" (multiplier +1)
    std::vector<std::size_t> angles;        // components that are angles (period anglePeriod)
    double anglePeriod{6.283185307179586};
    double initialStep{1e-3}, minStep{1e-7}, maxStep{2e-2};   // arclength in (x, p0, p1)
    std::size_t maxPoints{2000};
    std::vector<double> p0Range{-1e300, 1e300}, p1Range{-1e300, 1e300};   // stop on leaving this box
    double tolerance{1e-10};                // max |residual| of a corrected point
    std::size_t maxNewton{8};
    double differenceStep{1e-6};            // central differences of g and of the parameter columns (relative, floor 1e-6)
    bool bothDirections{true};
    ParametrizedMap halfMap;                // optional: F_{k/2}; the branch stops when the cycle collapses to half its period
    double collapseDistance{1e-5};          // |F_{k/2}(x) - x| (angles modulo the period) below this is a collapse
};

struct CurvePoint {
    std::vector<double> x;                  // cycle point
    double p0{}, p1{};
    std::vector<double> tangent;            // unit tangent (x, p0, p1)
    double arclength{};
    double trace{}, determinant{};          // of DF_k (planar maps); for n != 2 only the determinant
    double residual{};
};

struct CurveExtremum {
    std::string kind;                       // "p0_max", "p0_min", "p1_max", "p1_min"
    CurvePoint point;
    std::size_t branch{}, index{};          // between points index and index + 1 of that branch
};

struct CurveBranch {
    std::vector<CurvePoint> points;         // from the start outward
    std::string stop;                       // why it ended
};

struct BifurcationCurveResult {
    CurvePoint start;
    std::vector<CurveBranch> branches;      // one or two (both directions)
    std::vector<CurveExtremum> extrema;
    bool closed{};                          // the curve returned to its start
    std::size_t evaluations{};              // applications of F_k (with Jacobian)
};

// Newton at fixed p0 for (x, p1) from a guess on or near the curve: the start point.
[[nodiscard]] CurvePoint bifurcationStart(const ParametrizedMap& map, const CurveSettings& s, std::vector<double> x, double p0,
                                          double p1, std::size_t* evaluations = nullptr);

// Scan p1 from p1From to p1To in `steps` steps at fixed p0, following the cycle from x by Newton (with `settle` applications of
// F_k first when settle > 0); at the first sign change of g, refine to a start point. Throws when no sign change is found.
[[nodiscard]] CurvePoint bracketBifurcation(const ParametrizedMap& map, const CurveSettings& s, std::vector<double> x, double p0,
                                            double p1From, double p1To, std::size_t steps, std::size_t settle,
                                            std::size_t* evaluations = nullptr);

// Continue from a start point.
[[nodiscard]] BifurcationCurveResult continueBifurcationCurve(const ParametrizedMap& map, const CurveSettings& s,
                                                              const CurvePoint& start);

// The family of a sinusoidally driven catalogue system on its Taylor period map (TaylorPeriodMap.hpp): p0 and p1 are a system
// parameter or the driver amplitude ("amplitude"), each multiplied by its scale (the pendulum's forcing gamma is the amplitude
// over a, scale a). `halfPeriods` > 0 gives G^halfPeriods = S^halfPeriods phi_{0 -> halfPeriods T / 2} with the reflection S
// (diagonal signs, empty = -I) instead of P^periods. Maps for each damping value are built on demand and cached per call.
struct TaylorFamily {
    SystemConfiguration configuration;
    SinusoidalDriver driver;
    TaylorSettings settings;
    std::string p0Name{"damping_n_m_s"}, p1Name{"amplitude"};
    double p0Scale{1}, p1Scale{1};
    std::size_t periods{1}, halfPeriods{0};
    std::vector<double> reflection;
};
[[nodiscard]] ParametrizedMap taylorFamilyMap(const TaylorFamily& family);

}  // namespace dynsyslab::core
