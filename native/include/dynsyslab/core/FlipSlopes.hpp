#pragma once
// Two inner measurements on the cycles of a flip cascade (core/ForcedPeriodicOrbits.hpp):
//
//  - the slope d m / d mu of the multiplier through -1 at a flip. The multipliers of a cycle are the eigenvalues of the
//    linearized Koopman operator of the period map at the cycle (Mezic 2005, Annu. Rev. Fluid Mech. 45:357; the principal
//    eigenfunction at a cycle, Kvalheim & Revzen 2021, Physica D 425:132959); the slope is the transversality of the
//    crossing of -1. It is the central difference over the parameter step h and h/2 (Richardson), each cycle re-solved by
//    multiple shooting; the tolerance returned is the difference of the two.
//  - the regularity of the returns of a planar cycle in the sense of Yang, "On regular Henon-like renormalization", arXiv
//    2411.08317, section 2.5: along the strongly contracting direction E of a cycle point p (the vertical of a Henon-like
//    return), L^{-1} lam^{(1+e)m} <= |DF^m|E|^{s+1} / Jac^{s m} <= L lam^{(1-e)m} for s = 0, 1 and 1 <= m <= R. Only the
//    forward condition at the cycle points is computable from the cycle; the backward condition at the critical value and
//    the constants of Yang's Theorem B are not (his Remark 3.1: the constants are not explicit).
// Numerical evidence, not a certificate.
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>

#include <cstddef>
#include <string>

namespace dynsyslab::core {

struct MultiplierSlope {
    double slope{};      // d m / d mu at mu_k (the multiplier nearest -1)
    double tolerance{};  // |slope(h) - slope(h/2)|
    bool ok{};
    std::string note;
};

// The cycle of `flip` followed to mu_k +- h and mu_k +- h/2 by multiple shooting.
[[nodiscard]] MultiplierSlope flipMultiplierSlope(const DrivenFamily& family, const StroboscopicSettings& settings,
                                                  const FlipBifurcation& flip, double step, double tolerance = 1e-11);

struct RegularityOptions {
    double lambda{0};      // lam in (0,1); 0 selects the cycle's own Jacobian per map exp(logDet / p)
    double epsilon{0.1};   // e
    double maxL{10};       // the admissible L
};

struct RegularityReport {
    std::size_t period{};
    double lambda{};
    double minL0{}, minL1{};     // smallest L for s = 0 (contraction) and s = 1 (domination), over cycle points and m <= period
    double contractionRate{};    // ln |DF^p|E| / p at the worst point: the effective ln lam of the contraction
    double dominationRate{};     // ln(|DF^p|E|^2 / Jac^p) / p
    double angle{};              // the smallest angle (radians) between E and the neutral eigendirection of DP^p
    bool regular{};              // max(minL0, minL1) <= maxL and the angle exceeds 1 / maxL
};

// Planar systems only (the state dimension is 2). `flipVector` is the eigenvector of the -1 multiplier at points[0].
[[nodiscard]] RegularityReport regularityOfReturns(const ODESystem& system, const SinusoidalDriver& driver,
                                                   const StroboscopicSettings& settings, const FlipBifurcation& flip,
                                                   const RegularityOptions& options);

}  // namespace dynsyslab::core
