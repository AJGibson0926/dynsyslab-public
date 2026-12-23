#pragma once
// The landing constant a_1 and the bound-period constants c_1, B of an even unimodal map f whose critical orbit lands on a repelling
// fixed point after k0 steps (a Misiurewicz map), and the inequality (S) of HR-O2-O3-2026-12-21.md section 3.3:
//
//     a_1 c_1  >=  e^(lambda_* B) delta_1^(1 - 4 lambda_*)                                                       (S)
//
// from which Lemma U (every landing orbit at every scale delta_0 <= delta_1 expands at least like a_1 e^(lambda_* n)) and hence
// "f is in Wang & Young's class M" (Ann. of Math. 167 (2008) 349, Definition 1.1 (b), (c)) follow. Definitions, with C = (-delta_1, delta_1):
//  * a_1 = min(1, inf |(f^n)'(x)| e^(-lambda_* n)) over n >= 1 and x, ..., f^(n-1)(x) not in C, f^n(x) in C, x in I = [-d, d].
//    Lower bound by a Lyapunov weight W on a partition of [0, d] (f is even), W = 1 on C, W(Q) <= e^(-lambda_*) inf_Q |f'| min W(f(Q)):
//    then |(f^n)'(x)| e^(-lambda_* n) >= W(x) / W(f^n(x)) (the telescoping product), so a_1 >= min(1, min W). No iterate count m is needed.
//  * c_1, B: for 0 < r = |x| <= delta_1, T(x) = the first time >= k0 with |f^T(x) - p| >= r_*, p = f^k0(0), satisfy
//    |(f^T)'(x)| >= c_1 / r and T <= (2 / ln mu_a) ln(1/r) + B, mu_a = inf |f'| over |y - p| <= r_deep. The distortion of the bound period is
//    bounded by sum |log f'(p + y_k) - log rho(y_k)| <= K sum |y_k| with K = sup |f''| / inf |f'| (mean value theorem).
// Everything is computed in outward-rounded interval arithmetic; the weights and sums use downward and upward rounding.
#include <string>
#include <vector>

namespace dynsyslab::core {

struct ClassMOptions {
    bool enabled{false};
    std::string event{"merge"};     // the Misiurewicz event of the certified jets (stage 3): "merge" (k0 = 3) or "full_chaos"
    double delta1{1e-3};            // radius of C
    double lambdaStar{0.02};        // lambda_* <= 1/4
    std::vector<double> delta1List, lambdaList;   // when non-empty, the product of the two lists replaces delta1 and lambdaStar (one manifold solve)
    double domain{1.1};             // I = [-domain, domain]; f(I) in I is checked on the partition
    int landingSteps{3};            // k0, f^k0(0) = p (the merge: 0 -> 1 -> -p -> p)
    double rStar{0.05};             // exit scale r_* of the bound period
    double rDeep{1e-3};             // scale below which the exact multiplier rate is used
    double ratio{1.02};             // geometric ratio of the cells near 0 and near the critical orbit
    double minScale{2e-9};          // the nearest cell edge to a critical-orbit point (the jets box is of this width)
    double gridStep{2e-3};          // base grid
    std::size_t maxSweeps{200000};  // Gauss-Seidel sweeps for the weights
    bool assumeInvariant{false};    // the caller proves f(I) in I; image enclosures are then clamped to I (unit tests only)
};

struct ClassMResult {
    bool computed{false}, budgetExhausted{false};
    std::string event;
    double delta1{}, lambdaStar{}, domain{};
    // Landing constant
    bool weightsConverged{false}, imageInDomain{false};
    double a1{};                    // lower bound of a_1 (0 when the weights collapse)
    double a1At{};                  // the cell where W is smallest (|x|)
    double sampledLanding{};        // DIAGNOSTIC, not a bound: min of |(f^n)'| e^(-lambda_* n) over 2000 sampled landing orbits in double precision
    std::size_t cells{}, sweeps{};
    // Bound period (Lemma 3)
    bool boundPeriodHolds{false};
    std::string boundPeriodNote;    // the first failing condition
    double aLow{}, aHigh{};         // y_0 = f^k0(x) - p, |y_0| in [aLow, aHigh] r^2
    double hLow{};                  // |(f^k0)'(x)| >= hLow r
    double muDeep{}, muStar{}, kappaProduct{}, K{};
    double c1{}, B{}, exponent{};   // exponent = 2 / ln mu_deep
    // (S)
    bool sHolds{false}, sSharpHolds{false};
    double sMarginLog{};            // ln(a1 c1) - lambda_* B - (1 - 4 lambda_*) ln delta1; > 0 holds
    double sSharpMarginLog{};       // the same with exponent in place of 4
    double sRatio{};                // a1 c1 / (e^(lambda_* B) delta1^(1 - 4 lambda_*))
    // Optional fields named by HR-O2-O3 section 1.4
    std::string fAt11;              // enclosure of f(1.1) over the merge box
    double fAt11Lo{}, fAt11Hi{};
    bool trappingInterval11{false}; // f(1.1) > -1.1
    double psiPrimeLo{}, psiPrimeHi{};   // psi' over z in [0, 1]
    std::vector<std::string> log;
};

}  // namespace dynsyslab::core
