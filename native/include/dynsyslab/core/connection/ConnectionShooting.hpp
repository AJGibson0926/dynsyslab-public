#pragma once
// Multiple shooting for the connection Gamma from F_c to F* (conjecture C1; docs/architecture/GLOBAL_CONNECTION.md).
//
// Single shooting (PlanarConnection.hpp) iterates G_{k+1} = R(G_k) from G_0(a) = F_c + eps v_2 + a v_delta. Rounding in R
// is amplified along the unstable directions (delta_c = 8.72 near F_c, delta_F = 4.67 near F*), which ends that orbit
// after about 12 levels. Here the orbit is split into segments of m levels with the maps H_j at levels j m as unknowns,
//
//     R^m(G_0(a)) - H_1 = 0,   R^m(H_{j-1}) - H_j = 0 (j = 2..J),   l_F (H_J - F*) = 0,
//
// with l_F the left eigenvector of delta_F at F* (the last condition puts H_J on the tangent of the stable manifold of F*).
// The system is square (1 + J n unknowns and equations) and is solved by Newton's method with the Jacobian built from the
// float derivative matrices of R. Rounding is then amplified only within a segment. This is the multiple shooting method
// for boundary-value problems (Stoer & Bulirsch, Introduction to Numerical Analysis, 3rd ed., Springer 2002, sec. 7.3.5),
// used for connecting orbits as in Beyn (1990, IMA J. Numer. Anal. 10:379); computer-assisted proofs of connecting
// orbits validate such a chain of segments, e.g. by covering relations (Wilczak & Zgliczynski 2003, Commun. Math. Phys.
// 234:37).
//
// The outer diagnostics put the 1-D part of each late level on a bidisc |x|, |y| <= r_out centred at 0 that contains the
// domain D x D of Chapter Q (PLANAR_QUANTITATIVE.md, Q.1), by one more step of R with that output domain, and report
// the norm of f - g there (f = phi(., 0), g the 1-D part of F*), the bound N(f - g) <= c_M c_2^0 sup |f - g| on D_out
// (Q.7) and the l1 norm of phi_y (Chapter Q's e(F) = sup |det DF| on D x D). Float data: the comparison with the box of
// Theorem Q4' (PLANAR_BOX.md) that these numbers feed is not yet a certificate.
#include <dynsyslab/core/connection/PlanarConnection.hpp>

#include <functional>
#include <string>
#include <vector>

namespace dynsyslab::core::connection {

struct ShootingSettings {
    int levels{20};          // N = J m
    int segment{5};          // m
    int iterations{8};
    double tolerance{1e-11};   // on the l1 norm of the residual (scaled coordinates)
    double outerRadius{1.52};  // r_out: D_out = {x : x^2 in D(0.7, r_out^2 - 0.7)} lies in |x| <= r_out
    int outerDegree{40};
    int outerLevels{8};        // outer diagnostics for the last levels
    std::function<void(const std::string&)> log;   // progress lines (optional)
    // Per-level bidiscs: the map of level k lives on domains[k] (k = 0..N), and R takes it to domains[k + 1]. Empty: every
    // level on the connection's common bidisc. Near F* the factor 1 / phi_x(xi, y) of DR stops being invertible on the
    // common bidisc (levels 8 to 10 on (0.4, 0.4; 1.55)), so the late levels use smaller bidiscs. The nodes and the end
    // condition then live on the bidiscs of their levels (F* and l_F recomputed on domains[N]).
    std::vector<Bidisc> domains;
};

struct OuterDiagnostic {
    int level{0};                 // the level of R(G_{level - 1}) on the outer bidisc
    double ratioMax{NAN};         // inner-map ratio of that step (>= 1: not defined there)
    double supDistance{NAN};      // sum_i |f_i - g_i| r_out^i, a bound for sup |f - g| on |x| <= r_out
    double normNBound{NAN};       // c_M c_2^0 supDistance, a bound for N(f - g) (Chapter Q)
    double jacobian{NAN};         // l1 norm of phi_y on the outer bidisc
};

struct ShootingResult {
    double a{0};
    std::vector<BiBall> maps;               // levels 0..N
    std::vector<ConnectionLevel> levels;
    std::vector<double> residuals;          // per Newton iteration
    double endCondition{0};                 // l_F (G_N - F*)
    std::vector<double> segmentDefect;      // ||R^m(H_{j-1}) - H_j|| at the solution
    std::vector<OuterDiagnostic> outer;
    double c20{0}, cM{9.564};
    double seconds{0};
};

ShootingResult shootConnection(const ConnectionOrbit& guess, const ConnectionSettings& cs, const ShootingSettings& ss);

}  // namespace dynsyslab::core::connection
