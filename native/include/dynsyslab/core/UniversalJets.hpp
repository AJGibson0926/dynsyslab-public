#pragma once
// Jets of the event surfaces of the period-doubling cascade in Koopman coordinates of renormalization, and the complete set of
// universal constants they determine.
//
// Near the Feigenbaum fixed point g, the parametrization method (Cabre, Fontich & de la Llave 2003, Indiana Univ. Math. J.
// 52:283; 2005, J. Differential Equations 218:444) gives an invariant manifold K(u, v) with R K(u, v) = K(delta u, lambda v):
// u is the unstable Koopman coordinate (eigenvalue delta), v_j the coordinates of the scaling fields lambda_j. Its coefficient
// u^p v^n solves (DR(g) - delta^p lambda^n) K_pn = (terms of lower order), so it exists when no delta^p lambda^n with
// p + |n| >= 2 is an eigenvalue of DR(g) (nonresonance; the margin is reported). An event (a flip, a superstable orbit, a band
// merge, the period-3 window, full chaos) is a surface Phi = 0; in these coordinates it is the graph u = H_E(v), and a map has
// the event at level k when delta^k u = H_E(lambda^k v). The Taylor coefficients H_E,n are computed here.
//
// Rescaling the eigenfunctions (u -> s_0 u, v_j -> s_j v_j) multiplies H_E,n by s_0 s^-n, and a family enters every event
// expansion the same way; the universal constants are exactly the combinations of the H_E,n that this leaves unchanged
// (docs/reports/koopman-renormalization-2026-12/KOOPMAN_UNIVERSALITY.md, the classification theorem). Fixing the gauge on the
// flips gives a complete set:  I_E,n = (H_E,n / H_E,0) / prod_j (H_flip,e_j / H_flip,0)^n_j  and the positions H_E,0 / H_flip,0.
#include <string>
#include <vector>

namespace dynsyslab::core {

struct EventJet {
    std::string name;                 // "flip", "superstable", "merge", "window_3", "full_chaos"
    double position{};                // H_E,0: u where the event surface meets W^u
    std::vector<double> coefficient;  // H_E,n for UniversalJets::indices, in the computed normalization of u and v
    std::vector<double> invariant;    // I_E,n, gauge fixed on the flips; universal
    std::vector<double> selfSecond;   // per mode j: H_E,2e_j H_E,0 / H_E,e_j^2 (the second-order constant E/B^2), when order >= 2
};

struct UniversalJets {
    double alpha{}, delta{};
    std::vector<double> eigenvalues;              // the scaling fields used as v (coordinate changes are left out: they never enter)
    std::vector<std::vector<int>> indices;        // multi-indices n, |n| <= order, in increasing total degree
    std::vector<EventJet> events;
    double resonanceMargin{};   // smallest |delta^p lambda^n - mu| over the solved monomials and the computed eigenvalues mu
};

// terms: Taylor terms in x^2 (16..36); modes: scaling fields (1..3); order: largest |n| (1..3). Double-double arithmetic;
// numerical, not a certificate.
[[nodiscard]] UniversalJets universalJets(std::size_t terms = 24, std::size_t modes = 2, int order = 2);

}  // namespace dynsyslab::core
