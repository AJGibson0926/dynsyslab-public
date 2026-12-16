#pragma once
// The unstable manifold W^u of renormalization for other universality classes (period n-tupling at a critical point of degree
// z), and the events met along it: where each event surface Sigma_E crosses W^u. Their positions u_E / u_ref are universal
// constants of the class, the analogues of section 2 of KOOPMAN_UNIVERSALITY.md (positions of superstable orbits, merges and
// full chaos relative to the flip). W^u is computed by the parametrization method (Cabre, Fontich & de la Llave 2003) as a
// series K(u) = sum_p K_p u^p with DR(g) K_p - delta^p K_p = -[R(K_<p)]_p, then pulled back, K(u) = R^k K(u / delta^k).
// Double-double; numerical, not a certificate (the certificate for z = 2, n = 2 is CertifiedJets.hpp).
#include <cstddef>
#include <string>
#include <vector>

namespace dynsyslab::core {

struct ClassEvent {
    std::string name;   // flip, superstable_k (f^k(0) = 0), landing_k (f^(k+1)(0) = f^k(0)), merge (f^3(0) = fixed point)
    double position{};  // u on W^u, u normalized so that the unstable eigenvector has coefficient 1 at |x|^z
    double ratio{};     // position / position of the reference event: for doubling the flip, for tupling the superstable orbit
                        // of period n, nearest u = 0 on the side u > 0
                        // (also for doubling when no flip lies in the range scanned)
    double slope{};     // d(event function)/du: transversality when not 0
    std::vector<double> map;   // the map at the event, in the basis of ClassManifold::basis
};

struct ClassManifold {
    int degree{}, tupling{};
    double alpha{}, delta{};
    std::vector<double> seriesNorms;   // sum_i |K_p,i| for p = 0..P: the decay of the u-series
    std::vector<ClassEvent> events;    // sorted by position
    std::vector<std::vector<double>> samples;   // the map at each requested u (argument at), in the basis below
    // "power": f(x) = sum_i c_i |x|^(z i). "chebyshev_y": f(x) = F(|x|^z), F(y) = sum_k c_k T_k(2y - 1) (degree 6 and above).
    std::string basis{"power"};
};

// degree 2 or 4, tupling 2 or 3; terms: map coefficients (20..48); order: P of the local u-series (6..16); range: |u| scanned.
// at: points u where the map itself is returned (for plots of observables along W^u).
// Even degree 6..16, and quartic tripling, go to classManifoldCollocation, with terms as the number of nodes and order unused.
[[nodiscard]] ClassManifold classManifold(int degree, int tupling, std::size_t terms = 30, int order = 12, double range = 1.2,
                                         const std::vector<double>& at = {});

// Doubling or tripling at an even critical degree (2..16) by Chebyshev collocation in y = |x|^z, nodes 20..80; W^u to second
// order, pulled back. Double precision (RenormalizationCollocation.cpp).
[[nodiscard]] ClassManifold classManifoldCollocation(int degree, int tupling = 2, int nodes = 40, double range = 1.2,
                                                     const std::vector<double>& at = {});

}  // namespace dynsyslab::core
