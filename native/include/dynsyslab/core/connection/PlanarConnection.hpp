#pragma once
// The connection Gamma between F_c and F* in float arithmetic (conjecture C1; docs/architecture/GLOBAL_CONNECTION.md):
// the orbit G_k = R^k(G_0) of a start G_0 = F_c + eps v_2 + a v_delta on the unstable manifold of F_c, with a chosen by
// bisection so that the orbit converges to F* (the component along the left eigenvector of delta_F at F* changes sign).
// This is the shooting form of the boundary-value problem R(G_k) = G_{k+1}; it supplies the approximate orbit that a
// Newton-Kantorovich certificate of the whole sequence (van den Berg & Lessard 2015, Notices AMS 62:1057) starts from.
// The degenerate fixed point is Feigenbaum's g (Lanford 1982, Bull. AMS 6:427); the start of Newton's method for it
// uses Lanford's coefficients.
#include <dynsyslab/core/connection/PlanarRenormalization.hpp>

#include <vector>

namespace dynsyslab::core::connection {

struct ConnectionSettings {
    PlanarSettings planar{{0.4, 0.4, 1.55, 1.55}, 30, 0.49, 0.08, 18};   // one bidisc holds F_c and F*
    double eps{0.01};       // the start along the eigenvector of 2 (normalized so that phi_y changes by -eps at the centre)
    int levels{14};
    double bracket{1e-3};   // the initial bisection bracket for a
    int bisections{40};
    double aStart{0};       // nonzero: take this a and skip the bisections (a start for multiple shooting)
};

struct ConnectionLevel {
    double t{0}, sigma{0}, xiCentre{0};
    double p{0};             // the fixed point (p, p) of F = (phi(x, y), x)
    double sFix{0};          // -log det DF at the fixed point
    double jacobianMax{0};   // max |phi_y| over the real square of the bidisc (Chapter Q's b)
    double flip{0};          // 1 + phi_x - phi_y at the fixed point: zero when DF has the eigenvalue -1
    double distanceFstar{0}, distanceFc{0};   // weighted l1 distances
    double ratioMax{0};      // the largest inner-map ratio of R at this map
};

struct ConnectionOrbit {
    double a{0};
    std::vector<double> stageA;   // a after the first shooting stage (delta_c component after 4 levels)
    int survival{0};              // levels the final orbit stays near F_c or F*
    double deltaC{0}, deltaF{0};
    BiBall fc, fstar;
    BiBall vDelta, v2;            // the start directions: G_0 = F_c + eps v_2 + a v_delta
    std::vector<double> ellF;     // left eigenvector of delta_F at F* (scaled coordinates)
    std::vector<BiBall> maps;
    std::vector<ConnectionLevel> levels;
    int reached{0};          // levels computed before the normalization failed (== settings.levels when none failed)
};

ConnectionLevel describeLevel(const BiBall& phi, const PlanarSettings& s, const BiBall& fc, const BiBall& fstar, double tGuess);
ConnectionOrbit floatConnection(const ConnectionSettings& settings);

}  // namespace dynsyslab::core::connection
