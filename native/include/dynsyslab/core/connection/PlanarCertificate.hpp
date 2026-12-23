#pragma once
// Computer-assisted proof of a fixed point of planar renormalization (core/connection/PlanarRenormalization.hpp) by the
// Newton-Kantorovich theorem in radii-polynomial form (van den Berg & Lessard 2015, Notices Amer. Math. Soc. 62:1057;
// Lanford 1982, Bull. Amer. Math. Soc. 6:427; Koch, Schenkel & Wittwer 1996, SIAM Rev. 38:565).
//
// Space: the weighted l1 space A(D) of the bidisc D (core/connection/BiBall.hpp). Newton map T(phi) = phi - A (R(phi) - phi)
// with A = (M - I)^(-1) on polynomials of total degree <= N (M the float matrix of DR(phi0) in the scaled basis) and
// A = -I on the higher terms. With
//   Y = ||A (R(phi0) - phi0)||,   Z = sup over phi in B(phi0, r) of ||I - A (DR(phi) - I)||,
// Y + Z r < r and Z < 1 imply that R has exactly one fixed point in B(phi0, r). Z is the largest column norm: for each
// monomial e_k of degree <= N the column e_k - A (DR(B) e_k - e_k), evaluated in ball arithmetic over the whole ball B, and
// for the monomials of degree > N the bound -A DR(B) h of RenormalizationDerivative::applyTail.
#include <dynsyslab/core/connection/PlanarRenormalization.hpp>

#include <string>
#include <vector>

namespace dynsyslab::core::connection {

struct FixedPointCertificate {
    bool proved{false};
    double Y{0}, Z{0}, r{0};
    double ZFinite{0}, ZTail{0}, normA{0}, theta{0};
    Interval t{0}, sigma{0};   // the normalization of R over the ball
    double seconds{0};
    std::string note;
};

// phi0: an approximate fixed point (polynomial of the settings' degree on the settings' bidisc).
FixedPointCertificate certifyPlanarFixedPoint(const BiBall& phi0, const PlanarSettings& s, double radius);

// The Newton operator data used above, reusable for other zero-finding problems near phi0: A_fin (row-major), its l1 norm.
struct ApproximateInverse {
    int size{0};
    std::vector<double> a;
    double norm{0};   // max(||A_fin||_1, 1), rounded up
};
ApproximateInverse newtonInverse(const BiBall& phi0, const PlanarSettings& s, double tGuess = 0);
// ||A x|| for a ball x of degree <= N (scaled midpoints through A_fin, float rounding bounded, the ball through ||A||).
double appliedNorm(const ApproximateInverse& A, const BiBall& x);

}  // namespace dynsyslab::core::connection
