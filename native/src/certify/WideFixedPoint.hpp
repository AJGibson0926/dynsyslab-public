#pragma once
// The certified Feigenbaum fixed point on 256-bit midpoints: the same Newton-Kantorovich certificate as
// certify::certifyFixedPoint (FixedPointCertificate.hpp, Lanford 1982, Bull. Amer. Math. Soc. 6:427; Yamamoto 1998, SIAM J.
// Numer. Anal. 35:2004) with interval arithmetic of Rump's midpoint-radius type (Rump 1999, BIT 39:534) over WideMid. The
// double-double certificate stops near 2e-27 (its radius is set by rounding along Phi(Phi(s^2 u)^2), not by truncation);
// here the radius is the truncation floor of the chosen number of terms.
#include "WideMid.hpp"

#include <iosfwd>
#include <vector>

namespace dynsyslab::core::certify {

struct WideFixedPoint {
    std::vector<WideMid> phi;   // coefficients of phi in w = z - c, z = x^2, g(x) = 1 + z phi(z)
    double c{0.7};              // the centre of the expansion
    double rho{1.5};            // |w| <= rho is the disc of the norm
    double radius{};            // the fixed point lies within `radius` of phi in sum |D_k| rho^k (so |D| <= radius on |w| <= rho)
    double Y{}, Z{};            // the radii polynomial of the check
    std::size_t terms{};
};
// The certified fixed point with `terms` coefficients of phi. The double-double start and its derivative come from
// certifyFixedPoint(defaultSetup(terms)); the result is refined in 256 bits and certified there.
WideFixedPoint certifyFixedPointWide(std::size_t terms);

// Text format of cert/fixed_point.txt extended to wide coefficients: a header "terms T c C rho R radius E Y Y Z Z", then one
// line per coefficient "k decimal" with 80 significant digits. readWideFixedPoint reads it back (the radius is trusted as
// written: the file is a cache of this certificate, not a certificate).
void writeWideFixedPoint(std::ostream& out, const WideFixedPoint& g);
WideFixedPoint readWideFixedPoint(std::istream& in);

}  // namespace dynsyslab::core::certify
