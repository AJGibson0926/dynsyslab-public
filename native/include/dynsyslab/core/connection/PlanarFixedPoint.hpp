#pragma once
// Fixed points of planar renormalization (core/connection/PlanarRenormalization.hpp) by Newton's method, and the spectrum
// of DR at a map, in the scaled monomial basis e_ij = (x - cx)^i (y - cy)^j / (rx^i ry^j) (unit vectors of the weighted l1
// norm, so the l1 operator norm of a matrix in this basis is the norm of the operator on the polynomial part).
// The area-preserving fixed point is that of Eckmann, Koch & Wittwer (1984, Mem. Amer. Math. Soc. 47 no. 289); its
// spectrum is enclosed by Gaidashev & Johnson (2015, arXiv:1412.5900). The degenerate fixed point is (g(x), x) with g
// Feigenbaum's function (Collet, Eckmann & Koch 1981, Physica D 3:457; Lanford 1982).
#include <dynsyslab/core/connection/PlanarRenormalization.hpp>

#include <complex>
#include <vector>

namespace dynsyslab::core::connection {

std::vector<double> scaledCoefficients(const BiBall& f);   // c_ij rx^i ry^j in the BiBall index order
BiBall fromScaled(const std::vector<double>& v, int degree, Bidisc domain);

// Columns DR(phi) e_ij in scaled coordinates (row-major, size n x n with n the number of monomials of the settings'
// degree). Float data from a float renormalization of phi (no rigour).
struct DerivativeMatrix {
    int size{0};
    std::vector<double> m;   // m[row * size + column]
    Normalization n;
};
DerivativeMatrix derivativeMatrix(const BiBall& phi, const PlanarSettings& s, double tGuess = 0);

struct PlanarFixedPoint {
    BiBall phi;
    Normalization n;
    double residual{0};   // ||R(phi) - phi|| (float)
    int iterations{0};
};
// Newton for R(phi) = phi from phi0 (the update solves (DR - I) d = -(R(phi) - phi) in scaled coordinates).
PlanarFixedPoint planarFixedPoint(const BiBall& phi0, const PlanarSettings& s, int maxIterations = 20, double tolerance = 1e-13);

struct PlanarEigen {
    std::complex<double> value;
    BiBall vector;   // real part, normalized to norm 1
};
// The `count` eigenvalues of largest modulus of the float matrix DR(phi).
std::vector<PlanarEigen> planarSpectrum(const BiBall& phi, const PlanarSettings& s, int count, double tGuess = 0);

}  // namespace dynsyslab::core::connection
