#pragma once
// Eigenvalues of the linearized renormalization operator for other cascades than the quadratic period doubling.
//
// R f(x) = f^n(s x) / s with s = f^n(0), on maps f(x) = sum_i c_i |x|^(z i), f(0) = 1: period n-tupling at a critical point
// of degree z. n = 2, z = 2 is Feigenbaum's operator. Its fixed point g is found by renormalizing the member of 1 - a |x|^z at
// the accumulation of the superstable parameters and then by Newton's method; the matrix of DR(g) in the coefficients gives
// the eigenvalues. Truncation of the series adds false eigenvalues, so an eigenvalue is reported only when the matrices of two
// truncations agree on it.
//
// References: Feigenbaum 1978, J. Stat. Phys. 19:25; Collet, Eckmann & Lanford 1980, Commun. Math. Phys. 76:211 (other
// degrees); Derrida, Gervois & Pomeau 1979, J. Phys. A 12:269 (n-tupling); Christiansen, Cvitanovic & Rugh 1990, J. Phys. A
// 23:L713 and Varin 2011, arXiv:1202.4672 (the spectrum at n = 2, z = 2).
#include <cstddef>
#include <vector>

namespace dynsyslab::core {

struct RenormalizationEigenvalue {
    double value{};
    int coordinateOrder{};   // k when the value is alpha^-k for a change of coordinates x + e x^(k+1); 0 otherwise
};

struct RenormalizationSpectrum {
    double alpha{}, delta{};
    std::vector<double> fixedPoint;                  // coefficients of g in |x|^z
    std::vector<RenormalizationEigenvalue> values;   // real ones, largest modulus first; values[0] is delta
};

// degree: 2, 4 (even; larger degrees need more terms than double-double arithmetic supports). tupling: 2 or 3.
// terms: 20..60. Double-double arithmetic; not a certificate.
[[nodiscard]] RenormalizationSpectrum renormalizationSpectrum(int degree, int tupling, std::size_t terms = 36);

}  // namespace dynsyslab::core
