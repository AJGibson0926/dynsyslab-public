#pragma once
// Internal helpers of the criticality ladder (core/criticality/CriticalityLadder.hpp): the setup on a chosen disk, the
// collocation seed of g_z, Taylor coefficients of a ball, the column enclosure of DR in the unit vectors of the weighted l1
// norm (the form read by core/connection/SpectralCount.hpp), and the double-double Chebyshev tools of the float shooting.
#include <dynsyslab/core/criticality/CriticalityLadder.hpp>
#include <dynsyslab/core/connection/SpectralCount.hpp>

#include "../certify/Certificates.hpp"

#include <vector>

namespace dynsyslab::core::criticality::detail {

using certify::DD;

certify::Setup setupOf(int z, const LadderSettings& s);   // power z, disk (c, rho), terms

// Phi(u) = 1 + sum_j d_j u^j with g_z(x) = Phi(x^z), by collocation of Phi(u) = alpha Phi(Phi(u alpha^-z)^z) on [0, 1],
// continued in the degree from Phi = 1 - a u (Feigenbaum 1979, J. Stat. Phys. 21:669; the class phi(|x|^z) for general z in
// Hu & Mao 1982, Phys. Rev. A 25:3259). Returns d_0 = 1, d_1, .., d_degree.
std::vector<double> collocationSeed(int z, int degree);
// phi(w) = (Phi(c + w) - 1) / (c + w) re-expanded about u = c, in double-double, L terms.
std::vector<DD> phiFromPsi(const std::vector<double>& Phi, double c, std::size_t L);

// The m-th Taylor coefficient of phi at the point u0 (|u0 - c| < rho), with the error ball (binomialSup bound).
certify::Interval taylorAt(const certify::Setup& s, const certify::Ball& phi, double u0, int m);

// DR in the unit vectors w^k / rho^k (core/connection/SpectralCount.hpp), from the columns enclosed over a ball.
connection::OperatorEnclosure enclosureOf(const certify::Setup& s, const certify::Operator& B);

// Float eigen-decomposition of a real matrix (row-major rows): eigenvalues by decreasing modulus and the real eigenvectors
// of the real ones.
struct FloatSpectrum {
    std::vector<double> re, im;
    std::vector<std::vector<double>> vectors;   // same order; empty for complex eigenvalues
};
FloatSpectrum floatSpectrum(const std::vector<std::vector<double>>& M);

Enclosure toEnclosure(const certify::Interval& x);
// Least squares min ||A x - b|| (column-pivoted QR; Golub & Van Loan, Matrix Computations, 5.4).
std::vector<double> leastSquares(const std::vector<std::vector<double>>& rows, const std::vector<double>& b);

// ---- Chebyshev tools (LadderChebyshev.cpp): psi(t) = sum_k c_k T_k(2t - 1) on [0, 1], double-double. ----
using Cheb = std::vector<DD>;
DD chebValue(const Cheb& c, DD t);
double chebValue(const Cheb& c, double t);
// psi^(m)(t0) / m! at t0 = 0 or 1 (m <= 3), from T_k^(m)(-1) and T_k^(m)(1).
DD chebTaylor(const Cheb& c, int m, bool atOne);
// The renormalization psi -> psi(psi(s^2 t)^2) / s, s = psi(1), interpolated at the Chebyshev nodes.
Cheb chebRenormalize(const Cheb& c);
// psi(t) = Phi(t^(z/2)) from the collocation seed, then Newton for the fixed point of chebRenormalize.
Cheb chebFixedPoint(int z, int N);
// psi(0) = 1 through c_0 (R preserves this set), and the lift of a tangent vector (c_1 .. c_(N-1)) to all coefficients.
void chebNormalize(Cheb& c);
std::vector<double> chebLift(const std::vector<double>& v);
// DR on the tangent space of {psi(0) = 1}, by forward differences, as a row-major double matrix on c_1 .. c_(N-1).
std::vector<std::vector<double>> chebJacobian(const Cheb& c);
// Project onto Sigma_4 (psi'(0) = 0) or Sigma_6 (also psi''(0) = 0): subtract multiples of t - t^2 and t^2 - t^3.
void chebProject(Cheb& c, int order);
// +1 / -1 / 0: the kneading sequence of x -> psi(x^2) above, below or equal to Feigenbaum's on `length` symbols
// (twisted lexicographic order; Milnor & Thurston 1988, LNM 1342:465).
int kneadingSide(const Cheb& c, std::size_t length);
double chebDistance(const Cheb& a, const Cheb& b);   // sum |a_k - b_k|, a bound of the sup distance on [0, 1]

// The certified kneading side of every map Phi(x^z) - t x^2, Phi = 1 + u (phi + a eta)(u - c), t in [0, t1]
// (KneadingCertificate.cpp).
SideCertificate certifySide(const certify::Setup& s, int z, const certify::Ball& phi, const certify::Ball& eta, double a, double t1,
                            std::size_t maxSymbols);

}  // namespace dynsyslab::core::criticality::detail
