#pragma once
// Certified hyperbolicity of a fixed point of planar renormalization: the number of eigenvalues of DR outside a disc, with
// enclosures of them, for every map in a ball (in particular the fixed point certified by core/connection/
// PlanarCertificate.hpp). This is hypothesis (X2) of Theorem X in the full Hénon-like space, without the reduction to the
// area-preserving class used by Gaidashev & Johnson (2015, arXiv:1412.5900).
//
// Method. L = DR is enclosed column by column over the whole ball of maps by ball arithmetic
// (RenormalizationDerivative::applyMonomial, and applyTail for all monomials of degree > N). Work with L^m (m >= 1; the
// eigenvalues of L outside D(0, rho) correspond with multiplicity to those of L^m outside D(0, rho^m)) in a basis T whose
// first vectors V are the float eigenvectors of the dominant eigenvalues (|mu| > tau; real and imaginary parts for complex
// pairs) and whose other vectors are (I - Pi) e_j, Pi = V (Z^T V)^(-1) Z^T the float spectral projection (Z the left
// eigenvectors) and e_j the monomials that are not pivots of a partial-pivoting elimination of V. T^(-1) is enclosed from
// a float inverse P by eta = ||I - P T|| (Neumann series). Let K = T^(-1) L^m T = [[A, B], [C, D]], U the unstable
// eigenvector coordinates and S the others with the tail, in the l1 norm with diagonal weights W (chosen on S as the
// eigenvector of the monotone map v -> v |K_SS| + max(v) slack, so that all weighted column masses of D are equal). If
// ||D|| <= a < rho^m, then z with |z| >= rho^m is in the spectrum iff the |U| x |U| Schur complement
// A - z + B (z - D)^(-1) C is singular, and ||B (z - D)^(-1) C|| <= ||B|| ||C|| / (|z| - a). With A = diag(K_ii) + dA, all
// such z lie in the discs |z - K_ii| <= ||dA|| + ||B|| ||C|| / (rho^m - a); if these are disjoint and outside
// D(0, rho^m), the homotopy (B, C, dA) -> t (B, C, dA) keeps one eigenvalue (with multiplicity) in each disc (continuity of
// Riesz projections: Kato, Perturbation Theory for Linear Operators, Springer 1995, IV.3.4) and none elsewhere outside
// D(0, rho^m). This is the block (Schur complement) form of the Gershgorin argument used in computer-assisted spectral
// proofs (Koch, Schenkel & Wittwer 1996, SIAM Rev. 38:565, sec. 4; Arioli & Koch 2010, Nonlinearity 23:1851).
#include <dynsyslab/core/connection/PlanarRenormalization.hpp>
#include <dynsyslab/core/connection/SpectralCount.hpp>

#include <string>
#include <vector>

namespace dynsyslab::core::connection {


// phi0 and radius: the centre and radius of a ball of maps (normally the certified fixed point's ball); threshold: float
// eigenvalues of larger modulus are the unstable ones; rho: the stable radius to prove (< 1 for hyperbolicity).
// tau: float eigenvalues of larger modulus get their eigenvectors in the basis; power: m.
// The column enclosure of L = DR over the ball B(phi0, radius) in the unit vectors of the weighted l1 norm (scaled
// monomials in the BiBall index order), with the tail bound for all monomials above the degree.
OperatorEnclosure enclosePlanarDerivative(const BiBall& phi0, const PlanarSettings& s, double radius);

SpectrumCertificate certifyPlanarSpectrum(const BiBall& phi0, const PlanarSettings& s, double radius, double threshold = 1,
                                          double rho = 0.9, double tau = 0.2, int power = 1);

}  // namespace dynsyslab::core::connection
