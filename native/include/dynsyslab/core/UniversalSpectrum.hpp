#pragma once
// Universal certificates UC1-UC3 of the closure note (research/theory-compendium/CLOSURE-2026-12-20.md, section 5) for
// Lanford's operator: R f(x) = f(f(s x)) / s on even maps f(x) = psi(x^2), psi(z) = 1 + z phi(z - 0.7), phi in the weighted
// l1 space of the disc |z - 0.7| <= rho (Lanford 1982, Bull. Amer. Math. Soc. 6:427; the certified jets of
// core/CertifiedJets.hpp use the same space with rho = 1.5).
//
// UC1: the eigenvalues of DR(g) outside a disc D(0, rho_count), each in its own disc, and none elsewhere outside it, for
// every map in the certified ball around g. Columns of DR are enclosed over the ball (certify::encloseDerivative) and the
// count is the Schur-complement argument of core/connection/SpectralCount.hpp.
// UC2: lambda_2^2 differs from every linear rate delta^-n mu (mu an eigenvalue of DR(g), n >= 0) and from every product of
// at most `productOrder` rates taken from the counted eigenvalues other than delta and delta^-1, other than lambda_2 lambda_2
// itself, of modulus above rho_count. With rho_count < lambda_2^2 the linear rates of the uncounted eigenvalues lie below
// lambda_2^2, so the finitely many counted ones decide.
// UC3 (at g): G' = psi' has no zero on the closed disc |z - 0.7| <= 1.5 (G' enclosed on a covering of the disc by boxes;
// the error ball through a Cauchy estimate, from the fixed point certified on a disc of radius rhoOuter > 1.5).
#include <string>
#include <vector>

namespace dynsyslab::core {

struct UniversalSpectrum {
    bool countProved{false};
    double rhoCount{0}, stableBlockNorm{0}, fixedPointRadius{0};
    std::vector<double> centre, radius;   // the counted eigenvalues (one per disc)
    std::vector<double> floatSpectrum;    // the float eigenvalues of largest modulus (for naming)
    std::string countNote;
    // UC2
    bool nonresonanceProved{false};
    double lambda2Squared{0};             // midpoint of the enclosure of lambda_2^2
    double nearestRateGap{0};             // the smallest |rate - lambda_2^2| minus the radii, over all rates checked
    std::string nearestRate;
    int ratesChecked{0};
    // UC3 at g
    bool derivativeNonzero{false};
    double derivativeMin{0};              // lower bound of |G'| on the disc
    double seconds{0};
};

// terms: coefficients of phi; rhoCount: the counting radius; threshold: float eigenvalues above it are counted;
// tau: float eigenvalues above it are put in the basis; rhoOuter: the disc on which g is certified for UC3 (0: skip UC3).
UniversalSpectrum certifyUniversalSpectrum(int terms = 30, double rhoCount = 0.0150, double threshold = 0.0152, double tau = 0.005,
                                           int productOrder = 4, double rhoOuter = 1.6);

}  // namespace dynsyslab::core
