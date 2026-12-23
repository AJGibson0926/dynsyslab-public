#pragma once
// Certified enclosure of the transfer eigenvalues kappa_n (odd n) of the quotient operator of the Feigenbaum fixed point
// (Lemma Q of the quotient spectrum lemma; docs/architecture/QUOTIENT_SPECTRUM.md). Port of qc.py and disc_cert.py of
// research/theory-compendium/conj/kappa-hp/qc.
//
// E phi(u) = (phi(lambda u) + phi(K(u))) / 2 on the weighted l1 space X_r of power series (norm sum |phi_j| r^j), with
// K(u) = X(lambda c u) / c, X the branch of g^-1 through x0 = g^-1(0) in the Koenigs coordinate. kappa_n is the eigenvalue
// near lambda^n / 2; d_n = 1 - 2 kappa_n / lambda^n and d_n^(1) = -lambda^-n [u^n] K^n is its first-order term.
// Method: Krawczyk enclosures of the roots of g (Krawczyk 1969), a trapezoid-rule Taylor expansion of K with a
// certified aliasing bound (Rump 1999), and a Newton-Kantorovich argument in radii-polynomial form (Yamamoto 1998; Day,
// Lessard & Mischaikow 2007) on a Galerkin truncation with analytic tails. The fixed point is Lanford's theorem (Lanford
// 1982, Bull. AMS 6:427). Injectivity of g on a disc follows Noshiro (1934) and Warschawski (1935); nuclearity of E
// follows Ruelle (1976).
#include <cstddef>
#include <string>

namespace dynsyslab::core {

struct QuotientOptions {
    int N{0};                       // Galerkin size; 0 selects 40 + 5 n for n <= 37 and 280 beyond
    double r{1.2};                  // weight of the space X_r
    std::string seedKappa;          // decimal seed of kappa_n; empty: built-in seed for n <= 9, else lambda^n / 2 + P_nn
    std::size_t fixedPointTerms{34};
    // The fixed point on 256-bit midpoints (certify/WideFixedPoint.hpp, `wideTerms` terms) instead of double-double: err 1e-36 or
    // below instead of 2e-27, which shrinks the ratio radius at n = 61 from 0.2 (QUOTIENT_SPECTRUM.md). fixedPointFile caches it.
    bool wideFixedPoint{false};
    std::size_t wideTerms{56};
    std::string fixedPointFile;
    int trapezoidPoints{512};       // Q
    int koenigsTerms{320};          // N_K
};

// All midpoints are decimal strings (about 70 digits); every radius is a rigorous upper bound.
struct QuotientEigenvalue {
    bool certified{false};
    int n{0}, N{0};
    std::string kappaMid, dMid, d1Mid, factorMid;   // kappa_n, d_n, d_n^(1), d_n / d_n^(1)
    double kappaRad{0}, dRad{0}, d1Rad{0}, factorRad{0};
    double W{0}, Y{0}, Z0{0}, normA{0}, q{0}, tauK{0}, seconds{0};
    double fixedPointErr{0};
};
[[nodiscard]] QuotientEigenvalue certifyQuotientEigenvalue(int n, const QuotientOptions& options = {});
// Schema dynsyslab.quotient-eigenvalue-certificate/v1 (the fields of qc_nNN.json plus the provenance of g).
[[nodiscard]] std::string quotientEigenvalueJson(const QuotientEigenvalue& c);

// The containment gate of the Koenigs form (disc_cert.py): a convex region Omega on which g is injective (Re g'(x) / g'(x0) > 0),
// every w with |w| <= |lambda c| r has a root in Omega (Krawczyk cover), and an upper bound of sup_{|u| <= r} |K|.
struct KoenigsDiscCertificate {
    bool certified{false};
    double x0{0}, lambda{0}, discRadius{0}, minRealPart{0}, maxK{0};
};
[[nodiscard]] KoenigsDiscCertificate certifyKoenigsDisc(double r = 1.5, std::size_t fixedPointTerms = 34);

}  // namespace dynsyslab::core
