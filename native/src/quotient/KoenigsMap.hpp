#pragma once
// The Koenigs-form branch K(u) = X(lambda c u) / c of the inverse of the certified Feigenbaum fixed point g, on wide
// fixed-point balls (QUOTIENT_SPECTRUM.md). g(x) = 1 + x^2 phi(x^2 - c0) with phi = sum a_k w^k + D, D in the weighted l1
// ball |w| <= 1.5 of radius err (Lanford 1982, Bull. AMS 6:427, redone in certify/CertifiedRenormalization.cpp); then
// |D| <= err and, by Cauchy, |D'| <= err / (1.5 - |w|) on |w| < 1.5. Roots of g(x) = w are enclosed by Krawczyk's operator
// (Krawczyk 1969, Computing 4:187; Rump 1999) in the injectivity disc of KoenigsDisc (Noshiro 1934; Warschawski 1935).
#include "WideFixed.hpp"

#include <string>
#include <vector>

namespace dynsyslab::core::quotient {

struct WideG {
    std::vector<Fx> phi, dphi;   // coefficients of phi in w = x^2 - c0 and of phi'
    Fx c0;
    double err{0};               // sup bound of the remainder D on |w| <= 1.5
};
// The certified fixed point of certify::certifyFixedPoint(defaultSetup(terms)) (double-double: err about 2e-27).
WideG certifiedG(std::size_t terms = 34);
// The fixed point certified on 256-bit midpoints (certify/WideFixedPoint.hpp), err 1e-36 and below at 44 or more terms. With a
// nonempty `file` the certificate is read from it when it exists and written there otherwise (a cache of this computation).
WideG certifiedGWide(std::size_t terms = 56, const std::string& file = "");

// g(x) and g'(x) as balls; x must satisfy |x^2 - c0| <= 1.45.
void evalG(const WideG& g, const CBall& x, CBall& value, CBall& derivative);
// The Krawczyk ball for the unique root of g(x) = w near the starting point; throws if no radius works: 3e-27..1e-24 when g.err is above 1e-28, else 1.5 to 1e4 times g.err.
CBall rootOfG(const WideG& g, const CBall& w, const CBall& start);
// Table of exp(2 pi i k / Q), k < Q, as balls.
std::vector<CBall> unitCircleTable(int Q);

struct KoenigsParameters {
    int trapezoidPoints{512};     // Q
    int terms{320};               // N_K
    double rho{1.3};              // trapezoid circle |u| = rho
    double containRadius{1.4999}; // R'
    double containBound{0.86647 * (1 + 1e-11)};   // M' >= sup_{|u| <= R'} |K|, from certifyKoenigsDisc (c of qc.py)
};
struct KoenigsData {
    Fx lam;                       // lambda = g(1)
    double lamRad{0};
    CBall x0;                     // the fixed point of g: g(x0) = 0
    Fx c;                         // the dilation constant
    std::vector<Fx> Km;           // Taylor coefficients of K (mid)
    std::vector<double> Kr;       // and their radii (aliasing included)
    double tauK{0};               // tail: sum_{m >= N_K} |K_m| r^m <= tauK
    double secondsSpent{0};
};
KoenigsData buildKoenigs(const WideG& g, const KoenigsParameters& p, double r);

}  // namespace dynsyslab::core::quotient
