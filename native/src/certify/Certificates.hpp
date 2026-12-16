#pragma once
// Internal stages of the certified universal jets (CertifiedJets.hpp). Each stage is a Newton-Kantorovich argument in the
// weighted l1 space of RenormalizationBall.hpp ("radii polynomial" form: Yamamoto 1998, SIAM J. Numer. Anal. 35:2004;
// Day, Lessard & Mischaikow 2007, SIAM J. Numer. Anal. 45:1398; van den Berg & Lessard 2015, Notices AMS 62:1057):
// with an approximate inverse A of DF at an approximate zero x^, if ||A F(x^)|| <= Y and ||I - A DF(x)|| <= Z(r) on the
// ball B(x^, r), and Y + Z(r) r < r, then F has exactly one zero in that ball.
#include "RenormalizationBall.hpp"

#include <vector>

namespace dynsyslab::core::certify {

using Matrix = std::vector<std::vector<double>>;

struct Setup {
    Algebra A;            // formal mode, disk of the certificates
    Coordinates k;
    std::size_t L{};      // coefficients of phi (degree L - 1 in w)
};
Setup defaultSetup(std::size_t terms);

struct FixedPoint { Ball phi; double radius{}, Y{}, Z{}; };
FixedPoint certifyFixedPoint(const Setup& s);

// DPhi at every phi of a ball: columns DPhi e_k (k < L) as balls, and the bound on high modes.
struct Operator {
    std::vector<Ball> column;
    double tail{};       // sup over k >= L of ||DPhi w^k|| / rho^k
    Matrix mid;          // midpoints of the columns, row i = coefficient i
};
Operator encloseDerivative(const Setup& s, const Ball& phiBall);

struct Eigenpair { Interval mu; Ball vector; double radius{}, Y{}, Z1{}, Z2{}; };   // Y, Z1, Z2: the radii polynomial
Eigenpair certifyEigenpair(const Setup& s, const Operator& B, double guess);

// The solution of (DPhi - mu) x = b, b a ball, mu an interval; Z < 1 is also the proof that DPhi - mu is invertible.
struct Solve { Ball x; double Z{}; };
Solve solveShifted(const Setup& s, const Operator& B, Interval mu, const Ball& b);

// Linear algebra in doubles (approximate inverses only; never part of a bound except through the checks).
Matrix inverseOf(Matrix a);
double weightedNorm(const Setup& s, const Ball& x);

// Hypothesis H1 of PLANAR_QUANTITATIVE.md (CertifiedCone.cpp): a cone certificate for the renormalization operator on
// normalized maps f(x) = 1 + x^2 phi(x^2) + x^3 beta(x^2) that need not be even, uniformly on the ball
// {g + u v + w : |u| <= r1, N(w) <= r1}. N is the adapted norm described in CertifiedCone.cpp; projections have norm P = 1.
struct ConeCertificate {
    std::size_t L{};
    double r1{}, kappaPhi{}, kappaBeta{}, R{};
    double c1{};          // sup_D |h| <= c1 N(h)
    double cM{};          // N(h) <= cM N0(h), N0 the plain weighted l1 norm (kappaPhi ||phi|| + kappaBeta ||beta||)
    double epsilonT{};    // ||I - M T|| in the adapted coordinates
    double mu{}, beta{}, gamma{}, theta{}, Omega{}, P{1};
    double tail{}, operatorBound{}, spread{}, rY{};
    std::vector<double> eigenvalues;   // the three leading numerical eigenvalues used for the adapted basis
};
ConeCertificate certifyCone(const Setup& s, const Ball& phiG, double r1);

// The map and its derivative on pairs (phi, beta), for tests: R f and DR(f) h, f = (phi, beta), h = (hPhi, hBeta).
struct MapPair { Ball phi, beta; };
MapPair renormalizePair(const Setup& s, const MapPair& f);
MapPair renormalizePairDerivative(const Setup& s, const MapPair& f, const std::vector<double>& hPhi, const std::vector<double>& hBeta);

}  // namespace dynsyslab::core::certify
