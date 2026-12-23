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

// The stages that touch only the fixed point are templates on the midpoint type M (double-double: the aliases below; 256-bit:
// WideFixedPoint.hpp), implemented in FixedPointCertificate.hpp.
template <class M> struct SetupT {
    AlgebraT<M> A;        // formal mode, disk of the certificates
    Coordinates k;
    std::size_t L{};      // coefficients of phi (degree L - 1 in w)
};
using Setup = SetupT<DD>;
template <class M> SetupT<M> defaultSetupOf(std::size_t terms) {
    SetupT<M> s;
    s.L = terms;
    s.A.D.rho = 1.5;
    s.A.D.length = terms + 1;
    s.k.c = 0.7;
    return s;
}
Setup defaultSetup(std::size_t terms);

template <class M> struct FixedPointT { BallT<M> phi; double radius{}, Y{}, Z{}; };
using FixedPoint = FixedPointT<DD>;
FixedPoint certifyFixedPoint(const Setup& s);
// The same Newton refinement and Newton-Kantorovich check from a given start phi (coefficients in w = z - c, padded or cut
// to L). Any nondegenerate fixed point of Phi is reached this way, for instance those of higher critical order
// (core/criticality/CriticalityLadder.hpp).
FixedPoint certifyFixedPointFrom(const Setup& s, std::vector<DD> phi, int newtonSteps);

// DPhi at every phi of a ball: columns DPhi e_k (k < L) as balls, and the bound on high modes.
template <class M> struct OperatorT {
    std::vector<BallT<M>> column;
    double tail{};       // sup over k >= L of ||DPhi w^k|| / rho^k
    Matrix mid;          // midpoints of the columns, row i = coefficient i
};
using Operator = OperatorT<DD>;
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
// {g + u v + w : |u| <= r1, N(w) <= r1}. N is the adapted norm described in CertifiedCone.cpp (tailWeight = Lambda, the
// weight of the modes beyond L); projections have norm P = 1. The columns are enclosed in mean-value form with the second
// derivative over the box (CertifiedConeSecond.cpp).
struct ConeCertificate {
    std::size_t L{};
    double r1{}, ru{}, kappaPhi{}, kappaBeta{}, R{};   // ru: radius in u (= r1 unless anisotropic)
    double c1{};          // sup_D |h| <= c1 N(h)
    double cM{};          // N(h) <= cM N0(h), N0 the plain weighted l1 norm (kappaPhi ||phi|| + kappaBeta ||beta||)
    double epsilonT{};    // ||I - M T|| in the adapted coordinates
    double mu{}, beta{}, gamma{}, theta{}, Omega{}, P{1};
    // The graph transform along the unstable direction contracts at rate 1/(M - G), M the lower bound of mu and G the upper
    // bound of gamma (the coupling of v into E): graphGap is a lower bound of M - G (rounded down) and graphContraction
    // records M - G > 1, the inequality the Lean graph-transform proof takes from this certificate (Hirsch, Pugh & Shub
    // 1977, the graph transform; PLANAR_QUANTITATIVE.md, Theorem Q4).
    double graphGap{};
    bool graphContraction{false};
    double tail{}, operatorBound{}, spread{}, rY{};
    double tailWeight{1};              // Lambda
    double slope{};                    // largest second-derivative rate per unit r1 (column bounds widen by r1 * slope)
    // Lipschitz rates of DR over the box, per unit max(|u|, N(w)) of f - g and per unit N of the column, split by row and
    // column: rateA (u-row, column v), rateC (E-rows, column v), rateB and rateD (u-row and E-rows, columns in E, the
    // modes beyond L included through the tail column). |a(f) - a(g)| <= rateA max(|u|, N(w)), and so on.
    double rateA{}, rateB{}, rateC{}, rateD{};
    std::vector<double> headWeight;    // a_k >= sum_j omega_j |M_jk|: N(h) = sum_k a_k |h_k| on the first L modes
    std::vector<double> eigenvalues;   // the three leading numerical eigenvalues used for the adapted basis
    Matrix adaptedM;                   // M (2L x 2L, doubles): the adapted coordinates y = M h_f that define N
    std::vector<double> omega;         // omega_j = N0(T e_j) (rounded up): N(h) = sum_j omega_j |y_j| + Lambda N0(tail)
};
// ru > 0: the anisotropic box {|u| <= ru, N(w) <= r1} (Chapter Q, section Q.11). In the scaled coordinate u~ = (r1 / ru) u
// the box is a ball of radius r1 and the cone blocks are b~ = (r1 / ru) b, c~ = (ru / r1) c; beta and gamma are reported
// unscaled, Omega for the scaled blocks. ru = 0 means ru = r1 (the isotropic box of Theorem Q5).
ConeCertificate certifyCone(const Setup& s, const Ball& phiG, double r1, double tailWeight = 1, double ru = 0);
// c2sharp with N(h) <= c2sharp sup |h| on D_out = {x : |x^2 - c| <= rhoOut}, for h in T_1 (bounds the coupling of Theorem Q2
// in the norm N: C_N^# = c2sharp C_N,out).
double adaptedOuterConstant(const ConeCertificate& c, const Setup& s, double rhoOut);
// The Parseval step of c2sharp. Given sa >= sqrt(sum_n a_n^2 rhoOut^(-2n)) and sb >= the same for the beta weights b_n, it
// bounds sum a_n |hphi_n| + sum b_n |hbeta_n| / sup_{D_out} |h| for h = A(x^2) + x B(x^2), A = z hphi(z - c), B = z hbeta(z - c):
// the smaller of (i) sa sqrt(m2) + sb sqrt(m3) and (ii) sqrt(m2 (sa^2 + sb^2 / (rhoOut - c))), where m_k is the circle mean
// of |z|^(-k) on |z - c| = rhoOut, m_k = rhoOut^(-k) 2F1(k/2, k/2; 1; c^2 / rhoOut^2) (m2 = 1 / (rhoOut^2 - c^2)). (i) uses
// |A| <= S, |B| <= S / |z|^(1/2); (ii) uses |A|^2 + |z| |B|^2 = (|h(x)|^2 + |h(-x)|^2) / 2 <= S^2 with weight rhoOut - c on
// beta (Cauchy-Schwarz once over both series). Both replace the former bound sa / (rhoOut - c) + sb / (rhoOut - c)^(3/2).
double outerParseval(double sa, double sb, double rhoOut, double c);

// The map and its derivative on pairs (phi, beta), for tests: R f and DR(f) h, f = (phi, beta), h = (hPhi, hBeta).
struct MapPair { Ball phi, beta; };
MapPair renormalizePair(const Setup& s, const MapPair& f);
MapPair renormalizePairDerivative(const Setup& s, const MapPair& f, const std::vector<double>& hPhi, const std::vector<double>& hBeta);
// D^2R(f)[k, h], for tests.
MapPair renormalizePairSecond(const Setup& s, const MapPair& f, const MapPair& k, const std::vector<double>& hPhi,
                              const std::vector<double>& hBeta);

}  // namespace dynsyslab::core::certify
