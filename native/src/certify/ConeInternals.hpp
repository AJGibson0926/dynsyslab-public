#pragma once
// Internal pieces of the cone certificate of hypothesis H1 (CertifiedCone.cpp), shared with its second-derivative enclosure
// (CertifiedConeSecond.cpp). R f(x) = f(f(s x)) / s, s = f(1), on f(x) = A(x^2) + x B(x^2), A = 1 + z phi, B = z beta; the
// pair algebra is certify/PairSeries.hpp. References: Lanford (1982, Bull. Amer. Math. Soc. 6:427), Koch, Schenkel &
// Wittwer (1996, SIAM Rev. 38:565).
#include "Certificates.hpp"
#include "PairSeries.hpp"

namespace dynsyslab::core::certify::cone {

// Everything about f that DR(f) h and D^2R(f)[k, h] need, enclosed over the ball of f. The derivatives are w-derivatives
// of the series A and B (dA = A', d2A = A'') composed with q = s^2 z - c or with Y = y^2.
struct Prepared {
    Interval s, invS;
    Ball q, s2z, A, B;   // q = s^2 z - c (a value of w), s2z = s^2 z
    Ball aq, bq, dAq, dBq, d2Aq, d2Bq;
    Pair y, Y, Rf, fpY, fpSx;
    Pair AY, BY, dAY, dBY, d2AY, d2BY;
    double nY{}, ny{}, rY{}, rq{}, ns2z{}, nFpY{}, nFpSx{}, nRf{}, sLow{}, sMag{};
};

// withSecond: also enclose A'', B'' composed with q and Y (needed only by the second derivative).
Prepared prepare(const Setup& st, const PairDisk& P, const MapPair& f, bool withSecond = false);
MapPair applyDerivative(const Setup& st, const PairDisk& P, const Prepared& p, const std::vector<double>& hPhi,
                        const std::vector<double>& hBeta);
void truncate(Ball& b, std::size_t L, const Disk& D);
inline Interval at(const Ball& b, std::size_t i) { return i < b.a.size() ? b.a[i] : Interval(0); }

// F^(k) o q and F^(k) o Y (k = 0, 1, 2) for a series F with an error ball: the polynomial part by Horner, the error ball by
// the Cauchy bound ||E^(k) o Y|| <= ||E|| k! sup_n C(n,k) (r/rho)^(n-k) / rho^k, r = ||Y - c|| (binomialSup).
Ball composeK(const Disk& D, const Ball& F, const Ball& q, int k);
Pair composeK(const PairDisk& P, const Ball& F, const Pair& Y, int k);

// D^2R(f)[k, h] enclosed for every f of the prepared ball (CertifiedConeSecond.cpp). Tangent prepares along k once; the
// h-dependent compositions are cached per h.
struct Tangent {
    Interval s, invS;
    Ball q;        // tangent of q and of s2z
    Pair y, Y, Rf, fpY, fpSx;
};
// tailOrder > 0: k is an error ball (N0-size given by its err fields) with no coefficients below tailOrder, the modes beyond
// the head; its compositions then carry the factor (r / rho)^tailOrder.
Tangent prepareTangent(const Setup& st, const PairDisk& P, const Prepared& p, const MapPair& k, std::size_t tailOrder = 0);
struct Column {
    Interval h1;
    Ball hpq, hbq, dhpq, dhbq;
    Pair hpY, hbY, dhpY, dhbY, inner, num;
};
Column prepareColumn(const Setup& st, const PairDisk& P, const Prepared& p, const std::vector<double>& hPhi,
                     const std::vector<double>& hBeta);
// A tail column: h an error ball (phi part of norm <= errPhi, beta part <= errBeta) with no coefficients below tailOrder;
// its compositions carry the factor (r / rho)^tailOrder, as for a tail tangent.
Column prepareTailColumn(const Setup& st, const PairDisk& P, const Prepared& p, double errPhi, double errBeta, std::size_t tailOrder);
MapPair applySecond(const Setup& st, const PairDisk& P, const Prepared& p, const Tangent& t, const Column& h);

}  // namespace dynsyslab::core::certify::cone
