// Items 1 to 3 of Hypothesis F from the certified bounds (core/FamilyItems.hpp; docs/architecture/FAMILY_CERTIFICATE.md).
// Every combination is outward-rounded interval arithmetic (Moore, Kearfott & Cloud, Introduction to Interval Analysis,
// SIAM 2009); Cauchy's estimate in p for item 3 (Ahlfors, Complex Analysis, 1979). Port of the final combination in
// research/pendulum-atlas/runs/famcert/FINDINGS.md ("RESULT").
#include <dynsyslab/core/FamilyItems.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
using numerics::Interval;

FamilyItems familyItems(const AdaptedNorm& n, const HeadPolynomial& P, const FamilyItemsInput& in) {
    if (!(in.a > 0 && in.a < 1) || in.pieces < 1 || !(in.R > 0)) throw std::invalid_argument("family items: need 0 < a < 1, R > 0");
    FamilyItems r;
    const Interval c2(n.c2sharp), r1(n.r1);
    r.etaJ = (c2 * Interval(in.deltaJ)).hi;
    r.eta1 = (c2 * Interval(in.delta1)).hi;
    // The split constants (Chapter Q, section Q.11): |u_r| <= c2sharpU deltaJ and N(w_r) <= c2sharpW deltaJ separately; item 1
    // needs each coordinate in the box, item 2 needs |u_r| + N(w_r) <= min(c2sharp, c2sharpU + c2sharpW) deltaJ.
    const bool split = n.c2sharpU > 0 && n.c2sharpW > 0;
    r.etaJU = split ? (Interval(n.c2sharpU) * Interval(in.deltaJ)).hi : r.etaJ;
    r.etaJW = split ? (Interval(n.c2sharpW) * Interval(in.deltaJ)).hi : r.etaJ;
    r.duLow = INFINITY;
    for (int k = 0; k < in.pieces; ++k) {   // exact coordinates of P (and of dP/dp) on the pieces of J
        const double p0 = -in.a + 2 * in.a * k / in.pieces, p1 = k + 1 == in.pieces ? in.a : -in.a + 2 * in.a * (k + 1) / in.pieces;
        const auto co = headCoordinates(n, P, p0, p1), dc = headDerivativeCoordinates(n, P, p0, p1);
        r.uPSup = std::max(r.uPSup, co.u.mag());
        r.wPSup = std::max(r.wPSup, co.w);
        if (dc.u.lo <= 0 && dc.u.hi >= 0) r.duLow = 0;
        else r.duLow = std::min(r.duLow, std::min(std::abs(dc.u.lo), std::abs(dc.u.hi)));
        r.duHigh = std::max(r.duHigh, dc.u.mag());
        r.dwSup = std::max(r.dwSup, dc.w);
    }
    r.uMinus = headCoordinates(n, P, -in.a, -in.a).u;
    r.uPlus = headCoordinates(n, P, in.a, in.a).u;
    const Interval eps = Interval(in.lambda) * Interval(in.eF);
    // The box |u| <= ru, N(w) <= r1 (ru = r1 unless anisotropic, Chapter Q section Q.12). In the norm max(kappa |u|, N(w)),
    // kappa = r1 / ru, it is a ball of radius r1 and the stable manifold u = h(s) is 1-Lipschitz, so |h(s)| <= ||s|| / kappa.
    // With a certified slope sigma (Lemma S: Lip(h) <= sigma in |u| per ||s||, h(0) = 0) the bound is sigma ||s||; kappa below
    // is max(r1 / ru, 1 / sigma), so every |h| and d_p h term reads ||.|| / kappa.
    const double ru = n.ru > 0 ? n.ru : n.r1;
    Interval kappa = Interval(n.r1) / Interval(ru);
    if (n.graphSlope > 0) kappa = Interval(std::max(kappa.lo, (Interval(1) / Interval(n.graphSlope)).lo));
    // item 1: |u| <= |u_P| + |u_r| <= ru, N(w) <= N(w_P) + N(w_r), ||s|| = max(N(w), lambda e(F)) <= r1 - m
    r.supU = (Interval(r.uPSup) + Interval(r.etaJU)).hi;
    r.supW = (Interval(r.wPSup) + Interval(r.etaJW)).hi;
    r.sNorm = std::max(r.supW, eps.hi);
    r.margin = (r1 - Interval(r.sNorm)).lo;
    r.item1 = r.supU <= ru && r.margin > 0 && in.eF <= in.b0;
    // item 2: |u - h(s) - u_P| <= |u_r| + ||s|| / kappa with ||s|| <= max(N(w_P) + N(w_r), lambda e). The rest is bounded
    // jointly (|u_r| + N(w_r) / kappa <= |u_r| + N(w_r) <= c2sharp deltaJ) or by parts (c2u + c2w / kappa) deltaJ.
    const Interval restJ(std::min(r.etaJ, (Interval(r.etaJU) + Interval(r.etaJW) / kappa).hi));
    const double sBound = std::max((Interval(r.wPSup) / kappa + restJ).hi, (eps / kappa + Interval(r.etaJU)).hi);
    const Interval s(0, sBound);
    const Interval atMinus = r.uMinus - s, atPlus = r.uPlus + s;
    const Interval atMinusUp = r.uMinus + s, atPlusDown = r.uPlus - s;
    if (atMinus.lo > 0 && atPlus.hi < 0) { r.item2Minus = atMinus.lo; r.item2Plus = atPlus.hi; r.item2 = true; }
    else if (atMinusUp.hi < 0 && atPlusDown.lo > 0) { r.item2Minus = atMinusUp.hi; r.item2Plus = atPlusDown.lo; r.item2 = true; }
    else { r.item2Minus = atMinus.lo; r.item2Plus = atPlus.hi; }
    // item 3: Cauchy in p on the disc of radius 1 - a about each real p of J: |d_p u_r| <= c2u delta1 / (1 - a) and
    // N(d_p w_r) <= c2w delta1 / (1 - a) (or jointly c2sharp), and d_p h(s) costs ||d_p s|| / kappa.
    const Interval rho = Interval(1) - Interval(in.a);
    const Interval split1(std::min((c2 * Interval(in.delta1)).hi,
                                   (Interval(n.c2sharpU > 0 ? n.c2sharpU : n.c2sharp) * Interval(in.delta1) +
                                    Interval(n.c2sharpW > 0 ? n.c2sharpW : n.c2sharp) * Interval(in.delta1) / kappa).hi));
    r.cauchy = ((split1 + eps) / rho).hi;
    const Interval R(in.R);
    const Interval dw = Interval(r.dwSup) / kappa;
    r.lPrime = ((Interval(r.duLow) - dw - Interval(r.cauchy)) / R).lo;
    r.l = ((Interval(r.duHigh) + dw + Interval(r.cauchy)) / R).hi;
    r.item3 = r.lPrime > 0 && std::isfinite(r.l);
    r.holds = r.item1 && r.item2 && r.item3;
    return r;
}

}  // namespace dynsyslab::core
