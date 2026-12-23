// Universal certificates UC1-UC3 for Lanford's operator (core/UniversalSpectrum.hpp; references there).
#include <dynsyslab/core/UniversalSpectrum.hpp>

#include <dynsyslab/core/connection/SpectralCount.hpp>

#include "certify/Certificates.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <sstream>

namespace dynsyslab::core {
namespace {
using certify::addUp;
using certify::mulUp;
using certify::up;
double down(double x) { return numerics::roundDown(x); }

// Lanford's DR(g) over the certified ball, in the unit vectors w^k / rho^k of the weighted l1 norm.
connection::OperatorEnclosure enclosure(const certify::Setup& s, const certify::Operator& B) {
    const int n = int(s.L);
    connection::OperatorEnclosure L;
    L.n = n;
    L.centre.assign(std::size_t(n) * std::size_t(n), 0.0);
    L.eps.assign(std::size_t(n), 0.0);
    double norm = 0;
    for (int k = 0; k < n; ++k) {
        const auto& col = B.column[std::size_t(k)];
        const double wk = s.A.D.weightLow(std::size_t(k));
        double e = col.err, mass = 0;
        for (std::size_t i = 0; i < col.a.size() && i < std::size_t(n); ++i) {
            const double wi = s.A.D.weight(i);
            const double m = col.a[i].mid();
            // the double midpoint differs from the double-double one by at most 2^-52 |m|
            e = addUp(e, mulUp(addUp(col.a[i].r, mulUp(2.3e-16, std::abs(m))), wi));
            const double c = m * wi / wk;   // rounding covered below
            L.centre[std::size_t(k) * std::size_t(n) + i] = c;
            mass = addUp(mass, std::abs(c));
        }
        L.eps[std::size_t(k)] = addUp(up(e / wk), mulUp(double(8) * 2.3e-16, mass));
        norm = std::max(norm, addUp(mass, L.eps[std::size_t(k)]));
    }
    L.tail.assign(std::size_t(n), 0.0);
    L.tailErr = B.tail;
    L.norm = std::max(norm, B.tail);
    return L;
}

struct Rate { double lo, hi; std::string name; };
Rate times(const Rate& a, const Rate& b) {
    const double c[4] = {a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi};
    double lo = c[0], hi = c[0];
    for (double x : c) { lo = std::min(lo, x); hi = std::max(hi, x); }
    return {down(lo - 1e-300) - std::abs(lo) * 2.3e-16, up(hi + std::abs(hi) * 2.3e-16), a.name + " " + b.name};
}
}  // namespace

UniversalSpectrum certifyUniversalSpectrum(int terms, double rhoCount, double threshold, double tau, int productOrder, double rhoOuter) {
    const auto start = std::chrono::steady_clock::now();
    UniversalSpectrum out;
    out.rhoCount = rhoCount;
    const certify::Setup s = certify::defaultSetup(std::size_t(terms));
    const certify::FixedPoint g = certify::certifyFixedPoint(s);
    out.fixedPointRadius = g.radius;
    const certify::Operator B = certify::encloseDerivative(s, g.phi);
    const auto L = enclosure(s, B);
    const auto sp = connection::countSpectrum(L, threshold, rhoCount, tau, 1);
    out.countProved = sp.proved;
    out.stableBlockNorm = sp.worstColumn;
    out.centre = sp.centre;
    out.radius = sp.radius;
    out.countNote = sp.note;
    out.floatSpectrum = sp.stableModuli;
    // UC2 from the counted discs: lambda_2 is the counted eigenvalue nearest -0.1236527, delta the largest.
    if (sp.proved && !sp.centre.empty()) {
        std::size_t iDelta = 0, iL2 = 0;
        for (std::size_t i = 0; i < sp.centre.size(); ++i) {
            if (sp.centre[i] > sp.centre[iDelta]) iDelta = i;
            if (std::abs(sp.centre[i] + 0.1236527) < std::abs(sp.centre[iL2] + 0.1236527)) iL2 = i;
        }
        const auto disc = [&](std::size_t i, const std::string& name) {
            return Rate{down(sp.centre[i] - sp.radius[i]), up(sp.centre[i] + sp.radius[i]), name};
        };
        const Rate l2 = disc(iL2, "lambda_2"), d = disc(iDelta, "delta");
        const Rate target = times(l2, l2);
        out.lambda2Squared = 0.5 * (target.lo + target.hi);
        std::vector<Rate> rates;
        // linear rates delta^-n mu, n >= 0, while |delta^-n mu| can exceed rho_count
        const Rate dInv{down(1 / d.hi), up(1 / d.lo), "delta^-1"};
        for (std::size_t i = 0; i < sp.centre.size(); ++i) {
            Rate r = disc(i, "mu" + std::to_string(i));
            for (int k = 0; k < 40 && std::max(std::abs(r.lo), std::abs(r.hi)) > 0.5 * rhoCount; ++k) {
                rates.push_back(r);
                r = times(r, dInv);
            }
        }
        // products of at most productOrder factors from the counted eigenvalues other than delta, and delta^-1
        std::vector<Rate> base{dInv};
        for (std::size_t i = 0; i < sp.centre.size(); ++i) if (i != iDelta) base.push_back(disc(i, "mu" + std::to_string(i)));
        std::vector<std::pair<Rate, std::vector<std::size_t>>> level{{Rate{1, 1, ""}, {}}};
        for (int order = 1; order <= productOrder; ++order) {
            std::vector<std::pair<Rate, std::vector<std::size_t>>> next;
            for (const auto& [r, idx] : level)
                for (std::size_t b = idx.empty() ? 0 : idx.back(); b < base.size(); ++b) {
                    Rate p = times(r, base[b]);
                    if (std::max(std::abs(p.lo), std::abs(p.hi)) <= 0.5 * rhoCount) continue;
                    auto id = idx;
                    id.push_back(b);
                    next.push_back({p, id});
                    const bool isL2L2 = id.size() == 2 && base[id[0]].name == "mu" + std::to_string(iL2) && id[0] == id[1];
                    if (order >= 2 && !isL2L2) rates.push_back(p);
                }
            level = std::move(next);
        }
        out.ratesChecked = int(rates.size());
        out.nonresonanceProved = true;
        out.nearestRateGap = 1e300;
        for (const auto& r : rates) {
            if (r.name == "mu" + std::to_string(iL2) + " mu" + std::to_string(iL2)) continue;
            const double gap = std::max(down(r.lo - target.hi), down(target.lo - r.hi));   // > 0: disjoint
            if (gap < out.nearestRateGap) { out.nearestRateGap = gap; out.nearestRate = r.name; }
            if (!(gap > 0)) out.nonresonanceProved = false;
        }
    }
    // UC3 at g: |psi'| > 0 on |w| <= 1.5 (w = z - 0.7), from the fixed point certified on |w| <= rhoOuter.
    if (rhoOuter > 1.5) {
        certify::Setup so = certify::defaultSetup(std::size_t(terms));
        so.A.D.rho = rhoOuter;
        const certify::FixedPoint go = certify::certifyFixedPoint(so);
        const auto& D = so.A.D;
        const double c = so.k.c;
        // psi'(w) = phi(w) + (w + c) phi'(w); on a box of centre w0 and half-width h, the polynomial part by its Taylor bound
        // at w0 (|p(w) - p(w0)| <= sup|p'| |w - w0|), the error ball E through |E| <= e and |E'| <= e / (rhoOuter - 1.5) ...
        // computed with the sup over the disc |w| <= 1.5 of the polynomial's derivatives in complex double with margins.
        std::vector<std::complex<double>> a(go.phi.a.size());
        double coefErr = 0;
        for (std::size_t i = 0; i < a.size(); ++i) { a[i] = go.phi.a[i].mid(); coefErr = addUp(coefErr, mulUp(go.phi.a[i].r, D.weight(i))); }
        const double e = addUp(go.phi.err, coefErr);   // ||phi - p|| on |w| <= rhoOuter
        const double R = 1.5, gapR = down(rhoOuter - R);
        const double eVal = e, eDer = up(e / gapR);    // |E(w)| <= e, |E'(w)| <= e / (rhoOuter - R) on |w| <= R
        // second-derivative bound of p on |w| <= R + h (majorant series) for the box remainder
        const int grid = 160;
        const double h = R / grid * std::sqrt(2.0);
        double p2 = 0, p3 = 0;
        for (std::size_t i = 2; i < a.size(); ++i) p2 = addUp(p2, mulUp(mulUp(double(i * (i - 1)), std::abs(a[i])), std::pow(R + h, double(i - 2)) * (1 + 1e-12)));
        for (std::size_t i = 1; i < a.size(); ++i) p3 = addUp(p3, mulUp(double(i), std::abs(a[i]) * std::pow(R + h, double(i - 1)) * (1 + 1e-12)));
        // |psi'(w) - psi'(w0)| <= (sup|p'| + (|w| + c) sup|p''| + sup|p'|) h on the box: d/dw psi' = 2 p' + (w + c) p''
        const double lip = up(mulUp(2, p3) + mulUp(up(R + h + c), p2));
        double minVal = 1e300;
        for (int ix = -grid; ix <= grid; ++ix)
            for (int iy = -grid; iy <= grid; ++iy) {
                const std::complex<double> w0(R * ix / grid, R * iy / grid);
                if (std::abs(w0) > R + h) continue;
                std::complex<double> p(0), dp(0);
                double m0 = 0, m1 = 0;   // majorants at |w0|, for the rounding of the Horner sums (< 1e-13 of them)
                for (std::size_t i = a.size(); i-- > 0;) {
                    dp = dp * w0 + p; p = p * w0 + a[i];
                    m1 = m1 * std::abs(w0) + m0; m0 = m0 * std::abs(w0) + std::abs(a[i]);
                }
                const double rounding = up(1e-13 * (m0 + (std::abs(w0) + c) * m1) + 1e-300);
                const double val = std::abs(p + (w0 + c) * dp);
                const double lower = down(val * (1 - 1e-15) - rounding - mulUp(lip, h) - eVal - mulUp(up(std::abs(w0) + c + h), eDer));
                minVal = std::min(minVal, lower);
            }
        out.derivativeMin = minVal;
        out.derivativeNonzero = minVal > 0;
    }
    out.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    return out;
}

}  // namespace dynsyslab::core
