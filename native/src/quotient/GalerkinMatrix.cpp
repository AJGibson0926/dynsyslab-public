// Galerkin matrix of the quotient transfer operator: see GalerkinMatrix.hpp. Port of the matrix stage of qc.py.
#include "GalerkinMatrix.hpp"

#include <dynsyslab/numerics/ParallelRows.hpp>

#include <algorithm>
#include <stdexcept>

namespace dynsyslab::core::quotient {

void seriesProduct(const std::vector<Fx>& am, const std::vector<double>& ar, const std::vector<Fx>& bm,
                   const std::vector<double>& br, std::size_t L, std::vector<Fx>& cm, std::vector<double>& cr) {
    const std::size_t la = am.size(), lb = bm.size();
    cm.assign(L, Fx(0));
    numerics::parallelRows(L, [&](std::size_t m) {      // coefficient m: an exact sum, so the order does not matter
        Fx s = 0;
        for (std::size_t i = m < lb ? 0 : m - lb + 1; i < std::min(la, m + 1); ++i) if (!am[i].is_zero() && !bm[m - i].is_zero()) s += am[i] * bm[m - i];
        cm[m] = floorShift(s, kShift);
    });
    std::vector<double> aa(la), bb(lb);
    for (std::size_t i = 0; i < la; ++i) aa[i] = fxAbs(am[i]);
    for (std::size_t j = 0; j < lb; ++j) bb[j] = fxAbs(bm[j]);
    cr.assign(L, 0.0);
    auto conv = [&](const std::vector<double>& x, const std::vector<double>& y) {
        for (std::size_t i = 0; i < std::min(x.size(), L); ++i) {
            if (x[i] == 0) continue;
            for (std::size_t j = 0; j < std::min(y.size(), L - i); ++j) cr[i + j] += x[i] * y[j];
        }
    };
    conv(aa, br); conv(ar, bb); conv(ar, br);
    for (auto& x : cr) x = (x + double(lb) * ulpBound()) * kInflate;
}

GalerkinMatrix buildGalerkin(const KoenigsData& K, int N, double r) {
    GalerkinMatrix G;
    G.N = N; G.r = r; G.tauK = K.tauK;
    const int NK = int(K.Km.size());
    auto normAt = [&](double R) {
        double s = 0;
        for (int m = 0; m < NK; ++m) s += (fxAbs(K.Km[m]) + K.Kr[m]) * std::pow(R, m);
        return s * kInflate;
    };
    G.nK = normAt(r) + K.tauK;
    G.q = G.nK / r;
    if (!(G.q < 1)) throw std::runtime_error("quotient certificate: ||K||_r / r >= 1");
    const double R2 = 1.4, nK2 = normAt(R2);
    const std::size_t N2 = std::size_t(std::max(2 * N, 420));
    G.Pm.assign(std::size_t(N), std::vector<Fx>(std::size_t(N)));
    G.Pr.assign(std::size_t(N) * std::size_t(N), 0.0);
    G.tailNorm.assign(std::size_t(N), 0.0);
    // The constant series 1 (the long series starts at K^0 = 1, so that ||W||_r = 1 (1 + 1e-14) in the plain case).
    const double nW2 = 1.0 * kAbsPad * kInflate;
    std::vector<Fx> sm(N2, Fx(0)), tm;
    std::vector<double> sr(N2, 0.0), tr;
    sm[0] = fxOne();
    for (int j = 0; j < N; ++j) {
        if (j > 0) { seriesProduct(sm, sr, K.Km, K.Kr, N2, tm, tr); sm.swap(tm); sr.swap(tr); }
        for (int m = 0; m < N; ++m) { G.Pm[std::size_t(m)][std::size_t(j)] = sm[std::size_t(m)]; G.Pr[std::size_t(m) * std::size_t(N) + std::size_t(j)] = sr[std::size_t(m)]; }
        double t = 0;
        for (std::size_t m = std::size_t(N); m < N2; ++m) t += (fxAbs(sm[m]) + sr[m]) * std::pow(r, double(m));
        t += std::pow(r / R2, double(N2)) / (1 - r / R2) * nW2 * std::pow(nK2, j);
        G.tailNorm[std::size_t(j)] = t * kInflate;
    }
    G.lamPow.push_back(fxOne()); G.lamPowRad.push_back(0.0);
    const double lamd = std::abs(fxToDouble(K.lam));
    for (int j = 1; j <= N; ++j) {
        const Fx prev = G.lamPow.back();
        G.lamPow.push_back(fxMul(prev, K.lam));
        const double pr = G.lamPowRad.back();
        G.lamPowRad.push_back((fxAbs(prev) * K.lamRad + pr * lamd * kAbsPad + pr * K.lamRad + ulpBound()) * kInflate);
    }
    return G;
}

}  // namespace dynsyslab::core::quotient
