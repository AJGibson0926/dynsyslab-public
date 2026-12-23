#pragma once
// The Galerkin matrix of E phi(u) = (phi(lambda u) + phi(K(u))) / 2 on X_r (norm sum |phi_j| r^j), with enclosed entries
// P_mj = [u^m] K^j (m, j < N) and the norms of the tails ||Q_N K^j||_r (QUOTIENT_SPECTRUM.md, step "Galerkin matrix").
#include "KoenigsMap.hpp"

namespace dynsyslab::core::quotient {

struct GalerkinMatrix {
    int N{0};
    double r{1.2};
    std::vector<std::vector<Fx>> Pm;       // Pm[m][j]
    std::vector<double> Pr;                // radii, row-major N x N
    std::vector<double> tailNorm;          // ||Q_N K^j||_r <= tailNorm[j]
    std::vector<Fx> lamPow;                // lambda^j, j <= N
    std::vector<double> lamPowRad;
    double nK{0}, q{0};                    // ||K||_r (tail included) and q = ||K||_r / r < 1
    double tauK{0};
    double radiusAt(int m, int j) const { return Pr[std::size_t(m) * std::size_t(N) + std::size_t(j)]; }
};

// Real ball series: truncated product (degree < L) of (am, ar) and (bm, br).
void seriesProduct(const std::vector<Fx>& am, const std::vector<double>& ar, const std::vector<Fx>& bm,
                   const std::vector<double>& br, std::size_t L, std::vector<Fx>& cm, std::vector<double>& cr);

GalerkinMatrix buildGalerkin(const KoenigsData& K, int N, double r);

}  // namespace dynsyslab::core::quotient
