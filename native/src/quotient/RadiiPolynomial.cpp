// Newton-Kantorovich bounds of the quotient eigenvalue: see RadiiPolynomial.hpp. Port of the bounds stage of qc.py.
// A unique zero in the ball with an invertible DF there is an algebraically simple eigenvalue.
#include "RadiiPolynomial.hpp"

#include <dynsyslab/numerics/ParallelRows.hpp>

#include <algorithm>
#include <cmath>

namespace dynsyslab::core::quotient {
namespace {
using DMat = std::vector<double>;   // row-major (N+1) x (N+1)

constexpr double kAD = 0.5;         // factor of both branches of E
}  // namespace

RadiiResult radiiPolynomial(const GalerkinMatrix& G, const ApproximatePair& pair, int n) {
    const std::size_t N = std::size_t(G.N), S = N + 1, ni = std::size_t(n);
    const double ulp = ulpBound(), rf = G.r;
    const Fx kfx = pair.kappa;
    // DF_N as an interval matrix (mid Fx, radius double), including the border column of -v and the row e_n.
    std::vector<std::vector<Fx>> DFm(S, std::vector<Fx>(S, Fx(0)));
    DMat DFr(S * S, 0.0);
    for (std::size_t i = 0; i < N; ++i) {
        for (std::size_t k = 0; k < N; ++k) {
            DFm[i][k] = floorShift(G.Pm[i][k] + (i == k ? G.lamPow[k] : Fx(0)), 1) - (i == k ? kfx : Fx(0));
            DFr[i * S + k] = (G.radiusAt(int(i), int(k)) + (i == k ? G.lamPowRad[k] : 0.0)) * kAD * kInflate + ulp;
        }
        DFm[i][N] = -pair.v[i];
    }
    DFm[N][ni] = fxOne();
    // Residual F_N = (E_N - kappa) v (exact up to the radii) and the last component v_n - 1.
    std::vector<Fx> Fm(S, Fx(0));
    std::vector<double> absv(N), Fr(S, 0.0);
    for (std::size_t k = 0; k < N; ++k) absv[k] = fxAbs(pair.v[k]);
    for (std::size_t i = 0; i < N; ++i) {
        Fx s = 0; double rs = 0;
        for (std::size_t k = 0; k < N; ++k) { s += DFm[i][k] * pair.v[k]; rs += DFr[i * S + k] * absv[k]; }
        Fm[i] = floorShift(s, kShift);
        Fr[i] = (rs + double(N) * ulp) * kInflate;
    }
    Fm[N] = pair.v[ni] - fxOne();
    DMat Aab(S * S), rowSum(S, 0.0);
    for (std::size_t i = 0; i < S; ++i) for (std::size_t k = 0; k < S; ++k) { Aab[i * S + k] = fxAbs(pair.A[i][k]); rowSum[i] += Aab[i * S + k]; }
    // B = I - A DF (finite block) and A F.
    DMat Babs(S * S);
    numerics::parallelRows(S, [&](std::size_t i) {
        const auto& Ai = pair.A[i];
        for (std::size_t k = 0; k < S; ++k) {
            Fx s = 0;
            for (std::size_t l = 0; l < S; ++l) if (!Ai[l].is_zero() && !DFm[l][k].is_zero()) s += Ai[l] * DFm[l][k];
            const Fx b = (i == k ? fxOne() : Fx(0)) - floorShift(s, kShift);
            double rr = 0;
            for (std::size_t l = 0; l < S; ++l) rr += Aab[i * S + l] * DFr[l * S + k];
            rr = (rr + double(S) * ulp * (1 + rowSum[i])) * kInflate;
            Babs[i * S + k] = fxAbs(b) + rr;
        }
    });
    std::vector<double> AFabs(S);
    for (std::size_t i = 0; i < S; ++i) {
        Fx s = 0; double rr = 0;
        for (std::size_t l = 0; l < S; ++l) { s += pair.A[i][l] * Fm[l]; rr += Aab[i * S + l] * Fr[l]; }
        AFabs[i] = fxAbs(floorShift(s, kShift)) + (rr + double(S) * ulp * (1 + rowSum[i])) * kInflate;
    }
    // Norms with weights omega_i = r^i (i < N) and omega_N = W.
    std::vector<double> om(N);
    for (std::size_t i = 0; i < N; ++i) om[i] = std::pow(rf, double(i));
    const double kab = std::abs(fxToDouble(kfx));
    const double lN = std::abs(fxToDouble(G.lamPow[N])) + G.lamPowRad[N];
    if (!(kab > lN * kAD)) return {};
    const double Ainf = 1.0 / (kab - lN * kAD) * kInflate;
    const double nW = 1.0 * kAbsPad * kInflate;
    const int jmax = std::max(1, int(1 / std::log(1 / G.q)) + 1);
    double jq = 0;
    for (int j = 1; j <= jmax + 2; ++j) jq = std::max(jq, j * std::pow(G.q, j - 1));
    const double dE = kAD * (nW * G.tauK / rf * jq) * kInflate;
    RadiiResult best;
    double bestRatio = 0;
    for (int e = -2; e < 60; e += 2) {
        const double W = std::pow(10.0, e);
        double colAmax = 0, colBmax = 0;
        for (std::size_t j = 0; j <= N; ++j) {
            double a = W * Aab[N * S + j], b = W * Babs[N * S + j];
            for (std::size_t i = 0; i < N; ++i) { a += Aab[i * S + j] * om[i]; b += Babs[i * S + j] * om[i]; }
            const double wj = j < N ? om[j] : W;
            colAmax = std::max(colAmax, a / wj);
            double bj = b / wj;
            if (j < N) bj += Ainf * kAD * G.tailNorm[j] / om[j];
            colBmax = std::max(colBmax, bj);
        }
        const double nA = std::max(colAmax, Ainf) * kInflate;
        const double Z0 = (std::max(colBmax, kAD * nW * nA * std::pow(G.q, double(N))) + nA * dE) * kInflate;
        double Y = W * AFabs[N];
        for (std::size_t i = 0; i < N; ++i) Y += AFabs[i] * om[i];
        for (std::size_t j = 0; j < N; ++j) Y += Ainf * kAD * absv[j] * G.tailNorm[j];
        double tr = 0;
        for (std::size_t j = 0; j < N; ++j)
            tr += absv[j] * (nW * double(j) * std::pow(G.nK, double(j > 0 ? j - 1 : 0)) * G.tauK);
        Y = (Y + nA * kAD * tr) * kInflate;
        const double a2 = nA / W, b = Z0 - 1;
        if (b >= 0) continue;
        const double disc = b * b - 4 * a2 * Y;
        if (disc <= 0) continue;
        // The smaller root, in the form 2Y / (-b + sqrt(disc)) that does not cancel when Y is tiny.
        const double rho = 2 * Y / (-b + std::sqrt(disc)) * (1 + 1e-6);
        if (a2 * rho * rho + b * rho + Y >= 0) continue;
        if (!best.certified || rho / W < bestRatio) {
            bestRatio = rho / W;
            best = {true, kfx, rho / W, W, Y, Z0, nA};
        }
    }
    return best;
}

}  // namespace dynsyslab::core::quotient
