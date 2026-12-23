// The certified spectral count of an enclosed compact operator (core/connection/SpectralCount.hpp; method and references
// in core/connection/PlanarSpectrum.hpp).
#include <dynsyslab/core/connection/BiBall.hpp>
#include <dynsyslab/core/connection/SpectralCount.hpp>

#include <Eigen/Dense>

#include <algorithm>
#include <chrono>
#include <cmath>

namespace dynsyslab::core::connection {
namespace {
using numerics::roundDown;
using numerics::roundUp;
double up(double x) { return roundUp(x); }
double addUp(double a, double b) { return roundUp(a + b); }
double mulUp(double a, double b) { return roundUp(a * b); }
using Mat = Eigen::MatrixXd;

double colNorm1(const Mat& M) {
    double n = 0;
    for (Eigen::Index k = 0; k < M.cols(); ++k) {
        double c = 0;
        for (Eigen::Index l = 0; l < M.rows(); ++l) c = addUp(c, std::abs(M(l, k)));
        n = std::max(n, c);
    }
    return n;
}
double l1(const Eigen::VectorXd& v) { double s = 0; for (Eigen::Index k = 0; k < v.size(); ++k) s = addUp(s, std::abs(v[k])); return s; }

// One column of K = T^(-1) L T from L T e_j = y + (ball of radius ey): the entries z = P y and the slack S that may sit
// in any entry (rounding of P y, T^(-1) - P, and T^(-1) applied to the ball).
struct Column {
    Eigen::VectorXd z;
    double slack{0};
};
Column columnOf(const Mat& P, const Eigen::VectorXd& y, double ey, double normP, double deltaP, double normTi) {
    Column c;
    c.z = P * y;
    const double n = double(y.size());
    const double yn = l1(y);
    c.slack = mulUp(mulUp(up((n + 3) * kRound), normP), yn);
    c.slack = addUp(c.slack, mulUp(deltaP, yn));
    c.slack = addUp(c.slack, mulUp(normTi, ey));
    return c;
}
}  // namespace

SpectrumCertificate countSpectrum(const OperatorEnclosure& L, double threshold, double rho, double tau, int power) {
    const auto start = std::chrono::steady_clock::now();
    SpectrumCertificate out;
    out.rho = rho;
    out.power = power;
    const int n = L.n;
    const Mat C = Eigen::Map<const Mat>(L.centre.data(), n, n);
    const std::vector<double>& eps = L.eps;
    const double normL = L.norm;
    const Eigen::VectorXd tY = Eigen::Map<const Eigen::VectorXd>(L.tail.data(), n);
    const double tE = L.tailErr;
    const double normC = colNorm1(C);
    // L applied to (y + ball ey), y of degree <= N: C y, the ball through eps and ||L||, float rounding of C y.
    const auto step = [&](Eigen::VectorXd& y, double& ey) {
        double e = mulUp(normL, ey);
        for (Eigen::Index k = 0; k < n; ++k) e = addUp(e, mulUp(std::abs(y[k]), eps[std::size_t(k)]));
        e = addUp(e, mulUp(mulUp(up((n + 3) * kRound), normC), l1(y)));
        y = C * y;
        ey = e;
    };
    // the basis: dominant float eigenvectors, then monomials (pivots of a partial-pivoting elimination left out)
    Eigen::EigenSolver<Mat> es(C);
    std::vector<Eigen::VectorXd> V;
    std::vector<bool> isUnstable;
    std::vector<double> stableModuli;
    for (Eigen::Index k = 0; k < n; ++k) {
        const auto mu = es.eigenvalues()[k];
        if (std::abs(mu) <= tau) { stableModuli.push_back(std::abs(mu)); continue; }
        if (std::abs(mu) <= threshold) stableModuli.push_back(std::abs(mu));
        const bool real = std::abs(mu.imag()) <= 1e-12 * (1 + std::abs(mu));
        Eigen::VectorXd v = (real || mu.imag() > 0) ? Eigen::VectorXd(es.eigenvectors().col(k).real()) : Eigen::VectorXd(es.eigenvectors().col(k).imag());
        v /= v.lpNorm<1>();
        V.push_back(v);
        isUnstable.push_back(std::abs(mu) > threshold);
    }
    std::sort(stableModuli.rbegin(), stableModuli.rend());
    out.stableModuli.assign(stableModuli.begin(), stableModuli.begin() + std::min<std::ptrdiff_t>(8, std::ptrdiff_t(stableModuli.size())));
    const int r = int(V.size());
    Mat Vm(n, r);
    for (int i = 0; i < r; ++i) Vm.col(i) = V[std::size_t(i)];
    std::vector<int> pivot;
    {
        Mat W = Vm;
        std::vector<bool> used(std::size_t(n), false);
        for (int i = 0; i < r; ++i) {
            Eigen::Index best = -1;
            double big = 0;
            for (Eigen::Index l = 0; l < n; ++l) if (!used[std::size_t(l)] && std::abs(W(l, i)) > big) { big = std::abs(W(l, i)); best = l; }
            if (best < 0) { out.note = "degenerate eigenvectors"; return out; }
            used[std::size_t(best)] = true;
            pivot.push_back(int(best));
            for (int c = i + 1; c < r; ++c) W.col(c) -= (W(best, c) / W(best, i)) * W.col(i);
        }
    }
    // The other basis vectors are monomials with their dominant part removed, (I - Pi) e_j, Pi = V (Z^T V)^(-1) Z^T the
    // float spectral projection onto span V (Z the matching left eigenvectors), so that the coupling blocks B and C of
    // K = T^(-1) L T are of the size of the enclosure errors.
    Mat Zm(n, r);
    {
        Eigen::EigenSolver<Mat> left(Mat(C.transpose()));
        int col = 0;
        for (Eigen::Index k = 0; k < n; ++k) {
            const auto mu = es.eigenvalues()[k];
            if (std::abs(mu) <= tau) continue;
            Eigen::Index best = 0;
            for (Eigen::Index l = 1; l < n; ++l)
                if (std::abs(left.eigenvalues()[l] - mu) < std::abs(left.eigenvalues()[best] - mu)) best = l;
            const bool real = std::abs(mu.imag()) <= 1e-12 * (1 + std::abs(mu));
            Zm.col(col++) = (real || mu.imag() > 0) ? Eigen::VectorXd(left.eigenvectors().col(best).real()) : Eigen::VectorXd(left.eigenvectors().col(best).imag());
        }
    }
    const Mat G = (Zm.transpose() * Vm).inverse() * Zm.transpose();
    Mat T = Mat::Identity(n, n) - Vm * G;
    for (int i = 0; i < r; ++i) T.col(pivot[std::size_t(i)]) = Vm.col(i);
    {
        // Real Schur form of the float stable block: T_S <- T_S U with D_f = U S U^T, so that D is quasi-triangular and
        // the diagonal weights can make its off-diagonal part small (Golub & Van Loan, Matrix Computations, 7.4).
        std::vector<Eigen::Index> S;
        for (Eigen::Index j = 0; j < n; ++j) {
            bool u = false;
            for (int i = 0; i < r; ++i) u = u || (isUnstable[std::size_t(i)] && pivot[std::size_t(i)] == int(j));
            if (!u) S.push_back(j);
        }
        const Mat Pf = T.inverse();
        const Mat Kf = Pf * (C * T);
        Mat Df(Eigen::Index(S.size()), Eigen::Index(S.size()));
        for (std::size_t a = 0; a < S.size(); ++a)
            for (std::size_t b = 0; b < S.size(); ++b) Df(Eigen::Index(a), Eigen::Index(b)) = Kf(S[a], S[b]);
        const Eigen::RealSchur<Mat> schur(Df);
        const Mat U = schur.matrixU();
        Mat TS(n, Eigen::Index(S.size()));
        for (std::size_t a = 0; a < S.size(); ++a) TS.col(Eigen::Index(a)) = T.col(S[a]);
        TS = TS * U;
        for (std::size_t a = 0; a < S.size(); ++a) T.col(S[a]) = TS.col(Eigen::Index(a));
    }
    const Mat P = T.inverse();
    out.normP = colNorm1(P);
    out.normQ = colNorm1(T);
    const Mat E = Mat::Identity(n, n) - P * T;
    out.eta = addUp(colNorm1(E), mulUp(mulUp(up((n + 3) * kRound), out.normP), out.normQ));
    if (!(out.eta < 0.5)) { out.note = "basis too ill-conditioned (eta = " + std::to_string(out.eta) + ")"; return out; }
    const double deltaP = up(mulUp(out.normP, out.eta) / roundDown(1 - out.eta));
    const double normTi = std::max(1.0, addUp(out.normP, deltaP));
    std::vector<Column> cols;
    for (Eigen::Index j = 0; j < n; ++j) {
        Eigen::VectorXd y = T.col(j);
        double ey = 0;
        for (int p = 0; p < power; ++p) step(y, ey);
        cols.push_back(columnOf(P, y, ey, out.normP, deltaP, normTi));
    }
    {
        Eigen::VectorXd y = tY;
        double ey = tE;
        for (int p = 1; p < power; ++p) step(y, ey);
        cols.push_back(columnOf(P, y, ey, out.normP, deltaP, normTi));
        out.tailNorm = addUp(l1(cols.back().z), cols.back().slack);
    }
    std::vector<int> unstable;
    for (int i = 0; i < r; ++i) if (isUnstable[std::size_t(i)]) unstable.push_back(pivot[std::size_t(i)]);
    const auto inJ = [&](Eigen::Index i) { return std::find(unstable.begin(), unstable.end(), int(i)) != unstable.end(); };
    double rhoM = 1;
    for (int p = 0; p < power; ++p) rhoM *= rho;
    rhoM = roundDown(rhoM);
    // Diagonal scaling K -> W K W^(-1), W = diag(w) with max w = 1 (the tail coordinates and the slack, which may sit in
    // any coordinate, carry weight 1). On the stable block, w is the eigenvector of the monotone homogeneous map
    // v_j -> sum_i v_i |K_ij| + max(v) S_j (nonlinear Perron-Frobenius; the scaled column masses then all equal its
    // eigenvalue). Each unstable eigenvector column gets the weight that puts its own stable mass at rho^m / 2.
    const std::size_t nc = cols.size();   // n finite columns and the tail
    const auto stableCol = [&](std::size_t j) { return j + 1 == nc || !inJ(Eigen::Index(j)); };
    std::vector<double> w(nc, 1.0);
    {
        std::vector<double> v(nc, 1.0);
        for (int it = 0; it < 400; ++it) {
            std::vector<double> nv(nc, 0.0);
            double big = 0;
            for (std::size_t j = 0; j + 1 < nc; ++j) {
                if (!stableCol(j)) continue;
                double acc = cols[j].slack;
                for (Eigen::Index i = 0; i < n; ++i) if (!inJ(i)) acc += v[std::size_t(i)] * std::abs(cols[j].z[i]);
                nv[j] = acc;
                big = std::max(big, acc);
            }
            if (!(big > 0)) break;
            for (std::size_t j = 0; j + 1 < nc; ++j) v[j] = std::max(nv[j] / big, 1e-8);
        }
        for (std::size_t j = 0; j + 1 < nc; ++j) w[j] = stableCol(j) ? std::min(1.0, v[j]) : 1.0;
        w[nc - 1] = 1.0;
        for (std::size_t j = 0; j + 1 < nc; ++j) {
            if (stableCol(j)) continue;
            double m = cols[j].slack;
            for (Eigen::Index i = 0; i < n; ++i) if (!inJ(i)) m += w[std::size_t(i)] * std::abs(cols[j].z[i]);
            w[j] = std::clamp(m / (0.5 * rhoM), 1e-12, 1.0);
        }
    }
    // Schur-complement count. In the weighted norm K = [[A, B], [C, D]] (U = the unstable eigenvector coordinates, S = the
    // rest with the tail). With ||D|| <= a < rho, z (|z| >= rho) is in the spectrum iff A - z + B (z - D)^(-1) C is
    // singular, and ||B (z - D)^(-1) C|| <= ||B|| ||C|| / (|z| - a). Writing A = diag(z_ii) + dA, every such z lies in a
    // disc |z - z_ii| <= ||dA|| + ||B|| ||C|| / (rho - a); the homotopy (B, C) -> t (B, C), t in [0, 1], keeps the count
    // in each disc when the discs are disjoint and outside D(0, rho), and at t = 0 it is one per disc.
    double a2 = 0, Bn = 0, Cn = 0, dA = 0;
    std::size_t worst = 0;
    for (std::size_t j = 0; j < nc; ++j) {
        double mS = cols[j].slack, mU = cols[j].slack;
        for (Eigen::Index i = 0; i < n; ++i) {
            if (inJ(i)) { if (Eigen::Index(j) != i) mU = addUp(mU, std::abs(cols[j].z[i])); }
            else mS = addUp(mS, mulUp(w[std::size_t(i)], std::abs(cols[j].z[i])));
        }
        if (stableCol(j)) {
            const double x = up(mS / roundDown(w[j]));
            if (x > a2) { a2 = x; worst = j; }
            Bn = std::max(Bn, up(mU / roundDown(w[j])));
        } else {
            Cn = std::max(Cn, mS);   // unstable coordinates carry weight 1
            dA = std::max(dA, mU);
        }
    }
    out.worstColumn = a2;
    out.note = "||D|| " + std::to_string(a2) + " (column " + std::to_string(worst) + (worst + 1 == nc ? ", tail" : "") + ", slack " +
               std::to_string(cols[worst].slack) + ", weight " + std::to_string(w[worst]) + ") ||B|| " +
               std::to_string(Bn) + " ||C|| " + std::to_string(Cn) + " ||dA|| " + std::to_string(dA) + "; ";
    if (!(a2 < rhoM)) { out.note += "stable block norm >= rho^m"; return out; }
    // Every eigenvalue z with |z| >= rho^m lies within R = ||dA|| + beta / (rho^m - a) of some centre c_i (beta = ||B|| ||C||).
    // Sharper, per disc: if z is nearest to c_i at distance d <= R, then |z| >= |c_i| - d and
    // d <= ||dA|| + beta / (|c_i| - d - a), so d <= r_small or d >= r_large, the roots of
    // r^2 - (q + ||dA||) r + ||dA|| q + beta = 0, q = |c_i| - a. With R < r_large, d <= r_small. The bound only shrinks
    // along the homotopy t (B, C, dA), so each disjoint disc D(c_i, r_small) keeps exactly one eigenvalue.
    const double beta = mulUp(Bn, Cn);
    const double R = addUp(dA, up(beta / roundDown(rhoM - a2)));
    out.globalRadius = R;
    bool ok = true;
    for (int i : unstable) {
        const double c = cols[std::size_t(i)].z[i];
        const double q = roundDown(std::abs(c) - a2);
        const double disc = roundDown((q - dA) * (q - dA) - 4 * beta);
        double rs = R, rl = 0;
        if (q > dA && disc > 0) {
            const double sq = std::sqrt(disc);
            rs = up(0.5 * (q + dA - sq) * (1 + 1e-12)) + 1e-300;
            rl = roundDown(0.5 * (q + dA + sq) * (1 - 1e-12));
        }
        if (!(R < rl)) ok = false;
        out.centre.push_back(c);
        out.radius.push_back(std::min(rs, R));
    }
    for (std::size_t p = 0; p < out.centre.size(); ++p) {
        if (!(std::abs(out.centre[p]) - out.radius[p] > rhoM)) ok = false;
        for (std::size_t q = p + 1; q < out.centre.size(); ++q)
            if (!(std::abs(out.centre[p] - out.centre[q]) > addUp(out.radius[p], out.radius[q]))) ok = false;
    }
    out.proved = ok;
    if (!ok) out.note += "unstable discs overlap each other or the stable disc";
    out.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    return out;
}

}  // namespace dynsyslab::core::connection
