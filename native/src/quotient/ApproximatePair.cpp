// Approximate eigenpair and inverse in 80-digit floating point: see ApproximatePair.hpp. Port of the "approximate
// eigenpair" stage of qc.py (which used 72-digit Decimal).
#include "ApproximatePair.hpp"

#include <dynsyslab/numerics/ParallelRows.hpp>

#include <boost/multiprecision/cpp_bin_float.hpp>

#include <algorithm>
#include <stdexcept>

namespace dynsyslab::core::quotient {
namespace {
using Approx = bmp::number<bmp::cpp_bin_float<80, bmp::digit_base_10>>;
using Row = std::vector<Approx>;

Approx toApprox(const Fx& x) { return ldexp(Approx(x.convert_to<bmp::cpp_int>()), -int(kShift)); }
Fx toFx(const Approx& a) { return Fx(ldexp(a, int(kShift)).convert_to<bmp::cpp_int>()); }

// Gauss-Jordan inverse of an S x S matrix with partial pivoting.
std::vector<Row> invert(const std::vector<Row>& M) {
    const std::size_t S = M.size();
    std::vector<Row> aug(S, Row(2 * S, Approx(0)));
    for (std::size_t i = 0; i < S; ++i) { for (std::size_t k = 0; k < S; ++k) aug[i][k] = M[i][k]; aug[i][S + i] = 1; }
    for (std::size_t c = 0; c < S; ++c) {
        std::size_t p = c;
        for (std::size_t i = c + 1; i < S; ++i) if (abs(aug[i][c]) > abs(aug[p][c])) p = i;
        std::swap(aug[c], aug[p]);
        const Approx pv = aug[c][c];
        for (std::size_t k = c; k < 2 * S; ++k) aug[c][k] /= pv;
        numerics::parallelRows(S, [&](std::size_t i) {
            if (i == c || aug[i][c].is_zero()) return;
            const Approx f = aug[i][c];
            for (std::size_t k = c; k < 2 * S; ++k) if (!aug[c][k].is_zero()) aug[i][k] -= f * aug[c][k];
        });
    }
    std::vector<Row> inv(S, Row(S));
    for (std::size_t i = 0; i < S; ++i) for (std::size_t k = 0; k < S; ++k) inv[i][k] = aug[i][S + k];
    return inv;
}
// Solve M x = b by Gaussian elimination with partial pivoting.
Row solve(std::vector<Row> M, Row b) {
    const std::size_t S = M.size();
    for (std::size_t c = 0; c < S; ++c) {
        std::size_t p = c;
        for (std::size_t i = c + 1; i < S; ++i) if (abs(M[i][c]) > abs(M[p][c])) p = i;
        std::swap(M[c], M[p]); std::swap(b[c], b[p]);
        numerics::parallelRows(S - c - 1, [&](std::size_t below) {
            const std::size_t i = c + 1 + below;
            if (M[i][c].is_zero()) return;
            const Approx f = M[i][c] / M[c][c];
            for (std::size_t k = c; k < S; ++k) M[i][k] -= f * M[c][k];
            b[i] -= f * b[c];
        });
    }
    Row x(S);
    for (std::size_t i = S; i-- > 0;) {
        Approx s = b[i];
        for (std::size_t k = i + 1; k < S; ++k) s -= M[i][k] * x[k];
        x[i] = s / M[i][i];
    }
    return x;
}
}  // namespace

ApproximatePair approximatePair(const GalerkinMatrix& G, int n, const std::string& seedKappa) {
    const std::size_t N = std::size_t(G.N), S = N + 1, ni = std::size_t(n);
    std::vector<Row> E(N, Row(N));
    for (std::size_t m = 0; m < N; ++m)
        for (std::size_t j = 0; j < N; ++j)
            E[m][j] = ((m == j ? toApprox(G.lamPow[j]) : Approx(0)) + toApprox(G.Pm[m][j])) / 2;
    Approx kap = seedKappa.empty() ? toApprox(G.lamPow[ni]) / 2 + toApprox(G.Pm[ni][ni]) : Approx(seedKappa);
    auto shifted = [&](const Approx& shift) {
        std::vector<Row> M = E;
        for (std::size_t i = 0; i < N; ++i) M[i][i] -= shift;
        return M;
    };
    Row rhs(N, Approx(0)); rhs[ni] = 1;
    Row w = solve(shifted(kap * (1 + Approx("1e-30"))), rhs);
    Row v(N);
    for (std::size_t i = 0; i < N; ++i) v[i] = w[i] / w[ni];
    auto bordered = [&]() {
        std::vector<Row> M(S, Row(S, Approx(0)));
        for (std::size_t i = 0; i < N; ++i) { for (std::size_t k = 0; k < N; ++k) M[i][k] = E[i][k]; M[i][i] -= kap; M[i][N] = -v[i]; }
        M[N][ni] = 1;
        return invert(M);
    };
    std::vector<Row> Ad = bordered();
    double last = 0;
    for (int it = 0; it < 8; ++it) {
        Row F(S);
        for (std::size_t i = 0; i < N; ++i) { Approx s = 0; for (std::size_t k = 0; k < N; ++k) s += E[i][k] * v[k]; F[i] = s - kap * v[i]; }
        F[N] = v[ni] - 1;
        Row dx(S);
        for (std::size_t i = 0; i < S; ++i) { Approx s = 0; for (std::size_t k = 0; k < S; ++k) s += Ad[i][k] * F[k]; dx[i] = s; }
        for (std::size_t i = 0; i < N; ++i) v[i] -= dx[i];
        kap -= dx[N];
        last = std::abs(double(dx[N]));
        if (it == 3) Ad = bordered();   // the first-order guess can be off by d_n: rebuild the inverse at the improved point
    }
    ApproximatePair out;
    out.A.assign(S, std::vector<Fx>(S));
    for (std::size_t i = 0; i < S; ++i) for (std::size_t k = 0; k < S; ++k) out.A[i][k] = toFx(Ad[i][k]);
    out.v.resize(N);
    for (std::size_t i = 0; i < N; ++i) out.v[i] = toFx(v[i]);
    out.kappa = toFx(kap);
    out.newtonStep = last;
    return out;
}

}  // namespace dynsyslab::core::quotient
