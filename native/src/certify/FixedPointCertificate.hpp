#pragma once
// The Newton-Kantorovich certificate of the Feigenbaum fixed point of the period-doubling operator, as templates on the
// midpoint type M of the interval arithmetic (DDInterval.hpp): double-double reproduces the original certificate, WideMid
// (WideMid.hpp, 256 bits) removes the 1e-27 rounding floor of its composition Phi(Phi(s^2 u)^2) (WideFixedPoint.hpp).
// Method: Lanford's computer-assisted proof of the Feigenbaum conjectures (Lanford 1982, Bull. Amer. Math. Soc. 6:427; Eckmann
// & Wittwer 1987, J. Stat. Phys. 46:455) in the weighted l1 space of BallSeries.hpp, in "radii polynomial" form (Yamamoto 1998,
// SIAM J. Numer. Anal. 35:2004; Day, Lessard & Mischaikow 2007, SIAM J. Numer. Anal. 45:1398): with an approximate inverse A of
// I - DPhi at an approximate fixed point phi, ||A (phi - Phi(phi))|| <= Y and ||I - A (I - DPhi)|| <= Z on the ball of radius
// r, Y + Z r < r, give exactly one fixed point in the ball. Intervals are Rump's midpoint-radius ones (Rump 1999, BIT 39:534).
#include "Certificates.hpp"

#include <dynsyslab/core/Progress.hpp>

#include <cmath>
#include <stdexcept>
#include <string>

namespace dynsyslab::core::certify::fixed_point_detail {

inline const Layout& single() { static const Layout l(0, 0, 0); return l; }
inline const Layout& dual() { static const Layout l(1, 0, 1); return l; }

template <class M> IntervalT<M> at(const BallT<M>& b, std::size_t i) { return i < b.a.size() ? b.a[i] : IntervalT<M>(0); }

template <class M> BallT<M> valueOf(const SetupT<M>& s, const BallT<M>& phi, PhiNorms* norms = nullptr) {
    ElementT<M> x(&single()); x.c[0] = phi;
    return phiMap(s.A, x, s.k, norms).c[0];
}
template <class M> BallT<M> directional(const SetupT<M>& s, const BallT<M>& phi, const BallT<M>& eta) {
    ElementT<M> x(&dual()); x.c[0] = phi; x.c[1] = eta;
    return phiMap(s.A, x, s.k).c[1];
}
template <class M> BallT<M> unit(std::size_t L, std::size_t k) { BallT<M> e(L); e.a[k] = IntervalT<M>(1); return e; }
template <class M> BallT<M> pointBall(const std::vector<M>& x) {
    BallT<M> b(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) b.a[i] = IntervalT<M>(x[i]);
    return b;
}

// ||M||: weighted l1 operator norm of a point matrix on the first L coefficients.
template <class M> double operatorNorm(const SetupT<M>& s, const Matrix& A, std::size_t L) {
    double best = 0;
    for (std::size_t j = 0; j < L; ++j) {
        double col = 0;
        for (std::size_t i = 0; i < L; ++i) col = addUp(col, mulUp(std::abs(A[i][j]), s.A.D.weight(i)));
        best = std::max(best, up(col / s.A.D.weightLow(j)));
    }
    return best;
}
template <class M> std::vector<IntervalT<M>> applyMatrix(const Matrix& A, const std::vector<IntervalT<M>>& v) {
    std::vector<IntervalT<M>> r(A.size(), IntervalT<M>(0));
    for (std::size_t i = 0; i < A.size(); ++i) for (std::size_t j = 0; j < v.size(); ++j) r[i] += IntervalT<M>(A[i][j]) * v[j];
    return r;
}
template <class M> double polyNorm(const SetupT<M>& s, const std::vector<IntervalT<M>>& v, std::size_t L) {
    double t = 0;
    for (std::size_t i = 0; i < L; ++i) t = addUp(t, mulUp(v[i].mag(), s.A.D.weight(i)));
    return t;
}
inline std::vector<double> solve(Matrix a, std::vector<double> b) {
    const std::size_t n = b.size();
    for (std::size_t i = 0; i < n; ++i) {
        std::size_t p = i;
        for (std::size_t k = i; k < n; ++k) if (std::abs(a[k][i]) > std::abs(a[p][i])) p = k;
        std::swap(a[i], a[p]); std::swap(b[i], b[p]);
        for (std::size_t k = i + 1; k < n; ++k) {
            const double f = a[k][i] / a[i][i];
            for (std::size_t j = i; j < n; ++j) a[k][j] -= f * a[i][j];
            b[k] -= f * b[i];
        }
    }
    for (std::size_t i = n; i-- > 0;) { for (std::size_t j = i + 1; j < n; ++j) b[i] -= a[i][j] * b[j]; b[i] /= a[i][i]; }
    return b;
}

}  // namespace dynsyslab::core::certify::fixed_point_detail

namespace dynsyslab::core::certify {

// DPhi at every phi of a ball (columns as balls, the bound on high modes); see Operator in Certificates.hpp.
template <class M> OperatorT<M> encloseDerivativeOf(const SetupT<M>& s, const BallT<M>& phiBall) {
    using namespace fixed_point_detail;
    OperatorT<M> B;
    for (std::size_t k = 0; k < s.L; ++k) {
        BallT<M> col = directional(s, phiBall, unit<M>(s.L, k));
        // The certificates read coefficients 0..L-1 only; any higher one goes into the error ball.
        for (std::size_t i = s.L; i < col.a.size(); ++i) col.err = addUp(col.err, mulUp(col.a[i].mag(), s.A.D.weight(i)));
        if (col.a.size() > s.L) col.a.resize(s.L);
        B.column.push_back(std::move(col));
    }
    PhiNorms n;
    (void)valueOf(s, phiBall, &n);
    // derivativeBound(.., L) bounds ||DPhi w^L|| / rho^L. Its factors (|1 - c| / rho)^k, (inner / rho)^k and (h / rho)^k
    // decrease in k when those ratios are at most 1, and then the bound at k = L is the sup over all k >= L.
    if (!(std::abs(1 - s.k.c) <= s.A.D.rho && n.inner <= s.A.D.rho && n.h <= s.A.D.rho))
        throw std::runtime_error("certified derivative: the high-mode bound at k = L does not cover k > L");
    B.tail = derivativeBound(n, s.k, s.A.D.rho, int(s.L));
    B.mid.assign(s.L, std::vector<double>(s.L, 0.0));
    for (std::size_t i = 0; i < s.L; ++i) for (std::size_t j = 0; j < s.L; ++j) B.mid[i][j] = at(B.column[j], i).mid();
    return B;
}

// The check of the radii polynomial at the point phi, with Minv an approximate inverse of I - DPhi(phi) (never trusted: it
// enters only through Y and Z). On success the ball of radius `radius` about phi holds exactly one fixed point of Phi.
template <class M> FixedPointT<M> certifyFixedPointWithInverse(const SetupT<M>& s, const std::vector<M>& phi, const Matrix& Minv) {
    using namespace fixed_point_detail;
    using Iv = IntervalT<M>;
    const BallT<M> center = pointBall(phi);
    const double normA = std::max(operatorNorm(s, Minv, s.L), 1.0);
    const BallT<M> f = s.A.D.sub(center, valueOf(s, center));
    if (f.a.size() > s.L) throw std::logic_error("certified fixed point: the residual has coefficients beyond L");
    std::vector<Iv> fp(s.L); for (std::size_t i = 0; i < s.L; ++i) fp[i] = at(f, i);
    const double Y = addUp(polyNorm(s, applyMatrix<M>(Minv, fp), s.L), mulUp(normA, f.err));
    double r = std::max(1e-300, 4 * Y);
    for (int attempt = 0; attempt < 6; ++attempt) {
        BallT<M> ball = center; ball.err = r;
        const OperatorT<M> B = encloseDerivativeOf(s, ball);
        double Z = mulUp(normA, B.tail);
        double worst = 0, worstErr = 0; std::size_t worstK = 0;
        for (std::size_t kk = 0; kk < s.L; ++kk) {
            std::vector<Iv> v(s.L);
            for (std::size_t i = 0; i < s.L; ++i) v[i] = Iv(double(i == kk)) - at(B.column[kk], i);
            auto y = applyMatrix<M>(Minv, v);
            for (std::size_t i = 0; i < s.L; ++i) y[i] = Iv(double(i == kk)) - y[i];
            const double col = addUp(polyNorm(s, y, s.L), mulUp(normA, B.column[kk].err));
            const double zk = up(col / s.A.D.weightLow(kk));
            if (zk > worst) { worst = zk; worstK = kk; worstErr = mulUp(normA, B.column[kk].err) / s.A.D.weightLow(kk); }
            Z = std::max(Z, zk);
        }
        if (Z < 1 && addUp(Y, mulUp(Z, r)) < r) { BallT<M> out = center; out.err = r; return {out, r, Y, Z}; }
        if (!(Z < 1)) throw std::runtime_error("certified fixed point: no contraction (Z = " + std::to_string(Z) + "; ||A|| " + std::to_string(normA) +
                                                ", tail part " + std::to_string(mulUp(normA, B.tail)) + ", worst column " + std::to_string(worstK) +
                                                " " + std::to_string(worst) + " of which ball error " + std::to_string(worstErr) + ")");
        r = up(2 * Y / (1 - Z));
    }
    throw std::runtime_error("certified fixed point: radius not found");
}

// Newton refinement of phi in M arithmetic, then the check above. everyStep: re-enclose DPhi at each step (the original
// behaviour, derivative and inverse in doubles); otherwise `inverse` (an approximate inverse of I - DPhi near the start, in
// doubles) is reused, which is enough because every step gains the accuracy of the doubles, and costs one evaluation of Phi
// per step instead of L.
template <class M> FixedPointT<M> certifyFixedPointOf(const SetupT<M>& s, std::vector<M> phi, int newtonSteps, bool everyStep = true,
                                                      const Matrix& inverse = {}) {
    using namespace fixed_point_detail;
    using Tr = MidTraits<M>;
    phi.resize(s.L, M(0));
    Matrix Minv = inverse;
    for (int it = 0; it < newtonSteps; ++it) {
        ProgressSink::get().pollOrThrow("fixed_point_newton", std::size_t(it), std::size_t(newtonSteps - it), it, std::size_t(newtonSteps));
        const BallT<M> f = valueOf(s, pointBall(phi));
        if (everyStep) {
            const OperatorT<M> B = encloseDerivativeOf(s, pointBall(phi));
            Matrix J(s.L, std::vector<double>(s.L));
            std::vector<double> rhs(s.L);
            for (std::size_t i = 0; i < s.L; ++i) { for (std::size_t j = 0; j < s.L; ++j) J[i][j] = (i == j) - B.mid[i][j]; rhs[i] = Tr::approx(phi[i] - at(f, i).m); }
            const auto d = solve(J, rhs);
            for (std::size_t i = 0; i < s.L; ++i) phi[i] = phi[i] - M(d[i]);
        } else {
            std::vector<M> res(s.L);
            for (std::size_t i = 0; i < s.L; ++i) res[i] = phi[i] - at(f, i).m;
            for (std::size_t i = 0; i < s.L; ++i) { M d(0); for (std::size_t j = 0; j < s.L; ++j) d += M(Minv[i][j]) * res[j]; phi[i] = phi[i] - d; }
        }
    }
    if (everyStep) {
        const OperatorT<M> B0 = encloseDerivativeOf(s, pointBall(phi));
        Matrix J(s.L, std::vector<double>(s.L));
        for (std::size_t i = 0; i < s.L; ++i) for (std::size_t j = 0; j < s.L; ++j) J[i][j] = (i == j) - B0.mid[i][j];
        Minv = inverseOf(J);
    }
    return certifyFixedPointWithInverse(s, phi, Minv);
}

}  // namespace dynsyslab::core::certify
