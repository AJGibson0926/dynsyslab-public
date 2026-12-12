// Radii-polynomial proof of the first flip of the driven pendulum over a damping interval (HillFlip.hpp). The bounds:
//   Y0 >= sup_beta ||A F(xbar(beta), beta)||, by Taylor's theorem in beta to second order about beta0;
//   Z(r) >= sup ||I - A DF(x, beta)|| over the ball, split as
//     ||I - A_N Adag_N||                            (Z0: the finite part, in interval arithmetic)
//   + ||A (N_p - pi N_p pi)||                        (truncation: tail rows by 1/|L|, tail columns exactly per column)
//   + ||A|| a (eps_cos, eps_sin u)                   (the Fourier models' error balls)
//   + ||A|| Lip(r + w ||x1||)                        (Banach-algebra bounds on cos and sin: FourierModel.hpp)
//   + w ||A diag(i f)||                              (the damping's effect on the linear part)
// with N the multiplication part of DF, N_p its polynomial part and pi the projection on the finite modes.
#include <dynsyslab/core/HillFlip.hpp>
#include "HillFlipDetail.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using numerics::CInterval;
using numerics::FourierModel;
using numerics::Interval;
using numerics::addUp;
using numerics::mulUp;
using C = std::complex<double>;

struct Space {
    hill::Layout L;
    double rho;
    std::vector<double> wUp, wLo;   // rho^{|j|}, by |j|
    Space(int N, double r, int maxIndex) : L(N), rho(r) {
        Interval w(1);
        for (int j = 0; j <= maxIndex; ++j) { wUp.push_back(w.hi); wLo.push_back(w.lo); w = w * Interval(r); }
    }
    [[nodiscard]] int block(std::size_t r) const { return r < std::size_t(L.nTheta) ? 0 : r + 1 < L.size ? 1 : 2; }
    [[nodiscard]] int index(std::size_t r) const { return block(r) == 0 ? 2 * (int(r) - L.N) : block(r) == 1 ? L.uIndex(int(r) - L.nTheta) : 0; }
    [[nodiscard]] double up(std::size_t r) const { return block(r) == 2 ? 1.0 : wUp[std::size_t(std::abs(index(r)))]; }
    [[nodiscard]] double lo(std::size_t r) const { return block(r) == 2 ? 1.0 : wLo[std::size_t(std::abs(index(r)))]; }
    [[nodiscard]] CInterval lin(int j, Interval beta) const {
        const Interval f = Interval(double(j)) / Interval(2);
        return {-(f * f), beta * f};
    }
};

using Matrix = std::vector<CInterval>;   // row-major d x d

std::vector<CInterval> applyMatrix(const Matrix& m, const std::vector<CInterval>& v) {
    const std::size_t d = v.size();
    std::vector<CInterval> out(d);
    for (std::size_t r = 0; r < d; ++r) {
        CInterval s;
        for (std::size_t c = 0; c < d; ++c) s += m[r * d + c] * v[c];
        out[r] = s;
    }
    return out;
}

std::array<double, 3> blockNorms(const Space& sp, const std::vector<CInterval>& v) {
    std::array<double, 3> n{0, 0, 0};
    for (std::size_t r = 0; r < v.size(); ++r) n[std::size_t(sp.block(r))] = addUp(n[std::size_t(sp.block(r))], mulUp(v[r].magUpper(), sp.up(r)));
    return n;
}

// Operator norm X -> X (max over output blocks of the sum over input blocks of the weighted column norms).
double opNorm(const Space& sp, const Matrix& m) {
    const std::size_t d = sp.L.size;
    double blocks[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    for (std::size_t c = 0; c < d; ++c) {
        double col[3] = {0, 0, 0};
        for (std::size_t r = 0; r < d; ++r) col[sp.block(r)] = addUp(col[sp.block(r)], mulUp(m[r * d + c].magUpper(), sp.up(r)));
        for (int i = 0; i < 3; ++i) blocks[i][sp.block(c)] = std::max(blocks[i][sp.block(c)], numerics::roundUp(col[i] / sp.lo(c)));
    }
    double out = 0;
    for (int i = 0; i < 3; ++i) out = std::max(out, addUp(addUp(blocks[i][0], blocks[i][1]), blocks[i][2]));
    return out;
}

FourierModel model(double rho, const std::vector<C>& coef, int first, int degree) {
    FourierModel m(rho, degree);
    for (std::size_t i = 0; i < coef.size(); ++i) m[first + 2 * int(i)] = CInterval(Interval(coef[i].real()), Interval(coef[i].imag()));
    return m;
}

FourierModel linear(const Space& sp, const FourierModel& f, Interval beta) {   // L f, coefficientwise
    FourierModel out = f;
    for (int j = -f.degree; j <= f.degree; ++j) out[j] = sp.lin(j, beta) * f.at(j);
    out.error = std::numeric_limits<double>::infinity();   // L is unbounded: only finite models (error 0) are allowed
    if (f.error == 0) out.error = 0;
    return out;
}
FourierModel timesIf(const FourierModel& f, double factor) {   // factor * i f * coefficient, f = j / 2
    FourierModel out = f;
    for (int j = -f.degree; j <= f.degree; ++j) out[j] = CInterval(Interval(0), Interval(factor) * Interval(double(j)) / Interval(2)) * f.at(j);
    return out;
}

// ||A v|| for v = (theta model, u model, scalar): finite modes through A_N, tail modes through 1/L, error balls through ||A||.
double normA(const Space& sp, const Matrix& A, double normAop, double tailInv, const FourierModel& v1, const FourierModel& v2,
             const CInterval& v3, Interval beta) {
    const std::size_t d = sp.L.size;
    std::vector<CInterval> fin(d);
    for (int n = -sp.L.N; n <= sp.L.N; ++n) fin[sp.L.theta(n)] = v1.at(2 * n);
    for (int k = 0; k < sp.L.nU; ++k) fin[sp.L.u(k)] = v2.at(sp.L.uIndex(k));
    fin[d - 1] = v3;
    auto n = blockNorms(sp, applyMatrix(A, fin));
    auto tail = [&](const FourierModel& v, int from, std::size_t b) {
        for (int j = from; j <= v.degree; ++j)
            for (const int s : {j, -j}) {
                const CInterval q = v.at(s) / sp.lin(s, beta);
                n[b] = addUp(n[b], mulUp(q.magUpper(), sp.wUp[std::size_t(j)]));
            }
    };
    tail(v1, 2 * sp.L.N + 1, 0);
    tail(v2, 2 * sp.L.N + 2, 1);
    (void)tailInv;
    const double err = mulUp(normAop, std::max(v1.error, v2.error));
    return addUp(std::max({n[0], n[1], n[2]}), err);
}

}  // namespace

HillFlipCertificate certifyHillFlipBox(const HillFlipSettings& s, Interval beta, const HillFlipPoint& x0,
                                       const HillFlipPoint& x1, double minimumRadius) {
    const auto started = std::chrono::steady_clock::now();
    HillFlipCertificate cert;
    cert.betaLow = beta.lo;
    cert.betaHigh = beta.hi;
    cert.beta0 = beta.mid();
    cert.amplitude0 = x0.amplitude;
    cert.slope = x1.amplitude;
    auto finish = [&](const char* why) {
        cert.failure = why;
        cert.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
        return cert;
    };
    try {
        const int N = s.harmonics, Ds = s.modelDegree > 0 ? s.modelDegree : 6 * N + 8;
        const double b0 = cert.beta0, w = numerics::roundUp(std::max(beta.hi - b0, b0 - beta.lo));
        const Interval B0(b0);
        const Space sp(N, s.rho, 2 * Ds + 8 * N + 16);
        const std::size_t d = sp.L.size;
        const Interval a(s.a), kappa(s.kappa);
        const std::vector<C>& refv = x0.reference.empty() ? x0.u : x0.reference;
        // Models of the centre and the tangent.
        const FourierModel th = model(s.rho, x0.theta, -2 * N, 2 * N), uu = model(s.rho, x0.u, -2 * N - 1, 2 * N + 1);
        const FourierModel th1 = model(s.rho, x1.theta, -2 * N, 2 * N), uu1 = model(s.rho, x1.u, -2 * N - 1, 2 * N + 1);
        FourierModel sn, cs;
        numerics::sinCos(th, Ds, s.expTerms, sn, cs);
        const FourierModel su = numerics::multiply(sn, uu, Ds + 2 * N + 1), cu = numerics::multiply(cs, uu, Ds + 2 * N + 1);
        auto ell = [&](const FourierModel& u) {
            CInterval e;
            for (int k = 0; k < sp.L.nU; ++k) e += numerics::conj(CInterval(Interval(refv[std::size_t(k)].real()), Interval(refv[std::size_t(k)].imag()))) * u.at(sp.L.uIndex(k));
            return e;
        };
        FourierModel forcing(s.rho, 2);
        forcing[2] = forcing[-2] = CInterval(kappa * Interval(x0.amplitude) / Interval(2));
        const FourierModel R1 = linear(sp, th, B0) + a * sn - forcing;
        const FourierModel R2 = linear(sp, uu, B0) + a * cu;
        const CInterval R3 = ell(uu) - CInterval(Interval(1));
        // A: the numerical inverse of the finite part of DF at beta0.
        const auto num = hill::evaluate(s, b0, x0, true);
        const auto Ainv = hill::inverse(num.jacobian, d);
        Matrix A(d * d);
        for (std::size_t i = 0; i < d * d; ++i) A[i] = CInterval(Interval(Ainv[i].real()), Interval(Ainv[i].imag()));
        const double tailInv = numerics::roundUp(1 / (double(N + 1) * double(N + 1)));
        double normAop = std::max(opNorm(sp, A), tailInv);
        // Adag: the finite part of L + N_p at beta0, in interval arithmetic.
        Matrix Ad(d * d);
        for (int n = -N; n <= N; ++n) {
            const std::size_t r = sp.L.theta(n);
            for (int k = -N; k <= N; ++k) Ad[r * d + sp.L.theta(k)] = a * cs.at(2 * n - 2 * k);
            Ad[r * d + r] += sp.lin(2 * n, B0);
            if (std::abs(n) == 1) Ad[r * d + d - 1] = CInterval(-(kappa / Interval(2)));
        }
        for (int m = 0; m < sp.L.nU; ++m) {
            const std::size_t r = sp.L.u(m);
            const int jm = sp.L.uIndex(m);
            for (int k = 0; k < sp.L.nU; ++k) Ad[r * d + sp.L.u(k)] = a * cs.at(jm - sp.L.uIndex(k));
            Ad[r * d + r] += sp.lin(jm, B0);
            for (int k = -N; k <= N; ++k) Ad[r * d + sp.L.theta(k)] = -(a * su.at(jm - 2 * k));
        }
        for (int k = 0; k < sp.L.nU; ++k) Ad[(d - 1) * d + sp.L.u(k)] = numerics::conj(CInterval(Interval(refv[std::size_t(k)].real()), Interval(refv[std::size_t(k)].imag())));
        Matrix E(d * d);
        for (std::size_t r = 0; r < d; ++r)
            for (std::size_t c = 0; c < d; ++c) {
                CInterval v = r == c ? CInterval(Interval(1)) : CInterval();
                for (std::size_t q = 0; q < d; ++q) v = v - A[r * d + q] * Ad[q * d + c];
                E[r * d + c] = v;
            }
        const double Z0 = opNorm(sp, E);
        if (!(Z0 < 1)) return finish("Z0 >= 1: the finite inverse is not accurate enough");
        // Truncation: tail rows (1/|L| times ||N_p||) and tail columns (exact, per column).
        FourierModel csP = cs, suP = su;
        csP.error = 0;
        suP.error = 0;
        const double nc = csP.polynomialNorm(), nsu = suP.polynomialNorm();
        const double normNp = std::max(mulUp(s.a, nc), addUp(mulUp(s.a, nc), mulUp(s.a, nsu)));
        double T1 = mulUp(tailInv, normNp);
        double col[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
        auto tailColumn = [&](int k, int inputBlock) {
            std::vector<CInterval> v(d);
            if (inputBlock == 0) {
                for (int n = -N; n <= N; ++n) v[sp.L.theta(n)] = a * cs.at(2 * n - k);
                for (int m = 0; m < sp.L.nU; ++m) v[sp.L.u(m)] = -(a * su.at(sp.L.uIndex(m) - k));
            } else {
                for (int m = 0; m < sp.L.nU; ++m) v[sp.L.u(m)] = a * cs.at(sp.L.uIndex(m) - k);
            }
            const auto bn = blockNorms(sp, applyMatrix(A, v));
            for (int i = 0; i < 3; ++i) col[i][inputBlock] = std::max(col[i][inputBlock], numerics::roundUp(bn[std::size_t(i)] / sp.wLo[std::size_t(std::abs(k))]));
        };
        const int reach = 2 * N + 1 + std::max(cs.degree, su.degree) + 1;
        for (int k = 2 * N + 2; k <= reach; k += 2) { tailColumn(k, 0); tailColumn(-k, 0); }
        for (int k = 2 * N + 3; k <= reach; k += 2) { tailColumn(k, 1); tailColumn(-k, 1); }
        double T2 = 0;
        for (int i = 0; i < 3; ++i) T2 = std::max(T2, addUp(addUp(col[i][0], col[i][1]), col[i][2]));
        const double epsN = mulUp(normAop, mulUp(s.a, addUp(cs.error, su.error)));
        // The damping's effect on L: ||A diag(i f)|| (finite: scaled columns; tail: 1/(N+1)).
        Matrix AD(d * d);
        for (std::size_t r = 0; r < d; ++r)
            for (std::size_t c = 0; c + 1 < d; ++c) AD[r * d + c] = A[r * d + c] * CInterval(Interval(0), Interval(double(sp.index(c))) / Interval(2));
        const double betaVar = mulUp(w, std::max(opNorm(sp, AD), numerics::roundUp(1.0 / double(N + 1))));
        // Lipschitz part, for x within rb of x0.
        const double normS = sn.norm(), normC = cs.norm(), normU = uu.norm(), normTh1 = th1.norm(), normU1 = uu1.norm();
        const double normX1 = std::max({normTh1, normU1, std::abs(x1.amplitude) * (1 + 1e-15)});
        auto Z = [&](double r) {
            const double rb = addUp(r, mulUp(w, normX1));
            const double dc = numerics::cosDifferenceBound(normC, normS, rb), ds = numerics::sinDifferenceBound(normS, normC, rb);
            const double lip = mulUp(normAop, mulUp(s.a, std::max(dc, addUp(addUp(dc, mulUp(ds, addUp(normU, rb))), mulUp(normS, rb)))));
            return addUp(addUp(addUp(Z0, addUp(T1, T2)), addUp(epsN, lip)), betaVar);
        };
        // Y0: zeroth, first and second order in beta - beta0.
        const double y00 = normA(sp, A, normAop, tailInv, R1, R2, R3, B0);
        FourierModel forcing1(s.rho, 2);
        forcing1[2] = forcing1[-2] = CInterval(kappa * Interval(x1.amplitude) / Interval(2));
        const FourierModel V1 = linear(sp, th1, B0) + a * numerics::multiply(cs, th1, Ds + 2 * N) - forcing1 + timesIf(th, 1);
        const FourierModel V2 = linear(sp, uu1, B0) + a * numerics::multiply(cs, uu1, Ds + 2 * N + 1) -
                                a * numerics::multiply(su, th1, Ds + 4 * N + 1) + timesIf(uu, 1);
        const double y01 = normA(sp, A, normAop, tailInv, V1, V2, ell(uu1), B0);
        const double sinS = addUp(normS, numerics::sinDifferenceBound(normS, normC, mulUp(w, normTh1)));
        const double cosS = addUp(normC, numerics::cosDifferenceBound(normC, normS, mulUp(w, normTh1)));
        const double uS = addUp(normU, mulUp(w, normU1));
        const double q1 = normA(sp, A, normAop, tailInv, timesIf(th1, 2), timesIf(uu1, 2), CInterval(), B0);
        const double q2 = mulUp(normAop, mulUp(s.a, std::max(mulUp(sinS, mulUp(normTh1, normTh1)),
                                                             addUp(mulUp(mulUp(cosS, mulUp(normTh1, normTh1)), uS), mulUp(2 * sinS, mulUp(normTh1, normU1))))));
        const double Y0 = addUp(addUp(y00, mulUp(w, y01)), mulUp(0.5 * w * w * (1 + 1e-15), addUp(q1, q2)));
        cert.y0 = Y0;
        cert.z0 = Z0;
        // The radius: the first candidate with Y0 + Z(r) r < r.
        for (const double f : {1.05, 1.2, 1.5, 2.0, 3.0, 5.0, 10.0, 30.0, 100.0, 1e3, 1e4, 1e5}) {
            const double r = std::max(Y0 * f, minimumRadius);
            const double z = Z(r);
            if (z < 1 && addUp(Y0, mulUp(z, r)) < r) {
                cert.proved = true;
                cert.radius = r;
                cert.zTotal = z;
                break;
            }
        }
        if (!cert.proved) { cert.zTotal = Z(std::max(2 * Y0, minimumRadius)); return finish("radii polynomial not negative"); }
        const Interval S(-w, w), R(-cert.radius, cert.radius);
        cert.amplitudeHull = Interval(x0.amplitude) + Interval(x1.amplitude) * S + R;
        // (theta(0), theta'(0)) at beta0: |sum h_n| <= ||h||, |sum i n h_n| <= max_n n rho^{-2n} ||h||.
        Interval xs(0), vs(0);
        for (int n = -N; n <= N; ++n) { xs += Interval(x0.theta[std::size_t(n + N)].real()); vs += Interval(-double(n)) * Interval(x0.theta[std::size_t(n + N)].imag()); }
        double derivativeFactor = 0;
        for (int n = 1; n <= 4 * N + 4 * int(1 / std::log(s.rho)) + 8; ++n)
            derivativeFactor = std::max(derivativeFactor, numerics::roundUp(double(n) / sp.wLo[0] / numerics::weightLower(s.rho, 2 * n)));
        cert.state = {xs + R, vs + Interval(-mulUp(derivativeFactor, cert.radius), mulUp(derivativeFactor, cert.radius))};
        return finish("");
    } catch (const std::exception& ex) {
        return finish(ex.what());
    }
}

HillFlipCover coverHillFlip(const HillFlipSettings& s, double from, double to, HillFlipPoint seed, double initialWidth,
                            double minimumWidth, std::size_t maxBoxes) {
    const auto started = std::chrono::steady_clock::now();
    HillFlipCover cover;
    cover.from = from;
    cover.to = to;
    cover.reached = from;
    double b = from, width = initialWidth, fb = from;
    HillFlipPoint f = refineHillFlip(s, from, seed, 3);
    HillFlipPoint t = hillFlipTangent(s, fb, f);
    auto moved = [](HillFlipPoint p, const HillFlipPoint& dir, double ds) {
        for (std::size_t i = 0; i < p.theta.size(); ++i) p.theta[i] += ds * dir.theta[i];
        for (std::size_t i = 0; i < p.u.size(); ++i) p.u[i] += ds * dir.u[i];
        p.amplitude += ds * dir.amplitude;
        return p;
    };
    // Upper bound of ||(p + dp sp) - (q + dq sq)|| in the X norm (max of the theta, u and A parts), in interval arithmetic:
    // the two predictors at the shared damping, with sp = b - fb and sq = b - b0 enclosed.
    auto distance = [&](const HillFlipPoint& p, const HillFlipPoint& dp, Interval sp, const HillFlipPoint& q,
                        const HillFlipPoint& dq, Interval sq) {
        auto ci = [](C z) { return CInterval(Interval(z.real()), Interval(z.imag())); };
        auto diff = [&](C a0, C a1, C b0, C b1) { return (ci(a0) + CInterval(sp) * ci(a1)) - (ci(b0) + CInterval(sq) * ci(b1)); };
        const int N = s.harmonics;
        double nt = 0, nu = 0;
        for (int n = -N; n <= N; ++n) {
            const std::size_t i = std::size_t(n + N);
            nt = addUp(nt, mulUp(diff(p.theta[i], dp.theta[i], q.theta[i], dq.theta[i]).magUpper(), numerics::weightUpper(s.rho, 2 * n)));
        }
        for (std::size_t k = 0; k < p.u.size(); ++k)
            nu = addUp(nu, mulUp(diff(p.u[k], dp.u[k], q.u[k], dq.u[k]).magUpper(), numerics::weightUpper(s.rho, 2 * int(k) - 2 * N - 1)));
        const double na = diff(p.amplitude, dp.amplitude, q.amplitude, dq.amplitude).magUpper();
        return std::max({nt, nu, na});
    };
    while (b < to && cover.boxes.size() < maxBoxes) {
        const double hi = width >= to - b ? to : b + width;
        const Interval B(b, hi);
        const double b0 = B.mid();
        HillFlipCertificate cert;
        HillFlipPoint center, tangent;
        try {
            center = refineHillFlip(s, b0, moved(f, t, b0 - fb), 3);
            tangent = hillFlipTangent(s, b0, center);
            double minimum = 0;
            if (!cover.boxes.empty()) {
                // The previous box's ball at b: centre moved(f, t, b - fb), radius r_prev; it must lie inside this ball.
                const double gap = distance(f, t, Interval(b) - Interval(fb), center, tangent, Interval(b) - Interval(b0));
                minimum = numerics::roundUp(1.01 * addUp(gap, cover.boxes.back().radius));
            }
            cert = certifyHillFlipBox(s, B, center, tangent, minimum);
        } catch (const std::exception& ex) {
            cert.failure = ex.what();
        }
        if (!cert.proved) {
            ++cover.failures;
            width /= 2;
            if (width < minimumWidth) break;
            continue;
        }
        cover.boxes.push_back(cert);
        f = center;
        t = tangent;
        fb = b0;
        b = hi;
        cover.reached = b;
        width *= 1.5;
    }
    cover.complete = b == to;
    cover.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    return cover;
}

}  // namespace dynsyslab::core
