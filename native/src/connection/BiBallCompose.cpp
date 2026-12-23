// Bivariate ball arithmetic: composition, partial derivatives through Cauchy estimates, validated reciprocals and the
// validated implicit solve f(xi, y) = u (core/connection/BiBall.hpp; references there).
#include <dynsyslab/core/connection/BiBall.hpp>

#include "../certify/BallSeries.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace dynsyslab::core::connection {
namespace {
using numerics::roundDown;
using numerics::roundUp;
double up(double x) { return roundUp(x); }
double addUp(double a, double b) { return roundUp(a + b); }
double mulUp(double a, double b) { return roundUp(a * b); }

BiBall mulFloat(const BiBall& a, const BiBall& b) {
    const int n = std::max(a.degree(), b.degree());
    BiBall r(n, a.domain());
    const auto& bc = b.coefficients();
    for (int i1 = 0; i1 <= a.degree(); ++i1)
        for (int j1 = 0; j1 <= a.degree() - i1; ++j1) {
            const double x = a.coefficient(i1, j1);
            if (x == 0) continue;
            for (int i2 = 0; i2 <= b.degree() && i1 + i2 <= n; ++i2) {
                const int jmax = std::min(b.degree() - i2, n - i1 - i2 - j1);
                if (jmax < 0) continue;
                double* out = &r.coefficient(i1 + i2, j1);
                const std::size_t base = b.index(i2, 0);
                for (int j2 = 0; j2 <= jmax; ++j2) out[j2] += x * bc[base + std::size_t(j2)];
            }
        }
    return r;
}
BiBall addFloat(BiBall a, const BiBall& b, double s = 1) {
    for (std::size_t k = 0; k < b.size(); ++k) a.coefficients()[k] += s * b.coefficients()[k];
    return a;
}

// sum_j d_j P_j with point coefficients d_j, each coefficient by the compensated dot product Dot2 (Ogita, Rump & Oishi
// 2005, SIAM J. Sci. Comput. 26:1955): err = sum |d_j| err_j + u ||result|| (1 + u) + 2 gamma_J^2 sum |d_j| ||P_j||_poly.
BiBall combination(const std::vector<double>& d, const std::vector<BiBall>& P, const std::vector<double>& pn, bool rigorous) {
    BiBall r(P[0].degree(), P[0].domain());
    std::vector<double> lo(r.size(), 0.0);
    double e = 0, mags = 0;
    auto& rc = r.coefficients();
    for (std::size_t j = 0; j < d.size(); ++j) {
        if (d[j] == 0) continue;
        const auto& pc = P[j].coefficients();
        const double x = d[j];
        for (std::size_t k = 0; k < pc.size(); ++k) {
            const double h = x * pc[k], rr = std::fma(x, pc[k], -h);
            const double sum = rc[k] + h, z = sum - rc[k];
            lo[k] += ((rc[k] - (sum - z)) + (h - z)) + rr;
            rc[k] = sum;
        }
        if (rigorous) { e = addUp(e, mulUp(std::abs(x), P[j].err)); mags = addUp(mags, mulUp(std::abs(x), pn[j])); }
    }
    for (std::size_t k = 0; k < lo.size(); ++k) rc[k] += lo[k];
    if (rigorous) {
        const double g = up(double(2 * d.size() + 2) * kRound);
        const double g2 = mulUp(mulUp(g, g), mags);
        r.err = addUp(e, addUp(mulUp(kRound, addUp(r.polyNorm(), g2)), mulUp(2, g2)));
    }
    return r;
}

BiBall dropErrorOf(BiBall a) { a.err = 0; return a; }

double factorial(int k) { double f = 1; for (int i = 2; i <= k; ++i) f *= i; return f; }
double powUp(double r, int k) { double w = 1; for (int i = 0; i < k; ++i) w = mulUp(w, r); return w; }
double powDown(double r, int k) { double w = 1; for (int i = 0; i < k; ++i) w = roundDown(w * r); return w; }

BiBall composeImpl(const BiBall& f, const BiBall& q1, const BiBall& q2, int dx, int dy, bool rigorous) {
    if (dx < 0 || dy < 0 || dx > 2 || dy > 2) throw std::invalid_argument("BiBall compose: derivative order 0..2");
    const auto& D = f.domain();
    const auto& Dq = q1.domain();
    if (Dq.cx != q2.domain().cx || Dq.cy != q2.domain().cy || Dq.rx != q2.domain().rx || Dq.ry != q2.domain().ry)
        throw std::invalid_argument("BiBall compose: arguments on different domains");
    const int nq = std::max(q1.degree(), q2.degree());
    const BiBall Q1 = withDegree(q1, nq) + Interval(-D.cx), Q2 = withDegree(q2, nq) + Interval(-D.cy);
    double factor = 1, rounding = 0;
    if (rigorous) {
        const double r1 = Q1.norm(), r2 = Q2.norm();
        const double t1 = up(r1 / roundDown(D.rx)), t2 = up(r2 / roundDown(D.ry));
        const bool okx = dx == 0 ? t1 <= 1 : t1 < 1, oky = dy == 0 ? t2 <= 1 : t2 < 1;
        if (!(okx && oky))
            throw std::domain_error("BiBall compose: argument leaves the bidisc (t1 = " + std::to_string(t1) + ", t2 = " + std::to_string(t2) + ")");
        if (dx > 0) factor = mulUp(factor, up(mulUp(factorial(dx), certify::binomialSup(dx, t1)) / powDown(D.rx, dx)));
        if (dy > 0) factor = mulUp(factor, up(mulUp(factorial(dy), certify::binomialSup(dy, t2)) / powDown(D.ry, dy)));
    }
    // derivative coefficients d_ij = a_{i+dx, j+dy} (i+1)..(i+dx) (j+1)..(j+dy)
    const int m = f.degree() - dx - dy;
    if (m < 0) {
        BiBall z(nq, Dq);
        if (rigorous) z.err = mulUp(f.err, factor);
        return z;
    }
    std::vector<std::vector<double>> d(std::size_t(m) + 1);
    for (int i = 0; i <= m; ++i) {
        d[std::size_t(i)].assign(std::size_t(m - i) + 1, 0.0);
        for (int j = 0; j <= m - i; ++j) {
            double v = f.coefficient(i + dx, j + dy);
            for (int k = 1; k <= dx; ++k) v *= double(i + k);
            for (int k = 1; k <= dy; ++k) v *= double(j + k);
            d[std::size_t(i)][std::size_t(j)] = v;
            if (rigorous && v != 0)   // relative rounding of the integer factors, as a function on D (composes to <= itself)
                rounding = addUp(rounding, mulUp(mulUp(double(dx + dy) * kRound, std::abs(v)), mulUp(powUp(D.rx, i), powUp(D.ry, j))));
        }
    }
    std::vector<BiBall> P{BiBall::constant(nq, Dq, Interval(1))};
    for (int j = 1; j <= m; ++j) P.push_back(rigorous ? P.back() * Q2 : mulFloat(P.back(), Q2));
    std::vector<double> pn(P.size(), 0.0);
    if (rigorous) for (std::size_t j = 0; j < P.size(); ++j) pn[j] = P[j].polyNorm();
    BiBall r(nq, Dq);
    for (int i = m; i >= 0; --i) {
        std::vector<double> row(std::size_t(m) + 1, 0.0);
        for (int j = 0; j <= m - i; ++j) row[std::size_t(j)] = d[std::size_t(i)][std::size_t(j)];
        const BiBall inner = combination(row, P, pn, rigorous);
        if (i == m) r = inner;
        else r = rigorous ? r * Q1 + inner : addFloat(mulFloat(r, Q1), inner);
    }
    if (rigorous) r.err = addUp(r.err, addUp(mulUp(f.err, factor), rounding));
    return r;
}
}  // namespace

// Centred form. With arguments q = q_c + e (balls of radius e1, e2), the mean value theorem in the Banach algebra gives
// f(q1, q2) - f(q1c, q2c) = int_0^1 f_x(q_c + s e) e1 + f_y(q_c + s e) e2 ds, so the error is at most
// ||f_x(q1, q2)|| e1 + ||f_y(q1, q2)|| e2 on top of the composition at the centre. The Horner evaluation through ball
// arguments instead charges the input radii with the majorant series sum k |a_k| rho^(k-1) of f_x, which is much larger
// than ||f_x o q|| when the inner maps fill most of the bidisc (the ball arithmetic's analogue of the centred interval
// form; Moore, Kearfott & Cloud, Introduction to Interval Analysis, SIAM 2009, sec. 6.4). Both bounds are rigorous; the
// smaller is kept.
BiBall compose(const BiBall& f, const BiBall& q1, const BiBall& q2, int dx, int dy) {
    BiBall plain = composeImpl(f, q1, q2, dx, dy, true);
    if ((q1.err == 0 && q2.err == 0) || dx + dy >= 2) return plain;
    try {
        const BiBall c1 = dropErrorOf(q1), c2 = dropErrorOf(q2);
        BiBall centre = composeImpl(f, c1, c2, dx, dy, true);
        double e = centre.err;
        if (q1.err > 0) e = addUp(e, mulUp(composeImpl(f, q1, q2, dx + 1, dy, true).norm(), q1.err));
        if (q2.err > 0) e = addUp(e, mulUp(composeImpl(f, q1, q2, dx, dy + 1, true).norm(), q2.err));
        if (e < plain.err) { centre.err = e; return centre; }
    } catch (const std::domain_error&) {   // the derivative needs the arguments strictly inside: keep the plain bound
    }
    return plain;
}
BiBall composeFloat(const BiBall& f, const BiBall& q1, const BiBall& q2, int dx, int dy) {
    return composeImpl(f, q1, q2, dx, dy, false);
}
BiBall restrictTo(const BiBall& f, const Bidisc& E, int degree, bool rigorous) {
    const BiBall x = BiBall::affine(degree, E, 0, Interval(E.cx), Interval(1)), y = BiBall::affine(degree, E, 1, Interval(E.cy), Interval(1));
    return rigorous ? compose(f, x, y) : composeImpl(f, x, y, 0, 0, false);
}

namespace {
// Approximate inverse of g by the Newton-Schulz iteration p <- p (2 - g p) on polynomials (no rigour).
BiBall approximateInverse(const BiBall& g, int iterations = 40) {
    const double g0 = g.coefficient(0, 0);
    if (g0 == 0) throw std::domain_error("BiBall reciprocal: zero constant term");
    BiBall p = BiBall::constant(g.degree(), g.domain(), Interval(1 / g0));
    p.err = 0;
    for (int k = 0; k < iterations; ++k) {
        BiBall e = mulFloat(g, p);
        for (auto& x : e.coefficients()) x = -x;
        e.coefficient(0, 0) += 2;
        p = mulFloat(p, e);
        p.err = 0;
    }
    return p;
}
BiBall dropError(BiBall a) { a.err = 0; return a; }
}  // namespace

BiBall reciprocal(const BiBall& g) {
    const BiBall p = approximateInverse(dropError(g));
    const BiBall e = BiBall::constant(g.degree(), g.domain(), Interval(1)) - p * g;
    const double theta = e.norm();
    if (!(theta < 1)) throw std::domain_error("BiBall reciprocal: ||1 - p g|| = " + std::to_string(theta) + " >= 1");
    BiBall r = p;
    r.err = up(mulUp(p.norm(), theta) / roundDown(1 - theta));
    return r;
}

BiBall solveFirstArgumentFloat(const BiBall& f, const BiBall& u, const BiBall& y, double start, int iterations) {
    const int n = std::max(u.degree(), y.degree());
    BiBall xi = BiBall::constant(n, u.domain(), Interval(start));
    xi.err = 0;
    BiBall uf = dropError(withDegree(u, n)), yf = dropError(withDegree(y, n));
    BiBall A;
    bool haveA = false;
    for (int k = 0; k < iterations; ++k) {
        const BiBall F = addFloat(composeFloat(f, xi, yf), uf, -1);
        const BiBall fx = composeFloat(f, xi, yf, 1, 0);
        if (!haveA || k % 4 == 0) { A = approximateInverse(fx, 12); haveA = true; }
        else {   // one Newton-Schulz step keeps A an inverse of the current f_x
            BiBall e = mulFloat(fx, A);
            for (auto& x : e.coefficients()) x = -x;
            e.coefficient(0, 0) += 2;
            A = mulFloat(A, e);
        }
        xi = addFloat(xi, mulFloat(A, F), -1);
        xi.err = 0;
    }
    return xi;
}

ImplicitSolution solveFirstArgument(const BiBall& f, const BiBall& u, const BiBall& y, const BiBall& xi0in) {
    BiBall xi0 = dropError(xi0in);
    const BiBall A = approximateInverse(dropError(composeFloat(f, xi0, dropError(y), 1, 0)));
    const BiBall F0 = compose(f, xi0, y) - u;
    ImplicitSolution s;
    s.Y = (A * F0).norm();
    const BiBall one = BiBall::constant(xi0.degree(), xi0.domain(), Interval(1));
    double r = std::max(up(2 * s.Y), 1e-300);
    for (int attempt = 0; attempt < 30; ++attempt) {
        const double Z = (one - A * compose(f, widened(xi0, r), y, 1, 0)).norm();
        if (Z < 1 && addUp(s.Y, mulUp(Z, r)) < r) {
            s.Z = Z; s.r = r; s.xi = widened(xi0, r);
            return s;
        }
        if (!(Z < 1)) r = up(r * 0.5);
        else r = up(1.25 * s.Y / roundDown(1 - Z) + 1e-300);
    }
    throw std::domain_error("BiBall implicit solve: no radius passes the Newton-Kantorovich test (Y = " + std::to_string(s.Y) + ")");
}

}  // namespace dynsyslab::core::connection
