#pragma once
// Formal power series in (u, v_1..v_m) whose coefficients are analytic functions of w (BallSeries.hpp), for the parametrized
// invariant manifolds of renormalization (parametrization method: Cabre, Fontich & de la Llave 2003, Indiana Univ. Math.
// J. 52:283; validated numerics for it: Haro, Canadell, Figueras, Luque & Mondelo, The Parameterization Method for
// Invariant Manifolds, Springer 2016, ch. 2-3).
//
// Two modes. Formal (weightU == 0): u and v are nilpotent; truncating at u-degree capU and v-degree capV is exact for the
// kept coefficients, and each coefficient carries its own error ball in w. Analytic in u (weightU > 0): v stays formal,
// but each v-part is a function of (u, w) on |u| <= weightU, |w| <= rho; products above capU in u are not dropped but
// bounded in the joint norm  sum |c_pn| U^p rho^n  and kept in J[v-part] (an arbitrary function of (u, w) of that norm).
// The joint norm is again a Banach algebra norm, so the same bounds hold (Taylor models: Makino & Berz 2003, Int. J. Pure
// Appl. Math. 4:379).
#include "BallSeries.hpp"

#include <functional>
#include <map>

namespace dynsyslab::core::certify {

struct Layout {
    int m{}, capU{}, capV{}, maxTotal{};
    std::vector<std::vector<int>> e;   // per monomial: [p, n_1..n_m], graded by total degree
    std::vector<int> part;             // index of the v-part [n_1..n_m] in `parts`
    std::vector<std::vector<int>> parts;
    struct Entry { int a, b, c; };
    std::vector<Entry> table, overflow, partTable;   // overflow: u-degree above capU, c = target v-part
    std::map<std::vector<int>, int> index;

    Layout(int modes, int capU_, int capV_, int maxTotal_ = 1 << 20) : m(modes), capU(capU_), capV(capV_), maxTotal(maxTotal_) {
        std::vector<int> x(std::size_t(m) + 1, 0);
        std::function<void(int, int)> fill = [&](int k, int left) {
            if (k > m) { if (x[0] + (capV - left) <= maxTotal) e.push_back(x); return; }
            for (int d = 0; d <= left; ++d) { x[std::size_t(k)] = d; fill(k + 1, left - d); }
            x[std::size_t(k)] = 0;
        };
        for (int p = 0; p <= capU; ++p) { x[0] = p; fill(1, capV); }
        std::stable_sort(e.begin(), e.end(), [](const auto& a, const auto& b) {
            int s = 0, t = 0; for (int y : a) s += y; for (int y : b) t += y; return s < t; });
        for (std::size_t i = 0; i < e.size(); ++i) index[e[i]] = int(i);
        for (const auto& y : e) {
            std::vector<int> v(y.begin() + 1, y.end());
            auto it = std::find(parts.begin(), parts.end(), v);
            if (it == parts.end()) { parts.push_back(v); it = parts.end() - 1; }
            part.push_back(int(it - parts.begin()));
        }
        for (std::size_t i = 0; i < e.size(); ++i)
            for (std::size_t j = 0; j < e.size(); ++j) {
                std::vector<int> s(e[i].size());
                int tv = 0;
                for (std::size_t k = 0; k < s.size(); ++k) { s[k] = e[i][k] + e[j][k]; if (k) tv += s[k]; }
                if (tv > capV) continue;
                const auto it = index.find(s);
                if (it != index.end()) table.push_back({int(i), int(j), it->second});
                else if (s[0] > capU) {
                    std::vector<int> v(s.begin() + 1, s.end());
                    const auto pt = std::find(parts.begin(), parts.end(), v);
                    if (pt != parts.end()) overflow.push_back({int(i), int(j), int(pt - parts.begin())});
                }
            }
        for (std::size_t i = 0; i < parts.size(); ++i)
            for (std::size_t j = 0; j < parts.size(); ++j) {
                std::vector<int> s(parts[i].size());
                int t = 0;
                for (std::size_t k = 0; k < s.size(); ++k) { s[k] = parts[i][k] + parts[j][k]; t += s[k]; }
                if (t > capV) continue;
                const auto pt = std::find(parts.begin(), parts.end(), s);
                if (pt != parts.end()) partTable.push_back({int(i), int(j), int(pt - parts.begin())});
            }
    }
    [[nodiscard]] int find(const std::vector<int>& x) const { const auto it = index.find(x); return it == index.end() ? -1 : it->second; }
    [[nodiscard]] int vDegree(std::size_t i) const { int s = 0; for (std::size_t k = 1; k < e[i].size(); ++k) s += e[i][k]; return s; }
};

template <class M> struct ElementT {
    using Interval = IntervalT<M>;
    using Ball = BallT<M>;
    const Layout* L{};
    std::vector<Ball> c;
    std::vector<double> J;   // per v-part: joint-norm error (analytic mode only)
    ElementT() = default;
    explicit ElementT(const Layout* l) : L(l), c(l->e.size(), Ball::constant(Interval(0), 1)), J(l->parts.size(), 0.0) {}
};
using Element = ElementT<DD>;

template <class M> struct AlgebraT {
    using Interval = IntervalT<M>;
    using Ball = BallT<M>;
    using Disk = DiskT<M>;
    using Element = ElementT<M>;
    Disk D;
    double weightU{0};   // 0: formal in u
    [[nodiscard]] bool analytic() const { return weightU > 0; }

    [[nodiscard]] double weightOf(const Layout& L, std::size_t i) const {
        double w = 1; for (int k = 0; k < L.e[i][0]; ++k) w = mulUp(w, weightU); return w;
    }
    // ||X_n|| over (u, w) for v-part n (analytic mode); in formal mode the u^0 coefficient only.
    [[nodiscard]] double partNorm(const Element& X, std::size_t n) const {
        double s = X.J[n];
        for (std::size_t i = 0; i < X.c.size(); ++i)
            if (std::size_t(X.L->part[i]) == n && (analytic() || X.L->e[i][0] == 0)) s = addUp(s, mulUp(D.norm(X.c[i]), weightOf(*X.L, i)));
        return s;
    }
    [[nodiscard]] Element constant(const Layout* L, Interval x) const { Element r(L); r.c[0] = Ball::constant(x, 1); return r; }
    [[nodiscard]] Element add(const Element& a, const Element& b) const {
        Element r(a.L);
        for (std::size_t i = 0; i < r.c.size(); ++i) r.c[i] = D.add(a.c[i], b.c[i]);
        for (std::size_t n = 0; n < r.J.size(); ++n) r.J[n] = addUp(a.J[n], b.J[n]);
        return r;
    }
    [[nodiscard]] Element scale(const Element& a, Interval s) const {
        Element r(a.L);
        for (std::size_t i = 0; i < r.c.size(); ++i) r.c[i] = D.scale(a.c[i], s);
        for (std::size_t n = 0; n < r.J.size(); ++n) r.J[n] = mulUp(a.J[n], s.mag());
        return r;
    }
    [[nodiscard]] Element sub(const Element& a, const Element& b) const { return add(a, scale(b, Interval(-1))); }
    [[nodiscard]] Element mul(const Element& a, const Element& b) const {
        const Layout& L = *a.L;
        Element r(a.L);
        for (const auto& t : L.table) {
            const Ball& x = a.c[std::size_t(t.a)];
            const Ball& y = b.c[std::size_t(t.b)];
            if (isZero(x) || isZero(y)) continue;
            r.c[std::size_t(t.c)] = D.add(r.c[std::size_t(t.c)], D.mul(x, y));
        }
        if (!analytic()) return r;
        for (const auto& t : L.overflow)
            r.J[std::size_t(t.c)] = addUp(r.J[std::size_t(t.c)], mulUp(mulUp(D.norm(a.c[std::size_t(t.a)]), D.norm(b.c[std::size_t(t.b)])),
                                                                        mulUp(weightOf(L, std::size_t(t.a)), weightOf(L, std::size_t(t.b)))));
        for (const auto& t : L.partTable) {
            const double na = partNorm(a, std::size_t(t.a)), nb = partNorm(b, std::size_t(t.b));
            const double ja = a.J[std::size_t(t.a)], jb = b.J[std::size_t(t.b)];
            r.J[std::size_t(t.c)] = addUp(r.J[std::size_t(t.c)], addUp(mulUp(na, jb), mulUp(ja, nb)));
        }
        return r;
    }
    static bool isZero(const Ball& x) {
        if (x.err != 0) return false;
        for (const auto& y : x.a) if (!y.isZero()) return false;
        return true;
    }
    // Each coefficient evaluated at w0: a scalar element (coefficients of length 1).
    [[nodiscard]] Element evalAt(const Element& X, Interval w0) const {
        Element r(X.L);
        for (std::size_t i = 0; i < r.c.size(); ++i) r.c[i] = Ball::constant(D.eval(X.c[i], w0), 1);
        r.J = X.J;
        return r;
    }
    // X with the u^0 v^0 coefficient removed (the nilpotent part in formal mode).
    [[nodiscard]] static Element withoutConstant(Element X) { X.c[0] = Ball::constant(Interval(0), 1); return X; }

    // 1/s for a scalar element s (all coefficients constants in w).
    [[nodiscard]] Element inverse(const Element& s) const {
        const Layout* L = s.L;
        const Interval s0 = s.c[0].a[0];
        const Interval i0 = Interval(1) / s0;
        Element x = scale(withoutConstant(s), i0);   // s = s0 (1 + x)
        Element sum = constant(L, Interval(1)), power = constant(L, Interval(1));
        const int terms = analytic() ? 60 : std::min(L->capU + L->capV, L->maxTotal);
        for (int k = 1; k <= terms; ++k) { power = scale(mul(power, x), Interval(-1)); sum = add(sum, power); }
        if (analytic()) {   // remainder sum_{k > terms} (-x)^k, bounded with a v-weight V (formal v-parts of degree d get V^-d)
            double rest = 0; for (std::size_t n = 1; n < L->parts.size(); ++n) rest = std::max(rest, partNorm(x, n));
            const double theta = partNorm(x, 0);
            if (!(theta < 1)) throw std::domain_error("certify: inverse of a scalar too close to zero");
            const double V = rest > 0 ? std::min(1.0, (1 - theta) / (2 * double(L->parts.size()) * rest)) : 1.0;
            const double bar = up(theta + (1 - theta) / 2);
            double tail = 1; for (int k = 0; k <= terms; ++k) tail = mulUp(tail, bar);
            tail = up(tail / numerics::roundDown(1 - bar));
            for (std::size_t n = 0; n < L->parts.size(); ++n) {
                int d = 0; for (int y : L->parts[n]) d += y;
                double t = tail; for (int k = 0; k < d; ++k) t = up(t / V);
                sum.J[n] = addUp(sum.J[n], t);
            }
        }
        return scale(sum, i0);
    }

    // outer o inner: outer's coefficients are functions of w; inner gives values of w. Horner on the polynomial parts;
    // the error balls E of outer enter as sum_k E^(k)(q0)/k! (inner - q0)^k, with ||E^(k)(q0)/k!|| <= err S_k / rho^k.
    // derivative: outer' o inner (the w-derivative of each coefficient); E' enters with (k+1) S_{k+1} / rho^{k+1}.
    [[nodiscard]] Element compose(const Element& outer, const Element& inner, bool derivative = false) const {
        const Layout* L = outer.L;
        std::size_t degree = 1;
        for (const auto& b : outer.c) degree = std::max(degree, b.a.size());
        const auto coefficient = [&](const Ball& b, std::size_t k) {
            if (!derivative) return k < b.a.size() ? b.a[k] : Interval(0);
            return k + 1 < b.a.size() ? b.a[k + 1] * Interval(double(k + 1)) : Interval(0);
        };
        Element r(L);
        for (std::size_t k = degree; k-- > 0;) {
            if (k + 1 < degree) r = mul(r, inner);
            Element ok(L);
            for (std::size_t i = 0; i < ok.c.size(); ++i) ok.c[i] = Ball::constant(coefficient(outer.c[i], k), 1);
            r = add(r, ok);
        }
        // q0: the v-part 0 (analytic mode: a function of u and w) or the u^0 v^0 coefficient (formal mode).
        Element q0(L), qt = inner;
        if (analytic()) { for (std::size_t i = 0; i < q0.c.size(); ++i) if (L->part[i] == 0) { q0.c[i] = inner.c[i]; qt.c[i] = Ball::constant(Interval(0), 1); }
                          q0.J[0] = inner.J[0]; qt.J[0] = 0; }
        else { q0.c[0] = inner.c[0]; qt.c[0] = Ball::constant(Interval(0), 1); }
        const double r0 = partNorm(q0, 0);
        if (!(r0 < D.rho)) throw std::domain_error("certify: composition leaves the disk (r0 = " + std::to_string(r0) + ", J0 = " + std::to_string(inner.J[0]) + ")");
        const int kmax = analytic() ? L->capV : std::min(L->capU + L->capV, L->maxTotal);
        std::vector<Element> powers{constant(L, Interval(1))};
        for (int k = 1; k <= kmax; ++k) powers.push_back(mul(powers.back(), qt));
        for (int k = 0; k <= kmax; ++k) {
            const int kk = derivative ? k + 1 : k;
            double s = binomialSup(kk, r0 / D.rho);
            for (int j = 0; j < kk; ++j) s = up(s / numerics::roundDown(D.rho));
            if (derivative) s = mulUp(s, double(kk));
            const Element& pk = powers[std::size_t(k)];
            for (std::size_t i = 0; i < L->e.size(); ++i) {
                const double ei = analytic() ? mulUp(outer.c[i].err, weightOf(*L, i)) : outer.c[i].err;
                if (ei == 0) continue;
                for (std::size_t j = 0; j < L->e.size(); ++j) {
                    std::vector<int> x(L->e[i].size());
                    for (std::size_t t = 0; t < x.size(); ++t) x[t] = L->e[i][t] + L->e[j][t];
                    int tv = 0; for (std::size_t t = 1; t < x.size(); ++t) tv += x[t];
                    if (tv > L->capV) continue;
                    const double size = analytic() ? mulUp(D.norm(pk.c[j]), weightOf(*L, j)) : D.norm(pk.c[j]);
                    if (size == 0) continue;
                    const double add = mulUp(mulUp(ei, s), size);
                    if (analytic()) { const auto pt = std::find(L->parts.begin(), L->parts.end(), std::vector<int>(x.begin() + 1, x.end()));
                                      r.J[std::size_t(pt - L->parts.begin())] = addUp(r.J[std::size_t(pt - L->parts.begin())], add); }
                    else { const int at = L->find(x); if (at >= 0) r.c[std::size_t(at)].err = addUp(r.c[std::size_t(at)].err, add); }
                }
                if (analytic()) for (std::size_t n = 0; n < L->parts.size(); ++n) {   // the J part of the power
                    if (pk.J[n] == 0) continue;
                    std::vector<int> x(L->parts[n]);
                    for (std::size_t t = 0; t < x.size(); ++t) x[t] += L->e[i][t + 1];
                    const auto pt = std::find(L->parts.begin(), L->parts.end(), x);
                    if (pt != L->parts.end()) r.J[std::size_t(pt - L->parts.begin())] = addUp(r.J[std::size_t(pt - L->parts.begin())], mulUp(mulUp(ei, s), pk.J[n]));
                }
            }
            if (analytic()) for (std::size_t n = 0; n < L->parts.size(); ++n) {   // outer's own joint errors
                if (outer.J[n] == 0) continue;
                for (std::size_t q = 0; q < L->parts.size(); ++q) {
                    const double size = partNorm(pk, q);
                    if (size == 0) continue;
                    std::vector<int> x(L->parts[n]);
                    for (std::size_t t = 0; t < x.size(); ++t) x[t] += L->parts[q][t];
                    const auto pt = std::find(L->parts.begin(), L->parts.end(), x);
                    if (pt != L->parts.end()) r.J[std::size_t(pt - L->parts.begin())] = addUp(r.J[std::size_t(pt - L->parts.begin())], mulUp(mulUp(outer.J[n], s), size));
                }
            }
        }
        return r;
    }
    [[nodiscard]] Element divideByRoot(const Element& X, double c0) const {
        Element r(X.L);
        for (std::size_t i = 0; i < r.c.size(); ++i) r.c[i] = D.divideByRoot(X.c[i], c0);
        for (std::size_t n = 0; n < r.J.size(); ++n) r.J[n] = up(X.J[n] / numerics::roundDown(D.rho - c0));
        return r;
    }
};
using Algebra = AlgebraT<DD>;

}  // namespace dynsyslab::core::certify
