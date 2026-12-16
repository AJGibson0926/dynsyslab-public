#pragma once
// Analytic functions on the symmetric domain D = {x : x^2 in disk(c, rho)} that need not be even: f(x) = e(x^2) + x o(x^2),
// stored as the pair (e, o) of balls in the variable w = z - c of BallSeries.hpp. Because x^2 = z, the pairs form a
// commutative algebra, (e1, o1)(e2, o2) = (e1 e2 + z o1 o2, e1 o2 + o1 e2), and with
//     ||(e, o)|| = ||e|| + R ||o||,   R >= sqrt(c + rho) = sqrt(||z||),
// it is a Banach algebra that bounds the supremum on D (every x in D has |x| < sqrt(c + rho)). A power series in w composed
// with a pair Y, F(Y) = sum F_n (Y - c)^n, is then a Horner evaluation in this algebra and converges when ||Y - c|| < rho;
// the error ball E of F adds ||E o Y|| <= ||E||. This extends the even-map arithmetic of Lanford (1982, Bull. Amer. Math.
// Soc. 6:427) and of Koch, Schenkel & Wittwer (1996, SIAM Rev. 38:565) to the non-symmetric maps of the planar step
// (PLANAR_QUANTITATIVE.md, section Q.7).
//
// Error semantics: each component carries its own error ball (componentwise). An error of pair norm at most E is stored as
// E in the even part and E / R in the odd part, which encloses it.
#include "BallSeries.hpp"

namespace dynsyslab::core::certify {

struct Pair {
    Ball e, o;
    Pair() : e(Ball::constant(Interval(0), 1)), o(Ball::constant(Interval(0), 1)) {}
    Pair(Ball even, Ball odd) : e(std::move(even)), o(std::move(odd)) {}
};

struct PairDisk {
    Disk D;
    double c{0.7};
    double R{};   // >= sqrt(c + rho), rounded up

    PairDisk(const Disk& d, double c0) : D(d), c(c0) {
        R = up(std::sqrt(up(c0 + d.rho)));
        while (!(numerics::roundDown(R * R) >= up(c0 + d.rho))) R = up(R * (1 + 1e-16));
    }
    [[nodiscard]] Ball zBall() const { Ball z(2); z.a[0] = Interval(c); z.a[1] = Interval(1); return z; }
    [[nodiscard]] double norm(const Pair& p) const { return addUp(D.norm(p.e), mulUp(R, D.norm(p.o))); }
    [[nodiscard]] Pair add(const Pair& p, const Pair& q) const { return {D.add(p.e, q.e), D.add(p.o, q.o)}; }
    [[nodiscard]] Pair sub(const Pair& p, const Pair& q) const { return {D.sub(p.e, q.e), D.sub(p.o, q.o)}; }
    [[nodiscard]] Pair scale(const Pair& p, Interval s) const { return {D.scale(p.e, s), D.scale(p.o, s)}; }
    [[nodiscard]] Pair even(const Ball& b) const { return {b, Ball::constant(Interval(0), 1)}; }
    [[nodiscard]] Pair x() const { return {Ball::constant(Interval(0), 1), Ball::constant(Interval(1), 1)}; }
    [[nodiscard]] Pair mul(const Pair& p, const Pair& q) const {
        return {D.add(D.mul(p.e, q.e), D.mul(zBall(), D.mul(p.o, q.o))), D.add(D.mul(p.e, q.o), D.mul(p.o, q.e))};
    }
    // Adds an error of pair norm at most E.
    void addError(Pair& p, double E) const {
        p.e.err = addUp(p.e.err, E);
        p.o.err = addUp(p.o.err, up(E / R));
    }
    // F(Y) (derivative: F'(Y), the w-derivative), F a series in w with an error ball. Needs ||Y - c|| < rho.
    [[nodiscard]] Pair compose(const Ball& F, const Pair& Y, bool derivative = false) const {
        Pair Ym = Y;
        Ym.e = D.sub(Y.e, Ball::constant(Interval(c), 1));
        const double r0 = norm(Ym);
        if (!(r0 < D.rho)) throw std::domain_error("certify: pair composition leaves the disk (" + std::to_string(r0) + ")");
        const std::size_t n = F.a.size();
        const auto coefficient = [&](std::size_t k) {
            if (!derivative) return k < n ? F.a[k] : Interval(0);
            return k + 1 < n ? F.a[k + 1] * Interval(double(k + 1)) : Interval(0);
        };
        const std::size_t degree = derivative ? (n > 1 ? n - 1 : 1) : n;
        Pair r = even(Ball::constant(coefficient(degree - 1), 1));
        for (std::size_t k = degree - 1; k-- > 0;) {
            r = mul(r, Ym);
            r.e = D.add(r.e, Ball::constant(coefficient(k), 1));
        }
        if (F.err > 0) {
            // ||E o Y|| <= ||E||; ||E' o Y|| <= ||E|| sup_n n r0^(n-1) / rho^n (binomialSup with k = 1).
            const double E = derivative ? up(F.err * binomialSup(1, r0 / D.rho) / D.rho) : F.err;
            addError(r, E);
        }
        return r;
    }
};

}  // namespace dynsyslab::core::certify
