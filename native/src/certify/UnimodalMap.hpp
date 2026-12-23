#pragma once
// Interval evaluation of the even unimodal map f = R F of the certified universal jets, F(x) = psi(x^2), psi(z) = 1 + z phi(z - c),
// f(x) = F(F(s x)) / s, s = F(1): f(x) = Phi(x^2) with Phi(z) = psi(psi(s^2 z)^2) / s. phi is a series ball in w = z - c on the
// disk |w| < rho (certify/BallSeries.hpp). Every function takes an interval and returns an enclosure of the exact range.
// Also the interface MapEval, which is all the class-M landing computation (ClassM.hpp) needs of a map.
#include "Certificates.hpp"

#include <stdexcept>

namespace dynsyslab::core::certify {

// The k-th w-derivative of a series ball at an interval point w, |w| < rho: the polynomial part exactly, the error ball by
// the Cauchy bound ||E|| k! binomialSup(k, |w| / rho) / rho^k (as in CertifiedConeSecond.cpp).
inline Interval derivativeAt(const Disk& D, const Ball& f, int k, Interval w) {
    Interval r(0);
    for (std::size_t i = f.a.size(); i-- > std::size_t(k);) {
        double m = 1; for (int j = 0; j < k; ++j) m *= double(i - std::size_t(j));   // exact: small integers
        r = r * w + f.a[i] * Interval(m);
    }
    double fact = 1; for (int j = 2; j <= k; ++j) fact *= j;
    if (f.err == 0) return r;
    return r + Interval(DD(0), up(mulUp(mulUp(f.err, fact), binomialSup(k, w.mag() / D.rho)) / D.weightLow(std::size_t(k))));
}

struct MapJets { Interval value, d1, d2; };   // f, f', f'' over an interval of x

// An even map f(x) = Phi(x^2) on an interval, as the landing computation uses it. Phi is evaluated on z = x^2 >= 0 directly so that
// no quotient by x is needed near the critical point.
class MapEval {
public:
    virtual ~MapEval() = default;
    [[nodiscard]] virtual MapJets jets(Interval x) const = 0;         // f, f', f'' over x (an interval of x)
    [[nodiscard]] virtual Interval phi(Interval z) const = 0;         // Phi(z) = f(sqrt z)
    [[nodiscard]] virtual Interval phiPrime(Interval z) const = 0;    // dPhi/dz, so that f'(x) = 2 x Phi'(x^2)
};

class UnimodalMap final : public MapEval {
public:
    UnimodalMap(const Disk& D, Ball phi, double c) : D_(D), phi_(std::move(phi)), c_(c) {
        s_ = psi(0, Interval(1));
        s2_ = s_ * s_;
        inverseS_ = inverse(s_);
    }
    // psi^(k)(z), k = 0, 1, 2: psi = 1 + z phi(w), psi' = phi + z phi', psi'' = 2 phi' + z phi''.
    [[nodiscard]] Interval psi(int k, Interval z) const {
        const Interval w = z - Interval(c_);
        if (k == 0) return Interval(1) + z * derivativeAt(D_, phi_, 0, w);
        if (k == 1) return derivativeAt(D_, phi_, 0, w) + z * derivativeAt(D_, phi_, 1, w);
        if (k == 2) return Interval(2) * derivativeAt(D_, phi_, 1, w) + z * derivativeAt(D_, phi_, 2, w);
        throw std::invalid_argument("UnimodalMap::psi: k <= 2");
    }
    [[nodiscard]] Interval scale() const { return s_; }
    [[nodiscard]] MapJets jets(Interval x) const override {
        const Interval z1 = s2_ * (x * x), dz = Interval(2) * s2_ * x;   // z1 = s^2 x^2, dz1/dx
        const Interval a = psi(0, z1), t1 = psi(1, z1), da = t1 * dz, dda = psi(2, z1) * dz * dz + t1 * Interval(2) * s2_;
        const Interval q = a * a, dq = Interval(2) * a * da;             // q = a^2, dq/dx
        const Interval b0 = psi(0, q), b1 = psi(1, q), b2 = psi(2, q);
        MapJets r;
        r.value = b0 * inverseS_;
        r.d1 = b1 * dq * inverseS_;
        r.d2 = (b2 * dq * dq + b1 * (Interval(2) * da * da + Interval(2) * a * dda)) * inverseS_;
        return r;
    }
    [[nodiscard]] Interval phi(Interval z) const override {
        const Interval a = psi(0, s2_ * z);
        return psi(0, a * a) * inverseS_;
    }
    [[nodiscard]] Interval phiPrime(Interval z) const override {
        const Interval z1 = s2_ * z, a = psi(0, z1);
        return psi(1, a * a) * Interval(2) * a * psi(1, z1) * s2_ * inverseS_;
    }
    // Enclosure of psi' over z in [0, 1] (pieces of width 1 / pieces): its upper end < 0 is "F' != 0 on (0, 1]" (psiPrimeMax of
    // MisiurewiczCheck), its lower end is the Lipschitz constant of F near 0 that an explicit trapping interval needs.
    [[nodiscard]] Interval psiPrimeRange(int pieces = 1024) const {
        double lo = 1e300, hi = -1e300;
        for (int i = 0; i < pieces; ++i) {
            const Interval p = psi(1, Interval(double(i) / pieces, double(i + 1) / pieces));
            lo = std::min(lo, p.lower()); hi = std::max(hi, p.upper());
        }
        return Interval(lo, hi);
    }

private:
    const Disk& D_;
    Ball phi_;
    double c_;
    Interval s_, s2_, inverseS_;
};

}  // namespace dynsyslab::core::certify
