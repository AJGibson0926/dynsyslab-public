// Complex Taylor models on the unit polydisc (ComplexTaylorModel.hpp).
#include <dynsyslab/core/ComplexTaylorModel.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace dynsyslab::core {
namespace {
using numerics::CInterval;
using numerics::Interval;
using Complex = std::complex<double>;

constexpr double kU = 1.1102230246251565e-16;   // unit roundoff 2^-53
// Every bound below is a sum of nonnegative doubles computed in round-to-nearest. A sum of n such terms has relative error
// at most n u (Higham 2002, eq. 3.4); n stays below 1e6 here, so multiplying by kSafe makes each bound an upper bound.
constexpr double kSafe = 1 + 1e-9;

double modulus(Complex c) { return std::hypot(c.real(), c.imag()) * (1 + 4 * kU); }
double gammaN(double n) { const double nu = n * kU; return nu / (1 - nu); }
Complex mul(Complex a, Complex b) {
    return {a.real() * b.real() - a.imag() * b.imag(), a.real() * b.imag() + a.imag() * b.real()};
}
void requireSameShape(const CTM& a, const CTM& b) {
    if (a.degree() != b.degree() || a.paramDegree() != b.paramDegree())
        throw std::invalid_argument("complex Taylor model: operands of different degrees");
}
// Bound on |s - mid(s)| and |mid(s)| for a complex interval scalar.
struct Scalar { Complex mid; double rad, mag; };
Scalar scalar(const CInterval& s) {
    const Complex m = s.mid();
    return {m, numerics::radius(s), modulus(m)};
}
}  // namespace

ComplexTaylorModel::ComplexTaylorModel(int degree, int paramDegree)
    : degree_(degree), paramDegree_(paramDegree), zSize_(std::size_t(degree + 1) * std::size_t(degree + 2) / 2) {
    if (degree < 0 || paramDegree < 0 || degree > 200 || paramDegree > 8)
        throw std::invalid_argument("complex Taylor model: degree out of range");
    c_.assign(zSize_ * std::size_t(paramDegree + 1), Complex(0));
}

CTM ComplexTaylorModel::constant(int degree, int paramDegree, Complex c, double radius) {
    CTM out(degree, paramDegree);
    out.c_[0] = c;
    out.error = radius;
    return out;
}

CTM ComplexTaylorModel::constant(int degree, int paramDegree, const CInterval& c) {
    const Scalar s = scalar(c);
    return constant(degree, paramDegree, s.mid, s.rad);
}

CTM ComplexTaylorModel::variable(int degree, int paramDegree, int which, Complex center, Complex scale) {
    CTM out(degree, paramDegree);
    out.c_[0] = center;
    if (which == 0 || which == 1) {
        if (degree < 1) throw std::invalid_argument("complex Taylor model: a state variable needs degree >= 1");
        out.c_[out.index(which == 0 ? 1 : 0, which == 1 ? 1 : 0, 0)] = scale;
    } else if (which == 2) {
        if (paramDegree < 1) out.error = modulus(scale);   // the parameter's range goes into the remainder
        else out.c_[out.index(0, 0, 1)] = scale;
    } else {
        throw std::invalid_argument("complex Taylor model: variable index is 0 (z1), 1 (z2) or 2 (p)");
    }
    return out;
}

std::size_t ComplexTaylorModel::index(int i, int j, int l) const {
    const int t = i + j;
    if (i < 0 || j < 0 || t > degree_ || l < 0 || l > paramDegree_) throw std::out_of_range("complex Taylor model: monomial");
    return std::size_t(l) * zSize_ + std::size_t(t) * std::size_t(t + 1) / 2 + std::size_t(j);
}

double ComplexTaylorModel::l1Norm() const {
    double s = 0;
    for (const auto& c : c_) s += modulus(c);
    return s * kSafe;
}
double ComplexTaylorModel::supBound() const { return (l1Norm() + error) * kSafe; }
double ComplexTaylorModel::nonConstantNorm() const {
    double s = 0;
    for (std::size_t k = 1; k < c_.size(); ++k) s += modulus(c_[k]);
    return s * kSafe;
}
double ComplexTaylorModel::gradedNorm(int t, int l) const {
    double s = 0;
    const std::size_t base = std::size_t(l) * zSize_ + std::size_t(t) * std::size_t(t + 1) / 2;
    for (int j = 0; j <= t; ++j) s += modulus(c_[base + std::size_t(j)]);
    return s * kSafe;
}

CInterval ComplexTaylorModel::evaluate(Complex z1, Complex z2, Complex p) const {
    if (std::abs(z1) > 1 || std::abs(z2) > 1 || std::abs(p) > 1)
        throw std::domain_error("complex Taylor model: evaluation point outside the unit polydisc");
    std::vector<CInterval> p1(std::size_t(degree_) + 1, CInterval(1.0)), p2 = p1, pp(std::size_t(paramDegree_) + 1, CInterval(1.0));
    for (int k = 1; k <= degree_; ++k) { p1[k] = p1[k - 1] * CInterval(z1); p2[k] = p2[k - 1] * CInterval(z2); }
    for (int k = 1; k <= paramDegree_; ++k) pp[k] = pp[k - 1] * CInterval(p);
    CInterval sum(0.0);
    for (int l = 0; l <= paramDegree_; ++l)
        for (int t = 0; t <= degree_; ++t)
            for (int j = 0; j <= t; ++j) {
                const Complex c = c_[index(t - j, j, l)];
                if (c != Complex(0)) sum += CInterval(c) * p1[t - j] * p2[j] * pp[l];
            }
    return sum + numerics::disc(0, error);
}

CInterval ComplexTaylorModel::range() const {
    return CInterval(c_[0]) + numerics::disc(0, (nonConstantNorm() + error) * kSafe);
}

CTM operator+(const CTM& a, const CTM& b) {
    requireSameShape(a, b);
    CTM out(a.degree(), a.paramDegree());
    auto& c = out.coefficients();
    for (std::size_t k = 0; k < c.size(); ++k) c[k] = a.coefficients()[k] + b.coefficients()[k];
    // each real component of a sum is rounded once: |error| <= u (|re| + |im|) <= 1.5 u |c|
    out.error = (a.error + b.error + 1.5 * kU * out.l1Norm()) * kSafe;
    return out;
}

CTM operator-(const CTM& a) {
    CTM out = a;
    for (auto& c : out.coefficients()) c = -c;
    return out;
}

CTM operator-(const CTM& a, const CTM& b) { return a + (-b); }

CTM operator*(const CInterval& s, const CTM& a) {
    const Scalar k = scalar(s);
    CTM out(a.degree(), a.paramDegree());
    auto& c = out.coefficients();
    for (std::size_t m = 0; m < c.size(); ++m) c[m] = mul(k.mid, a.coefficients()[m]);
    const double na = a.l1Norm();
    // s (P + E) = mid P + (s - mid) P + s E; the products mid * c_m are rounded with |error| <= 3 u |mid| |c_m|.
    out.error = ((k.mag + k.rad) * a.error + k.rad * na + 3 * kU * k.mag * na) * kSafe;
    return out;
}

CTM operator+(const CTM& a, const CInterval& s) {
    const Scalar k = scalar(s);
    CTM out = a;
    out.coefficients()[0] += k.mid;
    out.error = (a.error + k.rad + 1.5 * kU * modulus(out.coefficients()[0])) * kSafe;
    return out;
}

CTM operator*(const CTM& a, const CTM& b) {
    requireSameShape(a, b);
    const int d = a.degree(), dp = a.paramDegree();
    const std::size_t Z = a.zSize();
    CTM out(d, dp);
    auto& o = out.coefficients();
    std::vector<double> S(o.size(), 0.0), am(a.size()), bm(b.size());
    for (std::size_t k = 0; k < a.size(); ++k) { am[k] = std::abs(a.coefficients()[k]); bm[k] = std::abs(b.coefficients()[k]); }
    std::vector<double> Na(std::size_t(d + 1) * std::size_t(dp + 1)), Nb(Na.size());
    for (int l = 0; l <= dp; ++l)
        for (int t = 0; t <= d; ++t) { Na[std::size_t(l) * (d + 1) + t] = a.gradedNorm(t, l); Nb[std::size_t(l) * (d + 1) + t] = b.gradedNorm(t, l); }
    const Complex* A = a.coefficients().data();
    const Complex* B = b.coefficients().data();
    double truncation = 0;
    for (int l1 = 0; l1 <= dp; ++l1)
        for (int l2 = 0; l2 <= dp; ++l2)
            for (int t1 = 0; t1 <= d; ++t1) {
                const double na = Na[std::size_t(l1) * (d + 1) + t1];
                if (na == 0) continue;
                for (int t2 = 0; t2 <= d; ++t2) {
                    const double nb = Nb[std::size_t(l2) * (d + 1) + t2];
                    if (nb == 0) continue;
                    if (l1 + l2 > dp || t1 + t2 > d) { truncation += na * nb; continue; }   // |product| <= na nb on the polydisc
                    const int t = t1 + t2;
                    const std::size_t baseO = std::size_t(l1 + l2) * Z + std::size_t(t) * std::size_t(t + 1) / 2;
                    const std::size_t baseA = std::size_t(l1) * Z + std::size_t(t1) * std::size_t(t1 + 1) / 2;
                    const std::size_t baseB = std::size_t(l2) * Z + std::size_t(t2) * std::size_t(t2 + 1) / 2;
                    for (int j1 = 0; j1 <= t1; ++j1) {
                        const double ma = am[baseA + j1];
                        if (ma == 0) continue;
                        const double ar = A[baseA + j1].real(), ai = A[baseA + j1].imag();
                        Complex* out = o.data() + baseO + j1;
                        double* s = S.data() + baseO + j1;
                        const Complex* bb = B + baseB;
                        const double* mb = bm.data() + baseB;
                        for (int j2 = 0; j2 <= t2; ++j2) {
                            const double br = bb[j2].real(), bi = bb[j2].imag();
                            out[j2] += Complex(ar * br - ai * bi, ar * bi + ai * br);
                            s[j2] += ma * mb[j2];
                        }
                    }
                }
            }
    // Rounding: coefficient m is a sum of n_m <= (i+1)(j+1)(l+1) products; each product is rounded with |error| <= 3 u |a||b|
    // and the recursive sum adds at most gamma_{n_m} sum |a||b| per real component (Higham 2002, sec. 3.1).
    double rounding = 0;
    for (int l = 0; l <= dp; ++l)
        for (int t = 0; t <= d; ++t)
            for (int j = 0; j <= t; ++j) {
                const std::size_t m = std::size_t(l) * Z + std::size_t(t) * std::size_t(t + 1) / 2 + j;
                if (S[m] == 0) continue;
                const double n = double((t - j + 1) * (j + 1) * (l + 1));
                rounding += (3 * kU + 1.5 * gammaN(n)) * S[m];
            }
    const double na = a.l1Norm(), nb = b.l1Norm();
    out.error = (truncation + rounding + na * b.error + a.error * nb + a.error * b.error) * kSafe;
    return out;
}

void sinCos(const CTM& x, CTM& sine, CTM& cosine) {
    const int d = x.degree(), dp = x.paramDegree();
    const Complex c0 = x.coefficients()[0];
    CTM delta = x;
    delta.coefficients()[0] = 0;
    const double r = delta.supBound();
    const CInterval sc = numerics::sin(CInterval(c0)), cc = numerics::cos(CInterval(c0));
    const double bound = std::max(sc.magUpper(), cc.magUpper());
    // Terms of degree above d + dp are all truncated, so the series stops there at the latest; it stops earlier once the
    // terms fall below 1e-25 (the tail bound below then adds about that much to the remainder).
    int K = d + dp;
    double term = 1;   // r^k / k!
    for (int k = 1; k <= d + dp; ++k) {
        term = term * r / k;
        if (term * bound < 1e-25) { K = k; break; }
    }
    // tail: sum_{k > K} r^k / k! <= r^{K+1} / (K+1)! / (1 - r / (K+2))
    double t = 1;
    for (int k = 1; k <= K + 1; ++k) t = t * r / k * (1 + 4 * kU);
    if (!(r < K + 2)) throw std::domain_error("complex Taylor model: sin/cos of a model with too large a range");
    const double tail = t / (1 - r / (K + 2)) * kSafe * bound;
    sine = CTM::constant(d, dp, sc);
    cosine = CTM::constant(d, dp, cc);
    CTM power = delta;
    Interval inv(1);
    for (int k = 1; k <= K; ++k) {
        inv = inv / Interval(double(k));
        // derivatives of sin at c0: sin, cos, -sin, -cos; of cos: cos, -sin, -cos, sin
        const CInterval ds = k % 4 == 0 ? sc : k % 4 == 1 ? cc : k % 4 == 2 ? -sc : -cc;
        const CInterval dc = k % 4 == 0 ? cc : k % 4 == 1 ? -sc : k % 4 == 2 ? -cc : sc;
        sine = sine + (inv * ds) * power;
        cosine = cosine + (inv * dc) * power;
        if (k < K) power = power * delta;
    }
    sine.error = (sine.error + tail) * kSafe;
    cosine.error = (cosine.error + tail) * kSafe;
}

CTM compose(const CTM& outer, const CTM& w1, const CTM& w2) {
    requireSameShape(outer, w1);
    requireSameShape(outer, w2);
    if (!(w1.supBound() <= 1) || !(w2.supBound() <= 1))
        throw std::domain_error("complex Taylor model: composition argument leaves the unit polydisc (sup bounds " +
                                std::to_string(w1.supBound()) + ", " + std::to_string(w2.supBound()) + ")");
    const int d = outer.degree(), dp = outer.paramDegree();
    std::vector<CTM> pw2(std::size_t(d) + 1);
    pw2[0] = CTM::constant(d, dp, Complex(1));
    for (int j = 1; j <= d; ++j) pw2[j] = pw2[j - 1] * w2;
    const CTM p = CTM::variable(d, dp, 2);
    CTM result(d, dp), pl = CTM::constant(d, dp, Complex(1));
    for (int l = 0; l <= dp; ++l) {
        CTM acc(d, dp);
        for (int i = d; i >= 0; --i) {
            CTM inner(d, dp);
            for (int j = 0; i + j <= d; ++j) {
                const Complex q = outer.coefficient(i, j, l);
                if (q != Complex(0)) inner = inner + CInterval(q) * pw2[j];
            }
            acc = i == d ? inner : acc * w1 + inner;
        }
        result = result + (l == 0 ? acc : pl * acc);
        if (l < dp) pl = pl * p;
    }
    result.error = (result.error + outer.error) * kSafe;
    return result;
}

CTM truncated(const CTM& a, int degree) {
    CTM out = a;
    double dropped = 0;
    for (int l = 0; l <= a.paramDegree(); ++l)
        for (int t = degree + 1; t <= a.degree(); ++t)
            for (int j = 0; j <= t; ++j) {
                auto& c = out.coefficient(t - j, j, l);
                dropped += modulus(c);
                c = 0;
            }
    out.error = (a.error + dropped) * kSafe;
    return out;
}

}  // namespace dynsyslab::core
