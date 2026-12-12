// Fourier models in weighted l^1 (numerics/FourierModel.hpp).
#include <dynsyslab/numerics/FourierModel.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::numerics {

double addUp(double x, double y) { return roundUp(x + y); }
double mulUp(double x, double y) { return roundUp(x * y); }

double CInterval::magUpper() const {
    const double r = re.mag(), i = im.mag();
    return roundUp(std::sqrt(addUp(mulUp(r, r), mulUp(i, i))));   // sqrt is correctly rounded
}
CInterval operator+(const CInterval& a, const CInterval& b) { return {a.re + b.re, a.im + b.im}; }
CInterval operator-(const CInterval& a, const CInterval& b) { return {a.re - b.re, a.im - b.im}; }
CInterval operator-(const CInterval& a) { return {-a.re, -a.im}; }
CInterval operator*(const CInterval& a, const CInterval& b) { return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re}; }
CInterval operator/(const CInterval& a, const CInterval& b) {
    const Interval d = b.re * b.re + b.im * b.im;
    return {(a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d};
}
CInterval conj(const CInterval& a) { return {a.re, -a.im}; }
CInterval& operator+=(CInterval& a, const CInterval& b) { return a = a + b; }

double weightUpper(double rho, int j) {
    Interval w(1);
    for (int k = 0; k < std::abs(j); ++k) w = w * Interval(rho);
    return w.hi;
}
double weightLower(double rho, int j) {
    Interval w(1);
    for (int k = 0; k < std::abs(j); ++k) w = w * Interval(rho);
    return w.lo;
}

FourierModel::FourierModel(double r, int d) : rho(r), degree(d), c(std::size_t(2 * d + 1)) {
    if (!(r >= 1) || d < 0) throw std::invalid_argument("Fourier model: rho >= 1 and degree >= 0");
}

double FourierModel::polynomialNorm() const {
    double sum = c[std::size_t(degree)].magUpper();
    Interval w(1);
    for (int j = 1; j <= degree; ++j) {
        w = w * Interval(rho);
        sum = addUp(sum, mulUp(addUp(c[std::size_t(degree + j)].magUpper(), c[std::size_t(degree - j)].magUpper()), w.hi));
    }
    return sum;
}
double FourierModel::norm() const { return addUp(polynomialNorm(), error); }

FourierModel FourierModel::truncated(int d) const {
    if (d >= degree) {
        FourierModel out(rho, d);
        for (int j = -degree; j <= degree; ++j) out[j] = at(j);
        out.error = error;
        return out;
    }
    FourierModel out(rho, d);
    for (int j = -d; j <= d; ++j) out[j] = at(j);
    double dropped = error;
    Interval w(1);
    for (int j = 1; j <= degree; ++j) {
        w = w * Interval(rho);
        if (j > d) dropped = addUp(dropped, mulUp(addUp(at(j).magUpper(), at(-j).magUpper()), w.hi));
    }
    out.error = dropped;
    return out;
}

FourierModel operator+(const FourierModel& a, const FourierModel& b) {
    FourierModel out(a.rho, std::max(a.degree, b.degree));
    for (int j = -out.degree; j <= out.degree; ++j) out[j] = a.at(j) + b.at(j);
    out.error = addUp(a.error, b.error);
    return out;
}
FourierModel operator-(const FourierModel& a, const FourierModel& b) {
    FourierModel out(a.rho, std::max(a.degree, b.degree));
    for (int j = -out.degree; j <= out.degree; ++j) out[j] = a.at(j) - b.at(j);
    out.error = addUp(a.error, b.error);
    return out;
}
FourierModel operator*(const CInterval& s, const FourierModel& a) {
    FourierModel out(a.rho, a.degree);
    for (int j = -a.degree; j <= a.degree; ++j) out[j] = s * a.at(j);
    out.error = mulUp(s.magUpper(), a.error);
    return out;
}

FourierModel multiply(const FourierModel& a, const FourierModel& b, int degree) {
    FourierModel full(a.rho, a.degree + b.degree);
    for (int i = -a.degree; i <= a.degree; ++i) {
        const CInterval ai = a.at(i);
        if (ai.re.lo == 0 && ai.re.hi == 0 && ai.im.lo == 0 && ai.im.hi == 0) continue;
        for (int j = -b.degree; j <= b.degree; ++j) full[i + j] += ai * b.at(j);
    }
    const double na = a.polynomialNorm(), nb = b.polynomialNorm();
    full.error = addUp(addUp(mulUp(na, b.error), mulUp(a.error, nb)), mulUp(a.error, b.error));
    return full.truncated(degree);
}

FourierModel expI(const FourierModel& phi, int sign, int degree, int terms) {
    FourierModel result(phi.rho, degree), term(phi.rho, 0);
    result[0] = CInterval(Interval(1));
    term[0] = CInterval(Interval(1));
    const FourierModel iphi = CInterval(Interval(0), Interval(double(sign))) * phi;
    for (int k = 1; k <= terms; ++k) {
        term = CInterval(Interval(1) / Interval(double(k))) * multiply(term, iphi, degree);
        result = result + term;
    }
    // Tail: sum_{k > K} x^k / k! <= x^{K+1} / (K+1)! / (1 - x / (K+2)).
    const double x = phi.norm();
    if (!(x < terms + 2)) throw std::runtime_error("Fourier model exp: too few terms for the norm");
    Interval tail(1);
    for (int k = 1; k <= terms + 1; ++k) tail = tail * Interval(x) / Interval(double(k));
    tail = tail / (Interval(1) - Interval(x) / Interval(double(terms + 2)));
    result.error = addUp(result.error, tail.hi);
    return result;
}

void sinCos(const FourierModel& theta, int degree, int terms, FourierModel& sine, FourierModel& cosine) {
    FourierModel phi = theta;
    const CInterval t0 = theta.at(0);
    phi[0] = CInterval();
    const FourierModel e = expI(phi, 1, degree, terms), f = expI(phi, -1, degree, terms);
    // e^{i t0} = e^{-Im t0} (cos Re t0 + i sin Re t0), e^{-i t0} = e^{Im t0} (cos Re t0 - i sin Re t0).
    const Interval c0 = cos(t0.re), s0 = sin(t0.re), up = exp(-t0.im), down = exp(t0.im);
    const CInterval ep{up * c0, up * s0}, em{down * c0, -(down * s0)};
    const FourierModel a = ep * e, b = em * f;
    const CInterval half(Interval(1) / Interval(2)), minusHalfI(Interval(0), -(Interval(1) / Interval(2)));
    cosine = half * (a + b);
    sine = minusHalfI * (a - b);
}

double cosDifferenceBound(double normCos, double normSin, double r) {
    const Interval er = exp(Interval(r)), emr = exp(-Interval(r));
    const Interval coshm1 = (er + emr) / Interval(2) - Interval(1), sinh = (er - emr) / Interval(2);
    return addUp(mulUp(normCos, std::max(0.0, coshm1.hi)), mulUp(normSin, std::max(0.0, sinh.hi)));
}
double sinDifferenceBound(double normSin, double normCos, double r) { return cosDifferenceBound(normSin, normCos, r); }

}  // namespace dynsyslab::numerics
