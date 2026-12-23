#pragma once
// Complex Taylor models on the closed unit polydisc |z1|, |z2|, |p| <= 1: a polynomial with complex double coefficients in
// two state variables (z1, z2), of total degree at most `degree`, times powers of a parameter variable p up to `paramDegree`,
// plus a remainder bound `error`. The model stands for every function f analytic on a neighbourhood of the closed polydisc with
//
//     |f(z1, z2, p) - poly(z1, z2, p)| <= error   at every point of the polydisc,
//
// so the remainder is a sup-norm (pointwise) bound, not a coefficient norm. The sup of the polynomial is bounded by the l1 norm
// of its coefficients, which makes the sup norm a Banach algebra on models: products, sums, scalar multiples, sin and cos and
// composition close on "polynomial + remainder" with rigorous bounds. Every floating-point rounding of a coefficient and every
// truncated term is swept into the remainder (rounding of dot products: Higham, Accuracy and Stability of Numerical
// Algorithms, 2nd ed., SIAM 2002, sec. 3.1; complex products: Brent, Percival & Zimmermann, Math. Comp. 76:1469, 2007).
//
// Method: Taylor models with floating-point coefficients and a rigorous remainder (Makino & Berz, Int. J. Pure Appl. Math.
// 4:379-456, 2003; Berz & Makino, Reliable Computing 4:361, 1998), here over complex polydiscs as in the analytic-norm
// arithmetic of Lanford (Bull. AMS 6:427, 1982) and van den Berg & Lessard (Notices AMS 62:1057, 2015). Unlike
// core/certify/BallSeries.hpp (one variable, weighted l1 remainder) the remainder here is pointwise, so that pointwise
// arguments (mean-value forms over complex boxes, as in the Lohner transport of core/ComplexPeriodMap.hpp) apply to it.
#include <dynsyslab/numerics/ComplexInterval.hpp>

#include <complex>
#include <cstddef>
#include <vector>

namespace dynsyslab::core {

class ComplexTaylorModel {
public:
    using Complex = std::complex<double>;

    ComplexTaylorModel() = default;
    ComplexTaylorModel(int degree, int paramDegree);   // the zero model

    // The constant c (+ a disc of the given radius, into the remainder).
    static ComplexTaylorModel constant(int degree, int paramDegree, Complex c, double radius = 0);
    static ComplexTaylorModel constant(int degree, int paramDegree, const numerics::CInterval& c);
    // center + scale * w, with w = z1 (which 0), z2 (1) or p (2).
    static ComplexTaylorModel variable(int degree, int paramDegree, int which, Complex center = 0, Complex scale = 1);

    [[nodiscard]] int degree() const { return degree_; }
    [[nodiscard]] int paramDegree() const { return paramDegree_; }
    [[nodiscard]] std::size_t size() const { return c_.size(); }
    [[nodiscard]] std::size_t zSize() const { return zSize_; }   // monomials in (z1, z2) of degree <= degree
    // Index of z1^i z2^j p^l (i + j <= degree, l <= paramDegree).
    [[nodiscard]] std::size_t index(int i, int j, int l = 0) const;
    [[nodiscard]] Complex coefficient(int i, int j, int l = 0) const { return c_[index(i, j, l)]; }
    Complex& coefficient(int i, int j, int l = 0) { return c_[index(i, j, l)]; }
    [[nodiscard]] const std::vector<Complex>& coefficients() const { return c_; }
    std::vector<Complex>& coefficients() { return c_; }

    double error{0};   // pointwise remainder bound on the closed unit polydisc

    [[nodiscard]] double l1Norm() const;             // sum of |coefficients|, rounded up: bounds sup |poly|
    [[nodiscard]] double supBound() const;           // l1Norm() + error: bounds sup |f|
    [[nodiscard]] double nonConstantNorm() const;    // l1 norm without the constant term
    // Enclosure of f at a point of the polydisc (the polynomial in complex interval arithmetic, widened by the remainder).
    [[nodiscard]] numerics::CInterval evaluate(Complex z1, Complex z2, Complex p = 0) const;
    // Enclosure of the range of f over the whole polydisc (constant term +- nonConstantNorm + error).
    [[nodiscard]] numerics::CInterval range() const;
    // Sum of |coefficients| of total (z1, z2)-degree t and p-degree l.
    [[nodiscard]] double gradedNorm(int t, int l) const;

private:
    int degree_{0}, paramDegree_{0};
    std::size_t zSize_{1};
    std::vector<Complex> c_;
};

using CTM = ComplexTaylorModel;

CTM operator+(const CTM& a, const CTM& b);
CTM operator-(const CTM& a, const CTM& b);
CTM operator-(const CTM& a);
CTM operator*(const CTM& a, const CTM& b);
CTM operator*(const numerics::CInterval& s, const CTM& a);   // scalar multiple; the box's width goes into the remainder
CTM operator+(const CTM& a, const numerics::CInterval& s);
// sin and cos of a model, by the Taylor series about its constant term; the tail is bounded by the series of sinh/cosh.
void sinCos(const CTM& x, CTM& sine, CTM& cosine);
// outer(w1, w2, p): composition with models whose values lie in the unit disc (checked; throws std::domain_error otherwise).
// The parameter p of `outer` is identified with the parameter p of the arguments. Rigorous when `outer` encloses a function
// analytic on the closed unit polydisc and w1, w2 enclose functions with values in it.
CTM compose(const CTM& outer, const CTM& w1, const CTM& w2);
// The same function with the terms of (z1, z2)-degree above `degree` moved into the remainder.
CTM truncated(const CTM& a, int degree);

}  // namespace dynsyslab::core
