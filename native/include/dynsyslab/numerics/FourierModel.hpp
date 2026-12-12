#pragma once
// Fourier models: rigorous enclosures of functions sum_j c_j e^{i j t / 2} (frequencies in Z/2, so 2 pi-periodic functions use
// even j and 2 pi-antiperiodic ones odd j) in the weighted space l^1_rho with norm ||c|| = sum_j |c_j| rho^{|j|}, rho >= 1.
// A model is a trigonometric polynomial with complex interval coefficients plus an error ball: the function lies within
// `error` (in that norm) of some polynomial with coefficients in the intervals. l^1_rho is a Banach algebra under convolution
// (pointwise products of functions), so products, and power series such as exp(i phi), carry the error balls rigorously; the
// high modes a truncation drops go into the error ball. (Analogue of Taylor models, Makino & Berz 2003, Int. J. Pure Appl.
// Math. 4:379; Fourier-space rigorous numerics as in Hungria, Lessard & Mireles James 2016, Math. Comp. 85:1427, and van den
// Berg & Lessard 2015, Notices AMS 62:1057.)
#include <dynsyslab/numerics/Interval.hpp>

#include <complex>
#include <vector>

namespace dynsyslab::numerics {

struct CInterval {
    Interval re{}, im{};
    CInterval() = default;
    CInterval(Interval r, Interval i = Interval(0)) : re(r), im(i) {}   // NOLINT: a real interval is a complex one
    [[nodiscard]] double magUpper() const;    // an upper bound of |z| over the box
    [[nodiscard]] std::complex<double> mid() const { return {re.mid(), im.mid()}; }
};
CInterval operator+(const CInterval& a, const CInterval& b);
CInterval operator-(const CInterval& a, const CInterval& b);
CInterval operator-(const CInterval& a);
CInterval operator*(const CInterval& a, const CInterval& b);
CInterval operator/(const CInterval& a, const CInterval& b);
CInterval conj(const CInterval& a);
CInterval& operator+=(CInterval& a, const CInterval& b);

// Upper bound of x + y, x * y, ... for nonnegative doubles (rounded up).
double addUp(double x, double y);
double mulUp(double x, double y);

struct FourierModel {
    double rho{1};                    // the weight base: weight of index j is rho^{|j|}
    int degree{};                     // coefficients for j = -degree..degree (index j + degree)
    std::vector<CInterval> c;
    double error{};                   // radius of the error ball (upper bound)
    FourierModel() = default;
    FourierModel(double rho, int degree);   // the zero model
    [[nodiscard]] CInterval at(int j) const { return std::abs(j) <= degree ? c[std::size_t(j + degree)] : CInterval(); }
    CInterval& operator[](int j) { return c[std::size_t(j + degree)]; }
    [[nodiscard]] double norm() const;                 // upper bound of ||f||, polynomial plus error
    [[nodiscard]] double polynomialNorm() const;       // upper bound of the polynomial part's norm
    [[nodiscard]] FourierModel truncated(int newDegree) const;   // dropped modes go into the error ball
};
// Upper bound of rho^{|j|}.
double weightUpper(double rho, int j);
double weightLower(double rho, int j);

FourierModel operator+(const FourierModel& a, const FourierModel& b);
FourierModel operator-(const FourierModel& a, const FourierModel& b);
FourierModel operator*(const CInterval& s, const FourierModel& a);
// Product truncated to `degree` (the dropped modes go into the error ball).
FourierModel multiply(const FourierModel& a, const FourierModel& b, int degree);
// exp(i sign phi) for phi with zero mean coefficient, by its power series to `terms` terms with the tail bounded by
// sum_{k > K} ||phi||^k / k!; products truncated to `degree`.
FourierModel expI(const FourierModel& phi, int sign, int degree, int terms);
// sin and cos of theta = theta_0 + phi (theta_0 the mean coefficient), truncated to `degree`.
void sinCos(const FourierModel& theta, int degree, int terms, FourierModel& sine, FourierModel& cosine);

// Banach-algebra bounds: ||cos(x + h) - cos x|| <= ||cos x|| (cosh r - 1) + ||sin x|| sinh r for ||h|| <= r, and the same with
// sin and cos exchanged (upper bounds).
double cosDifferenceBound(double normCos, double normSin, double r);
double sinDifferenceBound(double normSin, double normCos, double r);

}  // namespace dynsyslab::numerics
