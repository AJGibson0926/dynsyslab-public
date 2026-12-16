#pragma once
#include <algorithm>
#include <complex>
#include <cstddef>
#include <vector>
namespace dynsyslab::core::detail {
// Shared scalar evaluation kernel; same operation ordering as the historical
// SINDy evaluator. Fitting and runtime representations do not duplicate it.

// The powers 1, z, z^2, ... of every normalized coordinate, to the largest exponent a table of monomials uses. Each is the
// one before times z, so a monomial read from here has the same bits as one multiplied out term by term, but a table of N
// terms to order p costs N + p multiplications per coordinate instead of N p: an eigenfunction to order 30 has about a
// thousand terms, and a controller evaluates it at every step.
class CoordinatePowers {
public:
    CoordinatePowers(std::size_t dimension, std::size_t features, const std::vector<std::size_t>& exponents,
                     const std::vector<double>& center, const std::vector<double>& scale, const double* q)
        : width_(1 + (features ? *std::max_element(exponents.begin(), exponents.begin() + std::ptrdiff_t(features * dimension)) : 0)),
          powers_(dimension * width_, 1.) {
        for (std::size_t a = 0; a < dimension; ++a) {
            const double z = (q[a] - center[a]) / scale[a];
            for (std::size_t e = 1; e < width_; ++e) powers_[a * width_ + e] = powers_[a * width_ + e - 1] * z;
        }
    }
    double operator()(std::size_t axis, std::size_t exponent) const { return powers_[axis * width_ + exponent]; }

private:
    std::size_t width_;
    std::vector<double> powers_;
};

// The values (outputs) and gradients (outputs x dimension) at q of several combinations of one table of monomials, whose
// coefficients are outputs x features: every monomial is formed once for all of them.
inline std::vector<std::complex<double>>
polynomialValues(std::size_t dimension, std::size_t features,
                 const std::vector<std::size_t> &exponents, const std::vector<double> &center,
                 const std::vector<double> &scale, const std::complex<double> *coefficients,
                 std::size_t outputs, const double *q) {
    const CoordinatePowers power(dimension, features, exponents, center, scale, q);
    std::vector<std::complex<double>> result(outputs);
    for (std::size_t f = 0; f < features; ++f) {
        double monomial = 1.;
        for (std::size_t a = 0; a < dimension; ++a)
            monomial *= power(a, exponents[f * dimension + a]);
        for (std::size_t r = 0; r < outputs; ++r)
            result[r] += coefficients[r * features + f] * monomial;
    }
    return result;
}
inline std::vector<std::complex<double>>
polynomialGradients(std::size_t dimension, std::size_t features,
                    const std::vector<std::size_t> &exponents, const std::vector<double> &center,
                    const std::vector<double> &scale, const std::complex<double> *coefficients,
                    std::size_t outputs, const double *q) {
    const CoordinatePowers power(dimension, features, exponents, center, scale, q);
    std::vector<std::complex<double>> result(outputs * dimension);
    for (std::size_t f = 0; f < features; ++f)
        for (std::size_t d = 0; d < dimension; ++d) {
            const auto count = exponents[f * dimension + d];
            if (!count)
                continue;
            double derivative = double(count) / scale[d];
            for (std::size_t a = 0; a < dimension; ++a)
                derivative *= power(a, exponents[f * dimension + a] - (a == d ? 1 : 0));
            for (std::size_t r = 0; r < outputs; ++r)
                result[r * dimension + d] += coefficients[r * features + f] * derivative;
        }
    return result;
}
} // namespace dynsyslab::core::detail
