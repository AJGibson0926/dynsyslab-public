#pragma once
// One coordinate's factors of a product term (ExpansionDictionary.hpp) and their derivatives (NIST DLMF ch. 18.9).
#include <dynsyslab/core/BasisFunctions.hpp>

#include <cmath>
#include <cstddef>
#include <string>

namespace dynsyslab::core::detail {

// The factor of order n along `axis` at the normalized coordinate x.
inline double productFactor(const std::string& kind, std::size_t axis, std::size_t n, double x) {
    if (kind == "monomial") return n ? std::pow(x, double(n)) : 1.0;
    if (kind == "chebyshev") return basis::chebyshev(n, x);
    if (kind == "laguerre") return basis::laguerre(n, x);
    if (kind == "hermite" || axis == 1) return basis::hermiteFunction(n, x);
    constexpr double pi = 3.14159265358979323846;   // fourier_hermite along its angle
    if (n == 0) return 1 / std::sqrt(2 * pi);
    const auto k = double((n + 1) / 2);
    return (n % 2 ? std::cos(k * x) : std::sin(k * x)) / std::sqrt(pi);
}

inline double productFactorDerivative(const std::string& kind, std::size_t axis, std::size_t n, double x) {
    if (kind == "hermite" || (kind == "fourier_hermite" && axis == 1))
        return (n ? std::sqrt(double(n) / 2) * basis::hermiteFunction(n - 1, x) : 0.0)
            - std::sqrt(double(n + 1) / 2) * basis::hermiteFunction(n + 1, x);
    if (!n) return 0.0;
    if (kind == "fourier_hermite") {
        const auto k = double((n + 1) / 2);
        return k * (n % 2 ? -std::sin(k * x) : std::cos(k * x)) / std::sqrt(3.14159265358979323846);
    }
    if (kind == "monomial") return double(n) * std::pow(x, double(n - 1));
    if (kind == "chebyshev") {  // n U_{n-1}
        double a = 1, b = 2 * x;
        for (std::size_t j = 2; j < n; ++j) { const double next = 2 * x * b - a; a = b; b = next; }
        return double(n) * (n == 1 ? 1.0 : b);
    }
    double derivative = 0;  // Laguerre: L_n' = L_{n-1}' - L_{n-1}
    for (std::size_t j = 0; j < n; ++j) derivative -= basis::laguerre(j, x);
    return derivative;
}

// The factors of every order below `count` at x, and their derivatives when `slope` is not null: one recurrence for all.
inline void productFactors(const std::string& kind, std::size_t axis, double x, std::size_t count, double* value, double* slope) {
    if (kind == "monomial") {
        value[0] = 1;
        for (std::size_t n = 1; n < count; ++n) value[n] = value[n - 1] * x;
        if (slope) { slope[0] = 0; for (std::size_t n = 1; n < count; ++n) slope[n] = double(n) * value[n - 1]; }
        return;
    }
    if (kind == "chebyshev") {
        value[0] = 1;
        if (count > 1) value[1] = x;
        for (std::size_t n = 2; n < count; ++n) value[n] = 2 * x * value[n - 1] - value[n - 2];
        if (slope) {   // T_n' = n U_{n-1}
            slope[0] = 0;
            double before = 0, u = 1;   // U_{-1}, U_0
            for (std::size_t n = 1; n < count; ++n) { slope[n] = double(n) * u; const double next = 2 * x * u - before; before = u; u = next; }
        }
        return;
    }
    for (std::size_t n = 0; n < count; ++n) {
        value[n] = productFactor(kind, axis, n, x);
        if (slope) slope[n] = productFactorDerivative(kind, axis, n, x);
    }
}

}  // namespace dynsyslab::core::detail
