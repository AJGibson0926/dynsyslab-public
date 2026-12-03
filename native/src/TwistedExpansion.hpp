#pragma once
// exp(h(E)) sum c_jt T_t(q) as one expansion per mode (PrincipalEigenfunctions.hpp): products of the coordinates
// q(x), times Re and Im of the twist exp(h) as two more coordinates, so a conjugate mode has conjugate coefficients
// in the same real dictionary.
#include <dynsyslab/core/FunctionExpansion.hpp>

#include <complex>
#include <string>
#include <vector>

namespace dynsyslab::core::detail {

struct TwistedTerms {
    std::vector<AnalyticExpression> coordinates;        // q(x), zero at the equilibrium
    std::string kind;                                   // monomial or chebyshev
    std::vector<std::vector<std::size_t>> orders;       // term x coordinate
    std::vector<double> scale;                          // per coordinate
    std::vector<std::complex<double>> twist;            // h(E) = sum_{k>=1} twist[k-1] (E / top)^k, E = |q|^2; empty: none
    double top{1};
};

// `rows`: mode x term coefficients; `conjugate[j]`: the mode takes the conjugate twist.
[[nodiscard]] FunctionExpansion twistedExpansion(const TwistedTerms& terms, const std::vector<std::vector<std::complex<double>>>& rows,
                                                 const std::vector<bool>& conjugate);

}  // namespace dynsyslab::core::detail
