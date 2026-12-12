// Derived domain_field functions: a K-ROM composed with a measurement of the state, gradients of grid functions and the
// scaled input map (DomainFieldDerived.cpp).
#pragma once
#include <dynsyslab/core/DomainGrid.hpp>
#include <dynsyslab/core/Observable.hpp>
#include <dynsyslab/core/System.hpp>

#include <complex>
#include <vector>

namespace dynsyslab::workflow::postprocess_detail {

// psi(q(x)): a function of the coordinates q composed with the state map q. With `range` ([low, high] per coordinate, empty:
// none) a state whose coordinates fall outside it is undefined (no training data there).
[[nodiscard]] core::PointFunction composedFunction(core::PointFunction f, core::Observable map,
                                                   std::vector<std::pair<double, double>> range);

// Complex partial derivatives d f_i / d x_a (row i, column a): the observable's exact Jacobian when given, else central
// differences of f.
[[nodiscard]] std::vector<std::complex<double>> functionJacobian(const core::Observable* observable,
    const core::PointFunction& f, const double* x, std::size_t outputs, std::size_t dimension);

// grad f . g per output and input (operation "input_action"), or |grad f| per output ("gradient_norm").
[[nodiscard]] core::GridField derivativeField(const core::Observable* observable, const core::PointFunction& f,
    std::size_t outputs, const core::ODESystem& system, const core::DomainGrid& grid, bool normOnly);

}  // namespace dynsyslab::workflow::postprocess_detail
