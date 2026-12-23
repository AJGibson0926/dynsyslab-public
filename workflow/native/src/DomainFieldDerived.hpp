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

// Operation "conformal_distortion" of a planar complex function psi (research isochrons-control-fields 2026-12-01): per
// output, D = |grad psi|^2 / (2 |det J|), J the Jacobian of (Re psi, Im psi), which is 1 exactly where psi is conformal
// (Cauchy-Riemann; Ahlfors 1979, Complex Analysis, ch. 1) and grows with its distortion, and the shear share
// (|psi| d_n arg psi)^2 / |grad psi|^2, the part of |grad psi|^2 from the phase changing across the level sets of |psi|
// (|grad psi|^2 = |grad |psi||^2 + (det J / |grad |psi||)^2 + shear). `scales` divides each partial derivative
// (coordinates such as (w0 r, v)). Outputs: [D, shear share] per function, real (shear share 0 where psi = 0).
[[nodiscard]] core::GridField conformalField(const core::Observable* observable, const core::PointFunction& f,
    std::size_t outputs, const core::DomainGrid& grid, std::vector<double> scales);

}  // namespace dynsyslab::workflow::postprocess_detail
