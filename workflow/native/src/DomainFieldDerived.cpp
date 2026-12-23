// See DomainFieldDerived.hpp. The input map of an eigenfunction, B_psi = grad psi . g, is the control term of its
// evolution (Kaiser, Kutz and Brunton 2021, Mach. Learn.: Sci. Technol. 2:035023); the composition psi(h(x)) is the
// eigenfunction of a measurement h read back on the state space.
#include "DomainFieldDerived.hpp"

#include <limits>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace c = dynsyslab::core;

c::PointFunction composedFunction(c::PointFunction f, c::Observable map, std::vector<std::pair<double, double>> range) {
    if (!range.empty() && range.size() != map.outputDimension())
        throw std::invalid_argument("domain_field coordinate_range needs one [low, high] per coordinate");
    return [f = std::move(f), map = std::move(map), range = std::move(range)](const double* x) {
        const auto q = map.evaluateReal(x);
        for (std::size_t j = 0; j < range.size(); ++j)
            if (!(q[j] >= range[j].first && q[j] <= range[j].second))
                throw std::domain_error("coordinates outside coordinate_range");
        return f(q.data());
    };
}

std::vector<std::complex<double>> functionJacobian(const c::Observable* observable, const c::PointFunction& f,
                                                   const double* x, std::size_t outputs, std::size_t dimension) {
    std::vector<std::complex<double>> out(outputs * dimension);
    if (observable) {
        const auto J = observable->jacobian(x);
        for (std::size_t k = 0; k < out.size(); ++k) out[k] = J[k];
        return out;
    }
    std::vector<double> at(x, x + dimension);
    for (std::size_t a = 0; a < dimension; ++a) {
        const double h = 6e-6 * std::max(1.0, std::abs(x[a]));   // cube root of the rounding unit
        at[a] = x[a] + h; const auto up = f(at.data());
        at[a] = x[a] - h; const auto down = f(at.data());
        at[a] = x[a];
        for (std::size_t i = 0; i < outputs; ++i) out[i * dimension + a] = (up.at(i) - down.at(i)) / (2 * h);
    }
    return out;
}

c::GridField derivativeField(const c::Observable* observable, const c::PointFunction& f, std::size_t outputs,
                             const c::ODESystem& system, const c::DomainGrid& g, bool normOnly) {
    const auto n = system.descriptor().stateDimension;
    if (g.dimension() != n) throw std::invalid_argument("A derivative field needs a grid of the whole state space");
    const auto m = normOnly ? std::size_t(1) : system.inputMatrix(system.initialState().data()).size() / n;
    if (!m) throw std::invalid_argument("input_action: the system has no input");
    return c::evaluateOnGrid(c::PointFunction([&, n, m](const double* x) {
        const auto J = functionJacobian(observable, f, x, outputs, n);
        std::vector<std::complex<double>> out(outputs * m);
        if (normOnly) {
            for (std::size_t i = 0; i < outputs; ++i) {
                double sum = 0;
                for (std::size_t a = 0; a < n; ++a) sum += std::norm(J[i * n + a]);
                out[i] = std::sqrt(sum);
            }
            return out;
        }
        const auto B = system.inputMatrix(x);
        for (std::size_t i = 0; i < outputs; ++i)
            for (std::size_t a = 0; a < n; ++a)
                for (std::size_t u = 0; u < m; ++u) out[i * m + u] += J[i * n + a] * B[a * m + u];
        return out;
    }), outputs * m, g);
}

c::GridField conformalField(const c::Observable* observable, const c::PointFunction& f, std::size_t outputs,
                            const c::DomainGrid& g, std::vector<double> scales) {
    if (g.dimension() != 2) throw std::invalid_argument("conformal_distortion needs a two-dimensional grid");
    if (scales.empty()) scales = {1.0, 1.0};
    if (scales.size() != 2 || !(scales[0] != 0) || !(scales[1] != 0))
        throw std::invalid_argument("conformal_distortion scales are two nonzero numbers");
    // Central differences of psi itself: catalogue eigenfunctions need not carry an exact Jacobian.
    const c::PointFunction psi = f ? f : c::PointFunction([observable](const double* x) { return observable->evaluate(x); });
    auto field = c::evaluateOnGrid(c::PointFunction([&, outputs](const double* x) {
        const auto J = functionJacobian(nullptr, psi, x, outputs, 2);
        const auto value = psi(x);
        std::vector<std::complex<double>> out(2 * outputs);
        for (std::size_t i = 0; i < outputs; ++i) {
            const auto a = J[i * 2] / scales[0], b = J[i * 2 + 1] / scales[1];
            const double total = std::norm(a) + std::norm(b), det = (std::conj(a) * b).imag();
            out[2 * i] = det != 0 ? total / (2 * std::abs(det)) : std::numeric_limits<double>::infinity();
            const auto at = value.at(i);
            if (std::abs(at) > 0 && total > 0) {  // grad |psi| = |psi| Re(grad psi / psi), grad arg psi = Im(...)
                const auto l1 = a / at, l2 = b / at;
                const double A = std::abs(at), gx = A * l1.real(), gy = A * l2.real(), n = std::hypot(gx, gy);
                const double across = n > 0 ? (gx * l1.imag() + gy * l2.imag()) / n : 0.0;
                out[2 * i + 1] = (A * across) * (A * across) / total;
            }  // where psi vanishes its phase is undefined: the shear share is reported as 0, keeping D defined
        }
        return out;
    }), 2 * outputs, g);
    field.complexValued = false;
    return field;
}

}  // namespace dynsyslab::workflow::postprocess_detail
