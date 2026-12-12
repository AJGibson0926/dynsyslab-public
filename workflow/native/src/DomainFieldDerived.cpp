// See DomainFieldDerived.hpp. The input map of an eigenfunction, B_psi = grad psi . g, is the control term of its
// evolution (Kaiser, Kutz and Brunton 2021, Mach. Learn.: Sci. Technol. 2:035023); the composition psi(h(x)) is the
// eigenfunction of a measurement h read back on the state space.
#include "DomainFieldDerived.hpp"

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

}  // namespace dynsyslab::workflow::postprocess_detail
