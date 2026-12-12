#include "HistoryTrackingPrediction.hpp"

#include <dynsyslab/numerics/Eigensystem.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>

namespace dynsyslab::workflow::detail {
namespace c = dynsyslab::core;
namespace {

std::vector<double> rhs(const c::ODESystem& plant, double t, const std::vector<double>& x, double u, bool forced) {
    std::vector<double> d(x.size());
    if (forced) plant.rhsWithInput(t, x.data(), u, d.data());
    else plant.rhs(t, x.data(), d.data());
    return d;
}

// One classical Runge-Kutta step of the unforced plant (h < 0 integrates backward).
std::vector<double> rk4(const c::ODESystem& plant, double t, const std::vector<double>& x, double h) {
    const auto add = [&](const std::vector<double>& a, const std::vector<double>& b, double s) {
        std::vector<double> o(a.size()); for (std::size_t i = 0; i < a.size(); ++i) o[i] = a[i] + s * b[i]; return o; };
    const auto k1 = rhs(plant, t, x, 0, false), k2 = rhs(plant, t + h / 2, add(x, k1, h / 2), 0, false);
    const auto k3 = rhs(plant, t + h / 2, add(x, k2, h / 2), 0, false), k4 = rhs(plant, t + h, add(x, k3, h), 0, false);
    std::vector<double> o(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) o[i] = x[i] + h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
    return o;
}

double measure(const HistoryLawPieces& law, const double* x) { return law.measurement->evaluate(x).at(0).real(); }

// xi = sum_j U[j, c_i] y_j / sigma_{c_i}: the transform's weight of sample j (0 oldest) on coordinate i.
double weight(const c::FrozenHistoryTransform& t, std::size_t j, std::size_t i) {
    const auto& b = t.basis();
    const auto column = t.retainedCoordinates().empty() ? i : t.retainedCoordinates()[i];
    return b.leftSingularVectors[j * b.rank + column] / b.singularValues[column];
}

// exp(M) of a small square matrix by scaling and squaring with a Taylor series (Moler & Van Loan 2003, SIAM Rev. 45:3-49).
std::vector<double> expm(std::vector<double> m, std::size_t n) {
    double norm = 0;
    for (const double v : m) norm = std::max(norm, std::abs(v));
    int squarings = std::max(0, int(std::ceil(std::log2(std::max(norm * double(n), 1e-300)))) + 1);
    for (auto& v : m) v = std::ldexp(v, -squarings);
    const auto multiply = [n](const std::vector<double>& a, const std::vector<double>& b) {
        std::vector<double> o(n * n, 0.0);
        for (std::size_t i = 0; i < n; ++i) for (std::size_t k = 0; k < n; ++k) for (std::size_t j = 0; j < n; ++j) o[i * n + j] += a[i * n + k] * b[k * n + j];
        return o;
    };
    std::vector<double> sum(n * n, 0.0), term(n * n, 0.0);
    for (std::size_t i = 0; i < n; ++i) sum[i * n + i] = term[i * n + i] = 1;
    for (int k = 1; k <= 14; ++k) {
        term = multiply(term, m);
        for (std::size_t i = 0; i < n * n; ++i) { term[i] /= k; sum[i] += term[i]; }
    }
    for (int s = 0; s < squarings; ++s) sum = multiply(sum, sum);
    return sum;
}

}  // namespace

std::vector<double> measurementGradient(const HistoryLawPieces& law, const std::vector<double>& state) {
    std::vector<double> gradient(state.size());
    for (std::size_t j = 0; j < state.size(); ++j) {
        const double h = 1e-6 * std::max(1.0, std::abs(state[j]));
        auto up = state, down = state; up[j] += h; down[j] -= h;
        gradient[j] = (measure(law, up.data()) - measure(law, down.data())) / (2 * h);
    }
    return gradient;
}

std::vector<double> historyWindowWeights(const HistoryLawPieces& law, double time, const std::vector<double>& state) {
    const auto& t = *law.transform;
    const std::size_t rows = t.basis().rows, dims = law.model->coordinateDimension();
    auto q = law.coordinateTarget(time);
    std::vector<double> dudxi(dims), w(rows, 0.0);
    for (std::size_t i = 0; i < dims; ++i) {
        const double h = 1e-4 * (std::abs(q[i]) + 1e-3);
        auto up = q, down = q; up[i] += h; down[i] -= h;
        dudxi[i] = (law.lawAt(time, up.data(), state.data()) - law.lawAt(time, down.data(), state.data())) / (2 * h);
    }
    for (std::size_t j = 0; j < rows; ++j) for (std::size_t i = 0; i < dims; ++i) w[j] += dudxi[i] * weight(t, j, i);
    return w;
}

std::vector<double> unforcedHistoryCoordinates(const c::ODESystem& plant, const HistoryLawPieces& law, double time, const double* state) {
    const auto& t = *law.transform;
    const std::size_t rows = t.basis().rows, dims = law.model->coordinateDimension();
    const double step = t.sampleInterval();
    std::vector<double> x(state, state + plant.descriptor().stateDimension), xi(dims, 0.0);
    for (std::size_t back = 0; back < rows; ++back) {   // newest first: sample rows - 1 - back
        const double y = measure(law, x.data());
        for (std::size_t i = 0; i < dims; ++i) xi[i] += weight(t, rows - 1 - back, i) * y;
        if (back + 1 < rows) x = rk4(plant, time - double(back) * step, x, -step);
    }
    return xi;
}

c::ControlPolicy historyEquivalentPolicy(std::shared_ptr<const c::ODESystem> plant, HistoryLawPieces law,
                                         c::ControlEvaluationMode evaluation, double sampleTime) {
    struct Cache { double time = NAN; std::vector<double> reference, atTarget; };
    auto cache = std::make_shared<Cache>();
    c::ControlPolicy policy;
    policy.evaluation = evaluation; policy.sampleTime = sampleTime;
    policy.value = [plant, law, cache](std::size_t, double time, const double* x) {
        if (time != cache->time) {   // xi_ref(t) and the window behind the target state, once per time
            cache->reference = law.coordinateTarget(time);
            const auto target = law.stateTarget(time);
            cache->atTarget = unforcedHistoryCoordinates(*plant, law, time, target.data());
            cache->time = time;
        }
        auto xi = unforcedHistoryCoordinates(*plant, law, time, x);
        for (std::size_t i = 0; i < xi.size(); ++i) xi[i] += cache->reference[i] - cache->atTarget[i];
        return law.lawAt(time, xi.data(), x);
    };
    return policy;
}

std::vector<double> zeroOrderHoldStep(const c::ODESystem& plant, double time, const std::vector<double>& x, double u, double interval, std::vector<double>& input) {
    const std::size_t n = plant.descriptor().stateDimension;
    std::vector<double> m((n + 1) * (n + 1), 0.0);
    for (std::size_t j = 0; j < n; ++j) {
        const double h = 1e-6 * std::max(1.0, std::abs(x[j]));
        auto up = x, down = x; up[j] += h; down[j] -= h;
        const auto fu = rhs(plant, time, up, u, true), fd = rhs(plant, time, down, u, true);
        for (std::size_t i = 0; i < n; ++i) m[i * (n + 1) + j] = (fu[i] - fd[i]) / (2 * h) * interval;
    }
    const double hu = 1e-6 * std::max(1.0, std::abs(u));
    const auto gu = rhs(plant, time, x, u + hu, true), gd = rhs(plant, time, x, u - hu, true);
    input.assign(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) { input[i] = (gu[i] - gd[i]) / (2 * hu); m[i * (n + 1) + n] = input[i] * interval; }
    return expm(m, n + 1);
}

HistoryStep historyStepMatrix(const c::ODESystem& plant, const HistoryLawPieces& law, const c::ControlPolicy& equivalent, double time) {
    const auto& t = *law.transform;
    const std::size_t n = plant.descriptor().stateDimension, rows = t.basis().rows;
    const double T = t.sampleInterval();
    if (rows < 2) throw std::invalid_argument("history loop: the window needs two samples");
    const auto xd = law.stateTarget(time);
    const double ud = equivalent.value(0, time, xd.data());
    // Plant linearised at (x_d, u_d) and its input direction, by central differences.
    std::vector<double> m((n + 1) * (n + 1), 0.0);
    const auto C = measurementGradient(law, xd);
    for (std::size_t j = 0; j < n; ++j) {
        const double h = 1e-6 * std::max(1.0, std::abs(xd[j]));
        auto up = xd, down = xd; up[j] += h; down[j] -= h;
        const auto fu = rhs(plant, time, up, ud, true), fd = rhs(plant, time, down, ud, true);
        for (std::size_t i = 0; i < n; ++i) m[i * (n + 1) + j] = (fu[i] - fd[i]) / (2 * h) * T;
    }
    const double hu = 1e-6 * std::max(1.0, std::abs(ud));
    const auto gu = rhs(plant, time, xd, ud + hu, true), gd = rhs(plant, time, xd, ud - hu, true);
    std::vector<double> g(n);
    for (std::size_t i = 0; i < n; ++i) { g[i] = (gu[i] - gd[i]) / (2 * hu); m[i * (n + 1) + n] = g[i] * T; }
    const auto M = expm(m, n + 1);
    // The law's weight on each window sample, oldest first: du/dy_j = sum_i du/dxi_i * weight(j, i).
    const auto w = historyWindowWeights(law, time, xd);
    // State [x_k, y_{k-1}, ..., y_{k-rows+1}]; u_k = w_newest C x_k + sum_m w_{rows-2-m} y_{k-1-m}, held over T.
    const std::size_t N = n + rows - 1;
    std::vector<double> F(N * N, 0.0), row(N, 0.0);
    for (std::size_t j = 0; j < n; ++j) row[j] = w[rows - 1] * C[j];
    for (std::size_t s = 0; s + 1 < rows; ++s) row[n + s] = w[rows - 2 - s];
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) F[i * N + j] = M[i * (n + 1) + j];
        for (std::size_t j = 0; j < N; ++j) F[i * N + j] += M[i * (n + 1) + n] * row[j];
    }
    for (std::size_t j = 0; j < n; ++j) F[n * N + j] = C[j];
    for (std::size_t s = 0; s + 2 < rows; ++s) F[(n + 1 + s) * N + n + s] = 1;
    return {std::move(F), std::move(g), N, std::move(xd)};
}

HistoryLoop frozenHistoryLoop(const c::ODESystem& plant, const HistoryLawPieces& law, const c::ControlPolicy& equivalent,
                              double start, double stop, double stride) {
    const auto& t = *law.transform;
    const std::size_t n = plant.descriptor().stateDimension, rows = t.basis().rows, dims = law.model->coordinateDimension();
    const double T = t.sampleInterval();
    if (rows < 2) throw std::invalid_argument("history loop: the window needs two samples");
    const bool pair = law.model->liftedDimension() == 2 && (law.representation == "constant" || law.inputMapAt);
    HistoryLoop out;
    std::size_t unstable = 0;
    for (double time = start; time <= stop + 1e-12 * std::max(1.0, std::abs(stop)); time += stride) {
        const auto step = historyStepMatrix(plant, law, equivalent, time);
        const auto& F = step.F; const auto& g = step.g; const auto& xd = step.target; const std::size_t N = step.size;
        const auto eig = numerics::eigensystem(F, N, false);
        std::complex<double> lead = 0;
        for (const auto e : eig.eigenvalues) if (std::abs(e) > std::abs(lead) + 1e-12 || (std::abs(std::abs(e) - std::abs(lead)) <= 1e-12 && e.imag() > lead.imag())) lead = e;
        const auto pole = std::log(lead) / T;
        out.time.push_back(time); out.radius.push_back(std::abs(lead));
        out.poleReal.push_back(pole.real()); out.poleImag.push_back(pole.imag());
        unstable += std::abs(lead) > 1;
        if (pair) {   // beta = (grad psi . g) / b, psi read through the equivalent window
            const auto reference = law.coordinateTarget(time);
            const auto atTarget = unforcedHistoryCoordinates(plant, law, time, xd.data());
            const auto psiAt = [&](const std::vector<double>& x) {
                auto xi = unforcedHistoryCoordinates(plant, law, time, x.data());
                for (std::size_t i = 0; i < dims; ++i) xi[i] += reference[i] - atTarget[i];
                return law.model->evaluateCoordinates(xi.data()).at(0);
            };
            std::complex<double> psiG = 0;
            for (std::size_t j = 0; j < n; ++j) {
                const double h = 1e-6 * std::max(1.0, std::abs(xd[j]));
                auto up = xd, down = xd; up[j] += h; down[j] -= h;
                psiG += (psiAt(up) - psiAt(down)) / (2 * h) * g[j];
            }
            const auto b = law.inputMapAt ? law.inputMapAt(reference.data(), xd.data()) : law.model->controlMapCoordinates(reference.data(), law.representation).at(0);
            const auto beta = psiG / b;
            out.betaMagnitude.push_back(std::abs(beta)); out.betaAngle.push_back(std::arg(beta) * 180 / 3.14159265358979323846);
        }
    }
    out.unstableFraction = out.time.empty() ? 0 : double(unstable) / double(out.time.size());
    return out;
}

}  // namespace dynsyslab::workflow::detail
