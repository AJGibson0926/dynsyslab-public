#include "MovingLoop.hpp"

#include <dynsyslab/numerics/Eigensystem.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace {

using Matrix = std::vector<double>;

Matrix multiply(const Matrix& a, const Matrix& b, std::size_t n) {
    Matrix out(n * n, 0.0);
    for (std::size_t i = 0; i < n; ++i) for (std::size_t k = 0; k < n; ++k) {
        const double v = a[i * n + k];
        if (v == 0) continue;
        for (std::size_t j = 0; j < n; ++j) out[i * n + j] += v * b[k * n + j];
    }
    return out;
}

double frobenius(const Matrix& a) { double s = 0; for (const double v : a) s += v * v; return std::sqrt(s); }

// The law at the target state: u0 and, for dx and the law's own states q, du = -(C q + D dx), q' = A q + B dx.
dynsyslab::core::FrozenKoopmanFeedback lawAt(const ControllerLoopSource& source, double t, const std::vector<double>& x) {
    if (source.setup.frozenFeedback) return source.setup.frozenFeedback(t, x, source.setup.policy.sampleTime);
    const auto& value = source.policy.value;
    dynsyslab::core::FrozenKoopmanFeedback out;
    out.input = {value(0, t, x.data())};
    for (std::size_t j = 0; j < source.n; ++j) {
        const double h = 1e-5 * std::max(1.0, std::abs(x[j]));
        auto up = x, down = x; up[j] += h; down[j] -= h;
        out.D.push_back(-(value(0, t, up.data()) - value(0, t, down.data())) / (2 * h));
    }
    return out;
}

// One step of a sampled law: the plant with its input held, and the law's states by the rectangular rule it uses itself.
Matrix sampledStep(const ControllerLoopSource& source, double t, double dt, std::size_t& size) {
    const auto n = source.n;
    const auto x = source.setup.target(t);
    const auto law = lawAt(source, t, x);
    const auto q = law.states;
    std::vector<double> unused;
    const auto M = detail::zeroOrderHoldStep(*source.plant, t, x, law.input.at(0), dt, unused);
    size = n + q;
    Matrix F(size * size, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        const double g = M[i * (n + 1) + n];
        for (std::size_t j = 0; j < n; ++j) F[i * size + j] = M[i * (n + 1) + j] - g * law.D[j];
        for (std::size_t j = 0; j < q; ++j) F[i * size + n + j] = -g * law.C[j];
    }
    for (std::size_t i = 0; i < q; ++i) {
        for (std::size_t j = 0; j < n; ++j) F[(n + i) * size + j] = dt * law.B[i * n + j];
        for (std::size_t j = 0; j < q; ++j) F[(n + i) * size + n + j] = (i == j ? 1.0 : 0.0) + dt * law.A[i * q + j];
    }
    return F;
}

// The closed loop's own matrix at one time.
Matrix closedLoop(const ControllerLoopSource& source, double t, std::size_t& size) {
    const auto n = source.n;
    const auto x = source.setup.target(t);
    const auto law = lawAt(source, t, x);
    const auto q = law.states;
    const double u = law.input.at(0);
    size = n + q;
    Matrix M(size * size, 0.0);
    std::vector<double> above(n), below(n);
    for (std::size_t j = 0; j < n; ++j) {
        const double h = 1e-6 * std::max(1.0, std::abs(x[j]));
        auto up = x, down = x; up[j] += h; down[j] -= h;
        source.plant->rhsWithInput(t, up.data(), u, above.data());
        source.plant->rhsWithInput(t, down.data(), u, below.data());
        for (std::size_t i = 0; i < n; ++i) M[i * size + j] = (above[i] - below[i]) / (2 * h);
    }
    const double h = 1e-6 * std::max(1.0, std::abs(u));
    source.plant->rhsWithInput(t, x.data(), u + h, above.data());
    source.plant->rhsWithInput(t, x.data(), u - h, below.data());
    for (std::size_t i = 0; i < n; ++i) {
        const double g = (above[i] - below[i]) / (2 * h);
        for (std::size_t j = 0; j < n; ++j) M[i * size + j] -= g * law.D[j];
        for (std::size_t j = 0; j < q; ++j) M[i * size + n + j] = -g * law.C[j];
    }
    for (std::size_t i = 0; i < q; ++i) {
        for (std::size_t j = 0; j < n; ++j) M[(n + i) * size + j] = law.B[i * n + j];
        for (std::size_t j = 0; j < q; ++j) M[(n + i) * size + n + j] = law.A[i * q + j];
    }
    return M;
}

// The rate at which M acts over time, |M^4|^(1/4): the norm alone counts the units of the states as well.
double rateOf(const Matrix& M, std::size_t n) {
    const auto twice = multiply(M, M, n);
    const double r = std::sqrt(std::sqrt(frobenius(multiply(twice, twice, n))));
    if (!std::isfinite(r)) throw std::runtime_error("the loop is undefined on the target");
    return r;
}

Matrix ahead(const Matrix& K, double h, std::size_t n) {   // I + h K
    auto out = K;
    for (double& v : out) v *= h;
    for (std::size_t i = 0; i < n; ++i) out[i * n + i] += 1;
    return out;
}

}  // namespace

double MovingLoop::leadingExponent() const { return multipliers.empty() ? meanRate() : std::log(std::abs(multipliers.front())) / span; }

MovingLoop movingLoop(const ControllerLoopSource& source, double start, double span, std::size_t steps,
                      const std::function<void(double, double)>& seen) {
    if (!(span > 0) || !std::isfinite(span)) throw std::invalid_argument("the moving loop needs a positive stretch of time");
    MovingLoop out;
    out.start = start; out.span = span;
    const bool history = bool(source.law), held = history || source.sampled;
    if (!steps && held) steps = std::max<std::size_t>(2, std::size_t(std::llround(span / (history ? source.law->transform->sampleInterval() : source.setup.policy.sampleTime))));
    if (steps > 2000000) throw std::invalid_argument("the moving loop: too many samples over the target");
    const auto keep = [&](const Matrix& F, double since) {
        out.product = out.product.empty() ? F : multiply(F, out.product, out.size);
        const double now = frobenius(out.product);
        if (!(now > 0) || !std::isfinite(now)) throw std::runtime_error("the loop is undefined on the target at t = " + std::to_string(start + since));
        for (double& v : out.product) v /= now;
        out.logarithm += std::log(now);
        if (seen) seen(since, std::exp(out.logarithm));
    };
    if (!steps) {   // continuous: each step a fraction of the loop's own time at both its ends and its middle
        double t = start;
        auto before = closedLoop(source, t, out.size);
        const auto n = out.size;
        while (t < start + span) {
            double h = std::min({start + span - t, span / 200, 0.25 / std::max(rateOf(before, n), 1e-12)});
            if (start + span - t < 1.5 * h) h = start + span - t;
            auto middle = closedLoop(source, t + h / 2, out.size), after = closedLoop(source, t + h, out.size);
            while (h * std::max(rateOf(middle, n), rateOf(after, n)) > 0.35) {   // it is about to get faster
                h /= 2;
                if (!(t + h / 4 > t)) throw std::runtime_error("the loop is singular on the target at t = " + std::to_string(t));
                after = std::move(middle);
                middle = closedLoop(source, t + h / 2, out.size);
            }
            const auto k2 = multiply(middle, ahead(before, h / 2, n), n), k3 = multiply(middle, ahead(k2, h / 2, n), n), k4 = multiply(after, ahead(k3, h, n), n);
            Matrix F(n * n);
            for (std::size_t i = 0; i < F.size(); ++i) F[i] = h / 6 * (before[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
            for (std::size_t i = 0; i < n; ++i) F[i * n + i] += 1;
            t = t + 1.0000001 * h >= start + span ? start + span : t + h;
            keep(F, t - start);
            before = std::move(after);
            if (++out.steps > 2000000) throw std::runtime_error("the moving loop needs too many steps");
        }
        out.interval = span / double(out.steps);
    } else { out.steps = steps; out.interval = span / double(steps); }
    const double h = out.interval;
    for (std::size_t k = 0; k < steps; ++k) {
        const double t = start + double(k) * h, since = double(k + 1) * h;
        if (history) {
            const auto step = detail::historyStepMatrix(*source.plant, *source.law, source.policy, t);
            out.size = step.size;
            keep(step.F, since);
        } else {
            const auto F = sampledStep(source, t, h, out.size);
            keep(F, since);
        }
    }
    const double scale = std::exp(out.logarithm);
    for (const std::complex<double> mu : numerics::eigensystem(out.product, out.size, false).eigenvalues) out.multipliers.push_back(scale * mu);
    std::sort(out.multipliers.begin(), out.multipliers.end(), [](const auto& a, const auto& b) { return std::abs(a) > std::abs(b); });
    return out;
}

}  // namespace dynsyslab::workflow::postprocess_detail
