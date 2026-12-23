#include "SystemSupport.hpp"
#include <dynsyslab/core/OscillatorObservables.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace dynsyslab::core::detail {
namespace {

std::vector<double> numericalJacobian(const RHSFunction& rhs, const SinusoidalDriver& driver,
                                      std::size_t dimension, double time,
                                      const double* state) {
    std::vector<double> matrix(dimension * dimension), plus(state, state + dimension),
        minus(plus), fPlus(dimension), fMinus(dimension);
    const double input = driver.value(time);
    for (std::size_t column = 0; column < dimension; ++column) {
        const double step = 1.0e-6 * std::max(1.0, std::abs(state[column]));
        plus[column] += step;
        minus[column] -= step;
        rhs(time, plus.data(), input, fPlus.data());
        rhs(time, minus.data(), input, fMinus.data());
        for (std::size_t row = 0; row < dimension; ++row)
            matrix[row * dimension + column] = (fPlus[row] - fMinus[row]) / (2.0 * step);
        plus[column] = state[column];
        minus[column] = state[column];
    }
    return matrix;
}

std::unique_ptr<ODESystem> nonlinearPendulum(SystemConfiguration configuration) {
    // The default (systems/nonlinear_pendulum.json) is the pendulum of the bifurcation sweeps, theta'' + 0.75 theta'
    // + 2.25 sin(theta) = 2.25 gamma cos(w t). The survey presets are in natural units (g = L = m = 1;
    // docs/reports/koopman-renormalization): theta'' + c theta' + sin theta = A cos(w t), A the cascade parameter.
    const double length = resolvedParameter(configuration, "length_m"), mass = resolvedParameter(configuration, "mass_kg");
    const double gravity = resolvedParameter(configuration, "gravity_m_s2");
    const double damping = resolvedParameter(configuration, "damping_n_m_s", "N m s");
    // A constant bias torque b: I theta'' + c theta' + m g l sin(theta) = b + u(t). With I = m g l = 1 this is the RCSJ
    // model of a current-biased Josephson junction, theta the phase difference and b = I_dc / I_c (Josephson 1962;
    // Stewart 1968; McCumber 1968; Levi, Hoppensteadt & Miranker 1978). Recorded only when set, so a pendulum without it
    // keeps its parameter set and fingerprint; the catalogue reads it as 0 (nonlinear_pendulum.json "parameter_defaults").
    const double bias = configuration.parameters.count("bias_torque_n_m")
                            ? resolvedParameter(configuration, "bias_torque_n_m", "N m") : 0.0;
    const double inertia = mass * length * length;
    auto rhs = [length, gravity, damping, inertia, bias](double, const double* x, double input,
                                                         double* out) {
        out[0] = x[1];
        out[1] = -gravity / length * std::sin(x[0]) - damping / inertia * x[1] + (bias + input) / inertia;
    };
    auto jacobian = [length, gravity, damping, inertia](double, const double* x) {
        return std::vector<double>{0.0, 1.0, -gravity / length * std::cos(x[0]),
                                   -damping / inertia};
    };
    auto input = [inertia](const double*) { return std::vector<double>{0.0, 1.0 / inertia}; };
    const auto angle = AnalyticExpression::state(2, 0), omega = AnalyticExpression::state(2, 1);
    // Intrinsic torque = I * zero-input angular acceleration; not acceleration itself.
    auto torque = -mass * gravity * length * angle.unary("sin") - damping * omega;
    if (bias != 0.0) torque = torque + bias;
    std::vector<Observable> observables{Observable::fromExpressions(
        {"torque", "Intrinsic torque", "N m", "dimensional", {}, false}, {torque})};
    const double torqueScale = mass * gravity * length;
    if (mass > 0.0 && length > 0.0 && gravity > 0.0 && torqueScale > 0.0 && std::isfinite(torqueScale)) {
        // Normalize the output, not the input coordinates (theta, dtheta/dt).
        configuration.dimensionlessGroups["torque_scale_n_m"] = torqueScale;
        configuration.dimensionlessGroupUnits["torque_scale_n_m"] = "N m";
        configuration.dimensionlessGroups["characteristic_time_s"] = std::sqrt(length / gravity);
        configuration.dimensionlessGroupUnits["characteristic_time_s"] = "s";
        observables.push_back(Observable::fromExpressions(
            {"torque_dimensionless", "Normalized torque", "dimensionless", "dimensional", {}, false},
            {torque / torqueScale}));
    }
    // Reference examples use natural-time velocity. Pull their dimensionless
    // formulas back to (theta, dtheta/dt), which is this system's native state.
    if(length>0 && gravity>0) {
        const auto addPhase=[&](const std::string& name,std::size_t harmonic,OscillatorEnvelope envelope) {
            auto entries=phaseEnvelopeObservables(name,harmonic,envelope,"dimensional",std::sqrt(length/gravity));
            observables.insert(observables.end(),entries.begin(),entries.end());
        };
        addPhase("phase_sech",1,OscillatorEnvelope::sech);
        addPhase("phase5_sech",5,OscillatorEnvelope::sech);
        addPhase("phase_gaussian_velocity",1,OscillatorEnvelope::gaussianVelocity);
    }
    return std::make_unique<FunctionalSystem>(descriptorFor("nonlinear_pendulum"), configuration,
        selectedInitial(configuration), rhs, jacobian, input,
        [](double, const double* x) { return genericInvalid(x, 2); }, std::vector<double>{},
        std::move(observables), std::map<std::string,std::string>{},
        std::map<std::string,std::vector<std::string>>{},
        std::vector<AnalyticExpression>{omega, torque / inertia},
        std::vector<AnalyticExpression>{AnalyticExpression::constant(0., 2),
                                      AnalyticExpression::constant(1.0 / inertia, 2)});
}

std::unique_ptr<ODESystem> doublePendulum(SystemConfiguration configuration) {
    const double m1 = resolvedParameter(configuration, "mass1_kg"), m2 = resolvedParameter(configuration, "mass2_kg");
    const double l1 = resolvedParameter(configuration, "length1_m"), l2 = resolvedParameter(configuration, "length2_m");
    const double gravity = resolvedParameter(configuration, "gravity_m_s2");
    const double damping1 = resolvedParameter(configuration, "damping1_n_m_s");
    const double damping2 = resolvedParameter(configuration, "damping2_n_m_s");
    auto rhs = [m1, m2, l1, l2, gravity, damping1, damping2]
        (double, const double* x, double input, double* out) {
        const double a = x[0], w1 = x[1], b = x[2], w2 = x[3], delta = a - b;
        const double denominator = 2.0 * m1 + m2 - m2 * std::cos(2.0 * delta);
        double dd1 = (-gravity * (2.0 * m1 + m2) * std::sin(a)
            - m2 * gravity * std::sin(a - 2.0 * b)
            - 2.0 * std::sin(delta) * m2
                * (w2 * w2 * l2 + w1 * w1 * l1 * std::cos(delta))) / (l1 * denominator);
        double dd2 = (2.0 * std::sin(delta)
            * (w1 * w1 * l1 * (m1 + m2) + gravity * (m1 + m2) * std::cos(a)
                + w2 * w2 * l2 * m2 * std::cos(delta))) / (l2 * denominator);
        dd1 += -damping1 * w1 / (m1 * l1 * l1) + input / (m1 * l1 * l1);
        dd2 -= damping2 * w2 / (m2 * l2 * l2);
        out[0] = w1; out[1] = dd1; out[2] = w2; out[3] = dd2;
    };
    const auto driver = configuration.driver;
    auto jacobian = [rhs, driver](double time, const double* x) {
        return numericalJacobian(rhs, driver, 4, time, x);
    };
    auto input = [m1, l1](const double*) {
        return std::vector<double>{0.0, 1.0 / (m1 * l1 * l1), 0.0, 0.0};
    };
    return std::make_unique<FunctionalSystem>(descriptorFor("double_pendulum"), configuration,
        selectedInitial(configuration), rhs, jacobian, input,
        [](double, const double* x) { return genericInvalid(x, 4); });
}

std::unique_ptr<ODESystem> springPendulums(SystemConfiguration configuration) {
    const double m1 = resolvedParameter(configuration, "mass1_kg"), m2 = resolvedParameter(configuration, "mass2_kg");
    const double l1 = resolvedParameter(configuration, "length1_m"), l2 = resolvedParameter(configuration, "length2_m");
    const double pivot = resolvedParameter(configuration, "pivot_separation_m");
    const double spring = resolvedParameter(configuration, "spring_constant_n_m");
    const double rest = resolvedParameter(configuration, "spring_rest_length_m");
    const double gravity = resolvedParameter(configuration, "gravity_m_s2");
    const double damping1 = resolvedParameter(configuration, "damping1_n_m_s");
    const double damping2 = resolvedParameter(configuration, "damping2_n_m_s");
    auto rhs = [m1, m2, l1, l2, pivot, spring, rest, gravity, damping1, damping2]
        (double, const double* x, double input, double* out) {
        const double a = x[0], w1 = x[1], b = x[2], w2 = x[3];
        const double dx = pivot + l2 * std::sin(b) - l1 * std::sin(a);
        const double dy = l1 * std::cos(a) - l2 * std::cos(b);
        const double distance = std::hypot(dx, dy);
        if (distance < 1.0e-12) throw std::runtime_error("spring bobs coincide");
        const double scale = spring * (distance - rest) / distance;
        const double grad1 = scale * (dx * -l1 * std::cos(a) + dy * -l1 * std::sin(a));
        const double grad2 = scale * (dx * l2 * std::cos(b) + dy * l2 * std::sin(b));
        out[0] = w1;
        out[1] = -gravity / l1 * std::sin(a) - (damping1 * w1 + grad1) / (m1 * l1 * l1)
            + input / (m1 * l1 * l1);
        out[2] = w2;
        out[3] = -gravity / l2 * std::sin(b) - (damping2 * w2 + grad2) / (m2 * l2 * l2);
    };
    const auto driver = configuration.driver;
    auto jacobian = [rhs, driver](double time, const double* x) {
        return numericalJacobian(rhs, driver, 4, time, x);
    };
    auto input = [m1, l1](const double*) {
        return std::vector<double>{0.0, 1.0 / (m1 * l1 * l1), 0.0, 0.0};
    };
    return std::make_unique<FunctionalSystem>(descriptorFor("spring_coupled_pendulums"),
        configuration, selectedInitial(configuration), rhs, jacobian, input,
        [](double, const double* x) { return genericInvalid(x, 4); });
}

std::unique_ptr<ODESystem> fput(SystemConfiguration configuration) {
    const std::size_t sites = resolvedIntegerParameter(configuration, "sites");
    const double alpha = resolvedParameter(configuration, "alpha"), beta = resolvedParameter(configuration, "beta");
    auto rhs = [sites, alpha, beta](double, const double* x, double input, double* out) {
        std::copy(x + sites, x + 2 * sites, out);
        auto vPrime = [alpha, beta](double r) { return r + alpha*r*r + beta*r*r*r; };
        for (std::size_t index = 0; index < sites; ++index) {
            const double left = x[index] - (index == 0 ? 0.0 : x[index - 1]);
            const double right = (index + 1 == sites ? 0.0 : x[index + 1]) - x[index];
            out[sites + index] = vPrime(right) - vPrime(left);
        }
        out[sites] += input;
    };
    auto jacobian = [sites, alpha, beta](double, const double* x) {
        std::vector<double> matrix(4 * sites * sites, 0.0);
        for (std::size_t index = 0; index < sites; ++index)
            matrix[index * (2 * sites) + sites + index] = 1.0;
        auto vSecond = [alpha, beta](double r) { return 1.0 + 2.0*alpha*r + 3.0*beta*r*r; };
        for (std::size_t index = 0; index < sites; ++index) {
            const double left = x[index] - (index == 0 ? 0.0 : x[index - 1]);
            const double right = (index + 1 == sites ? 0.0 : x[index + 1]) - x[index];
            const double kLeft = vSecond(left), kRight = vSecond(right);
            const std::size_t row = sites + index;
            matrix[row * (2 * sites) + index] = -(kLeft + kRight);
            if (index) matrix[row * (2 * sites) + index - 1] = kLeft;
            if (index + 1 < sites) matrix[row * (2 * sites) + index + 1] = kRight;
        }
        return matrix;
    };
    auto input = [sites](const double*) {
        std::vector<double> matrix(2 * sites, 0.0); matrix[sites] = 1.0; return matrix;
    };
    auto initial = selectedInitial(configuration);   // the first displacements; the other states start at 0
    if (configuration.initialState.empty()) initial.resize(2 * sites, 0.0);
    return std::make_unique<FunctionalSystem>(descriptorFor("fput", 2 * sites), configuration,
        std::move(initial), rhs, jacobian, input,
        [sites](double, const double* x) { return genericInvalid(x, 2 * sites); });
}

std::unique_ptr<ODESystem> kuramoto(SystemConfiguration configuration) {
    const std::size_t count = resolvedIntegerParameter(configuration, "oscillators");
    const double coupling = resolvedParameter(configuration, "coupling");
    const double spread = resolvedParameter(configuration, "frequency_spread");
    auto rhs = [count, coupling, spread](double, const double* x, double input, double* out) {
        for (std::size_t row = 0; row < count; ++row) {
            double interaction = 0.0;
            for (std::size_t column = 0; column < count; ++column)
                interaction += std::sin(x[column] - x[row]);
            const double fraction = count == 1 ? 0.0 : static_cast<double>(row) / (count - 1);
            out[row] = -spread + 2.0 * spread * fraction
                + coupling * interaction / static_cast<double>(count) + input;
        }
    };
    auto jacobian = [count, coupling](double, const double* x) {
        std::vector<double> matrix(count * count, 0.0);
        for (std::size_t row = 0; row < count; ++row) {
            double sum = 0.0;
            for (std::size_t column = 0; column < count; ++column) {
                if (row == column) continue;
                const double value = coupling * std::cos(x[column] - x[row]) / count;
                matrix[row * count + column] = value; sum += value;
            }
            matrix[row * count + row] = -sum;
        }
        return matrix;
    };
    auto input = [count](const double*) { return std::vector<double>(count, 1.0); };
    auto initial = selectedInitial(configuration);   // without a given state: phases spread evenly over the circle
    constexpr double twoPi = 6.283185307179586476925286766559;
    if (initial.empty()) initial.resize(count);
    if (configuration.initialState.empty()) for (std::size_t index = 0; index < count; ++index)
        initial[index] = twoPi * static_cast<double>(index) / static_cast<double>(count);
    return std::make_unique<FunctionalSystem>(descriptorFor("kuramoto", count), configuration,
        std::move(initial), rhs, jacobian, input,
        [count](double, const double* x) { return genericInvalid(x, count, 1.0e12); });
}

}  // namespace

std::unique_ptr<ODESystem> makeMechanicalSystem(const SystemConfiguration& configuration) {
    if (configuration.identifier == "nonlinear_pendulum") return nonlinearPendulum(configuration);
    if (configuration.identifier == "double_pendulum") return doublePendulum(configuration);
    if (configuration.identifier == "spring_coupled_pendulums") return springPendulums(configuration);
    if (configuration.identifier == "fput") return fput(configuration);
    if (configuration.identifier == "kuramoto") return kuramoto(configuration);
    return {};
}

}  // namespace dynsyslab::core::detail
