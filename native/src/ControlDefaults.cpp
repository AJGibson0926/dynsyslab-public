#include <dynsyslab/core/ControlDefaults.hpp>

#include <algorithm>
#include <cmath>
#include <vector>

namespace dynsyslab::core {
namespace {
using J = json::Value;

J list(const std::vector<double>& values) { return J(J::Array(values.begin(), values.end())); }

bool rests(const ODESystem& system, const std::vector<double>& state) {
    std::vector<double> rate(state.size());
    system.rhs(0, state.data(), rate.data());
    return std::all_of(rate.begin(), rate.end(), [](double v) { return std::abs(v) < 1e-9; });
}

// A small slow multisine about the rest state: the tracking targets of the classical-oscillator and bubble runs. A sum of
// sines is a target only where the second state is the first one's rate; elsewhere the target is the rest state.
J target(const std::string& name, const ODESystem& system) {
    auto centre = system.controlledInitialState();
    bool kinematic = centre.size() == 2;
    if (kinematic) {
        const double probe[] = {centre[0] + 0.1, 0.37};
        double rate[2];
        system.rhs(0, probe, rate);
        kinematic = std::abs(rate[0] - probe[1]) < 1e-12;
    }
    if (!kinematic) return J(J::Object{{"kind", "constant"}, {"state", list(centre)}});
    std::vector<double> amplitudes{0.1 * (std::abs(centre[0]) > 1e-9 ? std::abs(centre[0]) : 1.0)}, frequencies{1.0}, phases{0.0};
    if (name == "rpe") { amplitudes = {0.05}; frequencies = {1.8927}; }
    else if (name.find("duffing") != std::string::npos) {
        if (rests(system, {1.0, 0.0})) centre = {1.0, 0.0};
        amplitudes = {0.12, 0.08}; frequencies = {0.6, 1.1}; phases = {0, 1};
    } else if (name.find("pendulum") != std::string::npos) { amplitudes = {0.25, 0.15}; frequencies = {0.5, 0.9}; phases = {0, 1}; }
    else if (name.find("van_der_pol") != std::string::npos) { amplitudes = {0.3, 0.2}; frequencies = {0.5, 1.2}; phases = {0, 1}; }
    return J(J::Object{{"kind", "waveform"}, {"offset", list(centre)}, {"amplitudes", list(amplitudes)},
                       {"angular_frequencies", list(frequencies)}, {"phases_rad", list(phases)}});
}
}  // namespace

J controlDefaults(const std::string& kind, const SystemConfiguration& configuration, const KoopmanModel* krom) {
    const auto system = createSystem(configuration);
    const bool koopman = kind == "klqr" || kind == "kpid" || kind == "kmpc", prescribed = kind == "waveform" || kind == "random_pulse" || kind == "none";
    const bool history = koopman && krom && krom->coordinates().computableFromMeasurements();
    J::Object settings, solver;
    double clock = 0.002;
    if (kind == "klqr" || kind == "kmpc") { settings["Q"] = history ? 5000.0 : 100.0; settings["R"] = history ? 1000.0 : 1.0; }
    if (kind == "kpid") { settings["Kp"] = 10.0; settings["Ki"] = 5.0; settings["Kd"] = 0.0; settings["derivative_filter_time"] = 0.01; }
    if (koopman && history) {
        const auto& maps = krom->controlMaps();
        settings["control_representation"] = maps.empty() || maps.count("constant") ? std::string("constant") : maps.begin()->first;
        clock = krom->spectrum().sampleInterval();
    } else if (koopman) {
        settings["control_representation"] = "exact";
        if (kind != "kmpc") {
            settings["feedforward"] = true;
            // principal_eigenfunctions' own twist; removing it is a law for one conjugate pair
            const auto rates = krom ? krom->continuousEigenvalues() : std::vector<std::complex<double>>{};
            if (krom && krom->coordinates().stateMap && krom->splitDimension() == 2 && !rates.empty() && rates[0].imag() != 0) {
                const auto& names = krom->coordinates().names;
                if (std::count(names.begin(), names.end(), "twist_re") && std::count(names.begin(), names.end(), "twist_im")) settings["twist"] = true;
            }
        }
    }
    if (kind == "lqr" || kind == "sdre" || kind == "mpc") {
        settings["Q"] = system->descriptor().stateDimension == 2 ? list({100.0, 1.0}) : J(100.0);
        settings["R"] = 1.0;
    }
    if (kind == "sdre") { clock = 0.005; if (configuration.identifier == "rpe") settings["control_limit"] = 8.0; }
    if (kind == "mpc" || kind == "kmpc") settings["horizon"] = 20.0;
    if (kind == "pid") { settings["Kp"] = 1.0; settings["Ki"] = 0.5; settings["Kd"] = 0.0; }
    if (kind == "lqr" || prescribed || !(clock > 0)) solver["control_evaluation"] = "continuous_rhs";
    else { solver["control_evaluation"] = "sampled"; solver["control_sample_time"] = clock; }
    J aim;
    if (kind == "lqr") aim = J(J::Object{{"kind", "constant"}, {"state", list(system->controlledInitialState())}});
    else if (!prescribed) aim = target(configuration.identifier, *system);
    return J(J::Object{{"settings", J(std::move(settings))}, {"target", std::move(aim)}, {"solver", J(std::move(solver))}});
}

}  // namespace dynsyslab::core
