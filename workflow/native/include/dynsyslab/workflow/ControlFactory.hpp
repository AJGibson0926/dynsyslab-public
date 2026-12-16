#pragma once

#include <dynsyslab/core/Integrator.hpp>
#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/LQR.hpp>
#include <dynsyslab/core/System.hpp>
#include <dynsyslab/workflow/Json.hpp>

#include <complex>
#include <cstddef>
#include <functional>
#include <memory>
#include <optional>
#include <utility>
#include <string>
#include <vector>

namespace dynsyslab::core { class FrozenHistoryTransform; class KoopmanModel; }

namespace dynsyslab::core { struct OnsetRamp; }

namespace dynsyslab::workflow {

// A "ramp" block {"duration": T, "start": t0 (0), "shape": "smooth" | "cosine" | "linear", "enabled": true}; none when
// absent, null, false or switched off.
[[nodiscard]] std::optional<dynsyslab::core::OnsetRamp> onsetRamp(const json::Value& ramp, const std::string& name);

// A resolved controller plus the target and provenance needed by the archive.
// State-space LQR/SDRE and Koopman KLQR remain separate controller families.
struct ControllerSetup {
    dynsyslab::core::ControlPolicy policy;
    dynsyslab::core::StateTargetFunction target; // optional state reference for plotting/provenance
    dynsyslab::core::StateTargetFunction observableTarget;
    std::vector<std::string> targetObservableNames;
    std::string targetSpace{"state"};
    std::string kind{"none"};
    std::string family{"none"};
    std::string evaluation{"none"};
    // An open-loop input that is the same function of time for every trajectory (a waveform, one tape): one signal drives
    // them all. Feedback computes one signal for each.
    bool sharedInput{false};
    std::string settingsCoordinates{"model"};
    double sampleTime{};
    json::Value modelBindingEvidence;
    // Optional clock-aligned diagnostics supplied by the composed runtime.
    std::function<void(std::size_t, core::NpzRecord&)> appendDiagnostics;
    // Optional per-trajectory input-design record archived as metadata.input_design (for
    // example the pair_id and polarity of a symmetric pulse pair).
    std::function<json::Value(std::size_t)> trajectoryMetadata;
    // Causal-history Koopman control (a plain coordinate law fed by the measured window): the pieces the measurement law
    // is made of, for first-order analysis (tracking_prediction): the law of the coordinates xi, the reference
    // xi_ref(t), the frozen transform, the measurement and the K-ROM. Empty for every other controller.
    dynsyslab::core::ScalarControlLaw historyCoordinateLaw;
    dynsyslab::core::StateTargetFunction historyCoordinateTarget;
    std::shared_ptr<const dynsyslab::core::FrozenHistoryTransform> historyTransform;
    std::string historyMeasurement, historyRepresentation;
    std::shared_ptr<const dynsyslab::core::KoopmanModel> historyModel;
    // history_exact: the law reads the state as well (its map is grad_xi psi * newest-sample weight * L_g y at x).
    std::function<double(double, const double*, const double*)> historyStateLaw;               // (time, xi, x)
    std::function<std::complex<double>(const double*, const double*)> historyInputMap;          // b of the first mode at (xi, x)

    // A Koopman law with states of its own (integral action, PID, KPID) frozen at (t, x): for controller_loops.
    std::function<dynsyslab::core::FrozenKoopmanFeedback(double, const std::vector<double>&, double)> frozenFeedback;

    explicit operator bool() const noexcept {
        return static_cast<bool>(policy);
    }
};

[[nodiscard]] ControllerSetup buildController(
    const json::Value& controllerSpec, const json::Value& solverSpec,
    const dynsyslab::core::ODESystem& system, std::size_t trajectoryCount,
    double defaultSampleTime, const std::vector<double>& linearizationState);

// The actuator-cap toggle shared by every controller: "control_limit" absent, null or
// false -> no cap; a positive number L -> [-L, L]; [low, high] -> that interval.
[[nodiscard]] std::optional<std::pair<double, double>> controlCap(const json::Value& controlLimit);

}  // namespace dynsyslab::workflow
