// The classical loop of a Koopman controller, frozen at a time along its target (docs/architecture/LINEAR_SYSTEMS_TOOLKIT.md).
//   {"name": "controller_loops", "settings": {"controller": {a solve's controller block, default the source run's own},
//      "solver": {likewise}, "times": [0, 20, 40], "state": [r, r'] (optional, default the target state), "frequency_points": 2000,
//      "step_responses": {...}, "root_locus": true}}
// The stage's source is the control run the report is about (it names the lineage); the plant is the K-ROM's own system.
//
// At each time t0 the plant is linearised at the operating point (x0, u0) by central differences,
//   x' = A x + B u,  y = C x,   A = df/dx, B = df/du,
// and the law is closed on it as u = -C(s) y, so that loop_analysis reads open loop, closed loop, margins and sensitivities.
//   state law (exact psi, ResDMD, psi(e(x)) of a static map)   y = x,  C(s) = -du/dx
//   causal-history law on a window of the measured echo        y = e,  C(s) = -sum_j w_j exp(-s (L-1-j) T), w_j = du/dy_j,
//     the delay line of the window; the sample interval T is the transform's (HistoryTrackingPrediction.hpp)
// A sampled law adds the zero-order hold, a delay of half a sample to first order (Astrom & Wittenmark, Computer-Controlled
// Systems, 3rd ed., 1997, sec. 7.3). The coefficients are frozen at t0 (the same frozen-coefficient reading as
// tracking_prediction); a law that keeps its own state or reads the state next to its window is refused.
#include "HistoryTrackingPrediction.hpp"
#include "KlqrAugmentation.hpp"
#include "ControllerLoopsSetup.hpp"
#include "PulseControlPostprocess.hpp"
#include "PostprocessInternal.hpp"

#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/workflow/ControlFactory.hpp>

#include <cmath>
#include <optional>
#include <sstream>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace c = dynsyslab::core;
using J = json::Value;

namespace {

J numbers(const std::vector<double>& v) {
    J::Array out;
    for (const double x : v) out.emplace_back(x);
    return J(std::move(out));
}

J matrixRows(const std::vector<double>& flat, std::size_t rows, std::size_t columns) {
    J::Array out;
    for (std::size_t i = 0; i < rows; ++i)
        out.push_back(numbers(std::vector<double>(flat.begin() + std::ptrdiff_t(i * columns), flat.begin() + std::ptrdiff_t((i + 1) * columns))));
    return J(std::move(out));
}

std::vector<double> flow(const c::ODESystem& plant, double t, const std::vector<double>& x, double u) {
    std::vector<double> d(x.size());
    plant.rhsWithInput(t, x.data(), u, d.data());
    return d;
}

}  // namespace

ControllerLoopSource prepareControllerLoopSource(const std::vector<std::filesystem::path>& sources, const J& settings) {
    if (sources.empty()) throw std::invalid_argument("controller_loops needs the control run as its source");
    // The controller, solver and initial state default to those the source run recorded about itself.
    const auto recorded = json::parse(c::readNpz(sources.front()).metadataJson());
    const auto pick = [&](const char* key, const char* recordedKey) { return settings.at(key).isNull() ? recorded.at(recordedKey) : settings.at(key); };
    const J base = pick("controller", "controller_configuration"), solver = pick("solver", "solver_configuration");
    const auto kind = base.at("kind").string();
    if (kind.empty() || kind == "pid" || (kind == "klqr" && klqrIsStateful(base.at("settings"))) || !base.at("settings").at("estimator").isNull())
        throw std::invalid_argument("controller_loops needs a controller whose input depends on the state and the time only");
    const auto kromPath = base.at("settings").at("krom").string();
    if (kromPath.empty()) throw std::invalid_argument("controller_loops: the controller names no K-ROM");
    const auto model = c::loadKoopmanModel(std::filesystem::u8path(kromPath));
    if (model.systemConfiguration().identifier.empty()) throw std::invalid_argument("controller_loops: the K-ROM names no system");
    auto plant = c::createSystem(model.systemConfiguration());
    const std::size_t n = plant->descriptor().stateDimension;
    const double step = solver.at("control_sample_time").number(0.001);
    std::vector<double> start;
    for (const auto& x : pick("initial_state", "initial_state").array()) start.push_back(x.number());
    if (start.empty()) start = plant->controlledInitialState();
    auto setup = buildController(base, solver, *plant, 1, step, start);
    if (!setup.target) throw std::invalid_argument("controller_loops needs a target in the states");
    if (setup.historyStateLaw) throw std::invalid_argument("controller_loops: a history law that also reads the state is not linearised here");
    const bool history = bool(setup.historyCoordinateLaw);
    if (!history && !setup.policy.value) throw std::invalid_argument("controller_loops: the controller has no scalar state law");
    const bool sampled = setup.policy.evaluation == c::ControlEvaluationMode::sampled && setup.policy.sampleTime > 0;

    std::optional<detail::HistoryLawPieces> law;
    c::ControlPolicy equivalent;
    if (history) {
        std::shared_ptr<const c::ODESystem> lawPlant = c::createSystem(model.systemConfiguration());
        law = detail::HistoryLawPieces{setup.historyCoordinateLaw, setup.target, setup.historyCoordinateTarget, setup.historyTransform,
            std::make_shared<const c::Observable>(plant->observableCatalog().at(setup.historyMeasurement)), setup.historyModel,
            setup.historyRepresentation, setup.historyStateLaw, setup.historyInputMap};
        equivalent = detail::historyEquivalentPolicy(lawPlant, *law, setup.policy.evaluation, setup.policy.sampleTime);
    }
    ControllerLoopSource out;
    out.policy = history ? equivalent : setup.policy;
    out.sampled = sampled; out.step = step; out.n = n;
    out.plant = std::move(plant); out.law = std::move(law); out.setup = std::move(setup);
    return out;
}

std::filesystem::path runControllerLoops(const std::vector<std::filesystem::path>& sources, const J& settings,
                                         const std::filesystem::path& root, const std::string& label) {
    auto source = prepareControllerLoopSource(sources, settings);
    const auto& plant = source.plant; const auto& setup = source.setup; const auto& law = source.law;
    const std::size_t n = source.n; const bool sampled = source.sampled, history = bool(law);
    const auto& value = source.policy.value;
    std::vector<double> times;
    for (const auto& t : settings.at("times").array()) times.push_back(t.number());
    if (times.empty()) times.push_back(0.0);
    J::Array loops;
    for (std::size_t k = 0; k < times.size(); ++k) {
        const double t0 = times[k];
        auto x0 = setup.target(t0);
        if (!settings.at("state").isNull()) {
            x0.clear();
            for (const auto& x : settings.at("state").array()) x0.push_back(x.number());
            if (x0.size() != n) throw std::invalid_argument("controller_loops: state has the wrong length");
        }
        const double u0 = value(0, t0, x0.data());
        std::vector<double> A(n * n), B(n);
        for (std::size_t j = 0; j < n; ++j) {
            const double h = 1e-6 * std::max(1.0, std::abs(x0[j]));
            auto up = x0, down = x0; up[j] += h; down[j] -= h;
            const auto fu = flow(*plant, t0, up, u0), fd = flow(*plant, t0, down, u0);
            for (std::size_t i = 0; i < n; ++i) A[i * n + j] = (fu[i] - fd[i]) / (2 * h);
        }
        const double hu = 1e-6 * std::max(1.0, std::abs(u0));
        const auto gu = flow(*plant, t0, x0, u0 + hu), gd = flow(*plant, t0, x0, u0 - hu);
        for (std::size_t i = 0; i < n; ++i) B[i] = (gu[i] - gd[i]) / (2 * hu);
        J::Object plantSpec{{"A", matrixRows(A, n, n)}, {"B", matrixRows(B, n, 1)}}, controller;
        if (!history) {
            std::vector<double> gain(n), identity(n * n, 0.0);
            for (std::size_t j = 0; j < n; ++j) {
                const double h = 1e-5 * std::max(1.0, std::abs(x0[j]));
                auto up = x0, down = x0; up[j] += h; down[j] -= h;
                gain[j] = -(value(0, t0, up.data()) - value(0, t0, down.data())) / (2 * h);
                identity[j * n + j] = 1;
            }
            plantSpec["C"] = matrixRows(identity, n, n);
            controller["gain"] = numbers(gain);
        } else {
            const auto C = detail::measurementGradient(*law, x0);
            const auto w = detail::historyWindowWeights(*law, t0, x0);
            const double T = law->transform->sampleInterval();
            const std::size_t rows = w.size();
            plantSpec["C"] = matrixRows(C, 1, n);
            J::Array taps;
            for (std::size_t j = 0; j < rows; ++j)
                taps.push_back(J(J::Object{{"delay", double(rows - 1 - j) * T}, {"gain", numbers({-w[j]})}}));
            controller["taps"] = J(std::move(taps));
        }
        loops.push_back(J(J::Object{{"name", "t" + std::to_string(k)}, {"label", "t = " + [&] { std::ostringstream s; s << t0; return s.str(); }()},
            {"plant", J(std::move(plantSpec))}, {"controller", J(std::move(controller))},
            {"input_delay", sampled ? 0.5 * setup.policy.sampleTime : 0.0}}));
    }
    J::Object analysis{{"loops", J(std::move(loops))}};
    for (const char* key : {"frequency_points", "root_locus", "root_locus_gains", "step_responses"})
        if (!settings.at(key).isNull()) analysis[key] = settings.at(key);
    return runLoopAnalysis(sources.front(), J(std::move(analysis)), root, label);
}

}  // namespace dynsyslab::workflow::postprocess_detail
