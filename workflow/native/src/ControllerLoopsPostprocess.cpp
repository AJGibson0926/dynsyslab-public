// The classical loop of a Koopman controller, frozen at a time along its target (docs/architecture/LINEAR_SYSTEMS_TOOLKIT.md).
//   {"name": "controller_loops", "settings": {"controller": {a solve's controller block, default the source run's own},
//      "solver": {likewise}, "times": [0, 20, 40] or {"start", "stop", "count"}, "state": [r, r'] (optional, default the target state), "frequency_points": 2000,
//      "step_responses": {...}, "root_locus": true, "minimum_phase": true, "plant_fit": {...}}} (the last two: LoopAnalysisPostprocess.cpp)
// The stage's source is the control run the report is about, or the K-ROM when the settings give the controller (no run is
// needed). A job without sources names its plant, {"system": {"name", "preset", "parameters"}}, and states the controller:
// any feedback law, with or without a K-ROM. The plant is the job's system when given, else the K-ROM's, else the run's.
// "times" {"start", "stop"} without a count chooses the times: one where neither the target nor the plant changes, else 41
// over the part of the interval in which the target does something new (TargetMotion.hpp). Each loop records its time,
// target state and input.
//
// At each time t0 the plant is linearised at the operating point (x0, u0) by central differences,
//   x' = A x + B u,  y = C x,   A = df/dx, B = df/du,
// and the law is closed on it as u = -C(s) y, so that loop_analysis reads open loop, closed loop, margins and sensitivities.
//   state law (exact psi, ResDMD, psi(e(x)) of a static map)   y = x,  C(s) = -du/dx
//   law with integrators or PID terms (pid, kpid, klqr with integral_action or pid_correction)
//                                                              y = x,  C(s) = D + C (sI - A)^-1 B  (KoopmanFrozenFeedback.cpp)
//   causal-history law on a window of the measured echo        y = e,  C(s) = -sum_j w_j exp(-s (L-1-j) T), w_j = du/dy_j,
//     the delay line of the window (poles: log mu / T of the frozen sampled loop, historyStepMatrix); the sample interval T is the transform's (HistoryTrackingPrediction.hpp)
// Along a moving target the report also holds "moving_loop": the rate at which errors decay along it, from the loop linearised about the
// target (Floquet multipliers when the target repeats), which the frozen loops do not decide (MovingLoop.hpp).
// A sampled law adds the zero-order hold, a delay of half a sample to first order (Astrom & Wittenmark, Computer-Controlled
// Systems, 3rd ed., 1997, sec. 7.3). The coefficients are frozen at t0 (the same frozen-coefficient reading as
// tracking_prediction); an estimator in the loop, or a window law that also reads the state, is refused.
#include "HistoryTrackingPrediction.hpp"
#include "JobDefaults.hpp"
#include "KlqrAugmentation.hpp"
#include "ControllerLoopsSetup.hpp"
#include "MovingLoop.hpp"
#include "PulseControlPostprocess.hpp"
#include "PostprocessInternal.hpp"

#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/numerics/Eigensystem.hpp>
#include <dynsyslab/workflow/ControlFactory.hpp>
#include <dynsyslab/workflow/TargetMotion.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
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

// Whether the plant's equations read the time: f at a generic state, at a few times.
bool timeDependent(const c::ODESystem& plant, const std::vector<double>& at, double start, double stop) {
    auto x = at;
    for (std::size_t j = 0; j < x.size(); ++j) x[j] += 0.037 * double(j + 1);
    const auto reference = flow(plant, start, x, 0.1);
    for (const double part : {0.137, 0.471, 0.829}) if (flow(plant, start + part * (stop - start), x, 0.1) != reference) return true;
    return false;
}

J pickTarget(const J& settings, const std::vector<std::filesystem::path>& sources) {
    if (!settings.at("controller").isNull() || sources.empty()) return settings.at("controller").at("target");
    return json::parse(c::readNpz(sources.front()).metadataJson()).at("controller_configuration").at("target");
}

// What the frozen loops cannot say: whether errors decay along the moving target (MovingLoop.hpp). Over one turn of a target that
// repeats this is exact for small errors; over any other stretch it is a mean rate. Null for a target that does not move.
J alongTarget(const ControllerLoopSource& source, const J& target, const std::vector<double>& times) {
    const bool changes = times.size() > 1 && timeDependent(*source.plant, source.setup.target(times.front()), times.front(), times.back());
    auto repeats = target.isNull() || changes ? std::nullopt : targetRepetition(target, source.setup.target);
    if (repeats && !repeats->moves) return {};
    if (repeats && repeats->period > 0 && targetSpan(target) <= repeats->from) repeats.reset();   // an onset to a fixed point
    const double start = repeats ? std::max(repeats->from, times.front()) : times.front(), span = repeats ? repeats->period : times.back() - times.front();
    if (!(span > 0)) return {};
    J::Object out{{"start", start}, {"span", span}, {"periodic", bool(repeats)}};
    try {
        const auto loop = movingLoop(source, start, span);
        const double rate = repeats ? loop.leadingExponent() : loop.meanRate();
        out["rate"] = rate;
        out["stable"] = rate < 0;
        out["steps"] = double(loop.steps);
        if (repeats) {
            J::Array multipliers;
            for (const auto& mu : loop.multipliers) if (std::abs(mu) > 1e-12 || multipliers.size() < 2) multipliers.push_back(numbers({mu.real(), mu.imag()}));
            out["multipliers"] = J(std::move(multipliers));
        }
    } catch (const std::exception& error) { out["reason"] = std::string(error.what()); }
    return J(std::move(out));
}

}  // namespace

ControllerLoopSource prepareControllerLoopSource(const std::vector<std::filesystem::path>& sources, const J& settings, bool dynamicLaw) {
    const auto& named = settings.at("system");
    if (sources.empty() && named.isNull()) throw std::invalid_argument("controller_loops needs the control run as its source, or a system");
    // The controller, solver and initial state default to those the source run recorded about itself.
    const auto recorded = sources.empty() ? J(J::Object{}) : json::parse(c::readNpz(sources.front()).metadataJson());
    const auto pick = [&](const char* key, const char* recordedKey) { return settings.at(key).isNull() ? recorded.at(recordedKey) : settings.at(key); };
    const J base = pick("controller", "controller_configuration"), solver = pick("solver", "solver_configuration");
    const auto kind = base.at("kind").string();
    if (kind.empty() || kind == "none" || (!dynamicLaw && (kind == "pid" || kind == "kpid" || (kind == "klqr" && klqrIsStateful(base.at("settings"))))) || !base.at("settings").at("estimator").isNull())
        throw std::invalid_argument("controller_loops needs a controller whose input depends on the state and the time only");
    const auto kromPath = base.at("settings").at("krom").string();
    if (kromPath.empty() && (kind == "klqr" || kind == "kpid" || kind == "kmpc")) throw std::invalid_argument("controller_loops: the controller names no K-ROM");
    c::SystemConfiguration configuration;
    if (!named.isNull()) {
        configuration.identifier = systemIdentifier(named.at("name").string(named.at("identifier").string()));
        configuration.preset = named.at("preset").string();
        for (const auto& [name, value] : named.at("parameters").object()) configuration.parameters[name] = value.number();
    } else if (!kromPath.empty()) configuration = c::loadKoopmanModel(std::filesystem::u8path(kromPath)).systemConfiguration();
    else {
        SourceData run; run.path = sources.front(); run.metadataJson = json::dump(recorded);
        configuration = systemConfiguration(run);
        configuration.driver = {};   // the law is the whole input
    }
    if (configuration.identifier.empty()) throw std::invalid_argument("controller_loops: neither the job nor the K-ROM names a system");
    auto plant = c::createSystem(configuration);
    const std::size_t n = plant->descriptor().stateDimension;
    const double step = solver.at("control_sample_time").number(jobDefault("controller-loops-postprocess.control_sample_time"));
    std::vector<double> start;
    for (const auto& x : pick("initial_state", "initial_state").array()) start.push_back(x.number());
    if (start.empty()) start = plant->controlledInitialState();
    auto setup = buildController(base, solver, *plant, 1, step, start);
    if (!setup.target) throw std::invalid_argument("controller_loops needs a target in the states");
    if (setup.historyStateLaw) throw std::invalid_argument("controller_loops: a history law that also reads the state is not linearised here");
    if (!setup.policy.additiveMatrix.empty()) throw std::invalid_argument("controller_loops: a law acting through its own input matrix (additive_state) is not linearised here");
    const bool history = bool(setup.historyCoordinateLaw);
    if (!history && !setup.policy.value) throw std::invalid_argument("controller_loops: the controller has no scalar state law");
    const bool sampled = setup.policy.evaluation == c::ControlEvaluationMode::sampled && setup.policy.sampleTime > 0;

    std::optional<detail::HistoryLawPieces> law;
    c::ControlPolicy equivalent;
    if (history) {
        std::shared_ptr<const c::ODESystem> lawPlant = c::createSystem(configuration);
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
    auto source = prepareControllerLoopSource(sources, settings, true);
    const auto& plant = source.plant; const auto& setup = source.setup; const auto& law = source.law;
    const std::size_t n = source.n; const bool sampled = source.sampled, history = bool(law);
    const auto& value = source.policy.value;
    std::vector<double> times;
    if (const auto& grid = settings.at("times"); std::holds_alternative<J::Object>(grid.storage())) {
        const double start = grid.at("start").number(0.0);
        double stop = grid.at("stop").number(start);
        const double count = grid.at("count").number(jobDefault("controller-loops-postprocess.count"));
        if (grid.at("count").isNull() && stop > start && !timeDependent(*plant, setup.target(start), start, stop)) {
            const auto& aim = settings.at("controller").at("target");
            const double span = aim.isNull() ? std::numeric_limits<double>::infinity() : targetSpan(aim);
            stop = std::min(stop, start + span);
            if (!(span > 0)) times.push_back(start);
        }
        if (times.empty()) {
            if (!(stop > start) || !(count >= 2) || count > 2000) throw std::invalid_argument("controller_loops times: start < stop and 2 to 2000 of them");
            for (std::size_t k = 0; k < std::size_t(count); ++k) times.push_back(start + (stop - start) * double(k) / (std::size_t(count) - 1));
        }
    } else for (const auto& t : grid.array()) times.push_back(t.number());
    if (times.empty()) times.push_back(0.0);
    const auto& dynamic = setup.frozenFeedback;
    if (dynamic && !settings.at("state").isNull()) throw std::invalid_argument("controller_loops: a law with integrators is read on its target; leave out state");
    if (dynamic && !std::is_sorted(times.begin(), times.end())) throw std::invalid_argument("controller_loops: give increasing times");
    J::Array loops;
    for (std::size_t k = 0; k < times.size(); ++k) {
        const double t0 = times[k];
        auto x0 = setup.target(t0);
        if (!settings.at("state").isNull()) {
            x0.clear();
            for (const auto& x : settings.at("state").array()) x0.push_back(x.number());
            if (x0.size() != n) throw std::invalid_argument("controller_loops: state has the wrong length");
        }
        // A law with integrators is read at rest: along the target they would add up errors no run makes.
        const auto law0 = dynamic ? dynamic(t0, x0, setup.policy.sampleTime) : dynsyslab::core::FrozenKoopmanFeedback{};
        const double u0 = dynamic ? law0.input.at(0) : value(0, t0, x0.data());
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
        std::vector<double> identity(n * n, 0.0);
        for (std::size_t j = 0; j < n; ++j) identity[j * n + j] = 1;
        J sampledPoles;
        if (dynamic) {
            plantSpec["C"] = matrixRows(identity, n, n);
            if (!law0.states) controller["gain"] = numbers(law0.D);
            else {
                controller["A"] = matrixRows(law0.A, law0.states, law0.states);
                controller["B"] = matrixRows(law0.B, law0.states, n);
                controller["C"] = matrixRows(law0.C, 1, law0.states);
                controller["D"] = matrixRows(law0.D, 1, n);
            }
        } else if (!history) {
            std::vector<double> gain(n);
            for (std::size_t j = 0; j < n; ++j) {
                const double h = 1e-5 * std::max(1.0, std::abs(x0[j]));
                auto up = x0, down = x0; up[j] += h; down[j] -= h;
                gain[j] = -(value(0, t0, up.data()) - value(0, t0, down.data())) / (2 * h);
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
            const auto step = detail::historyStepMatrix(*plant, *law, source.policy, t0);
            J::Array poles;
            for (const std::complex<double> mu : numerics::eigensystem(step.F, step.size, false).eigenvalues)
                if (std::abs(mu) > 1e-4) poles.push_back(numbers({std::log(std::abs(mu)) / T, std::arg(mu) / T}));
            sampledPoles = J(std::move(poles));
        }
        loops.push_back(J(J::Object{{"name", "t" + std::to_string(k)}, {"label", "t = " + [&] { std::ostringstream s; s << t0; return s.str(); }()},
            {"plant", J(std::move(plantSpec))}, {"controller", J(std::move(controller))},
            {"input_delay", sampled ? 0.5 * setup.policy.sampleTime : 0.0}, {"time", t0}, {"state", numbers(x0)}, {"input", u0},
            {"sampled_poles", sampledPoles}}));
    }
    J::Object analysis{{"loops", J(std::move(loops))}};
    if (settings.at("state").isNull()) if (auto moving = alongTarget(source, pickTarget(settings, sources), times); !moving.isNull()) analysis["moving_loop"] = std::move(moving);
    for (const char* key : {"frequency_points", "root_locus", "root_locus_gains", "step_responses", "minimum_phase", "plant_fit"})
        if (!settings.at(key).isNull()) analysis[key] = settings.at(key);
    if (sources.empty()) return runInlineLoopAnalysis(J(std::move(analysis)), root, label);
    return runLoopAnalysis(sources.front(), J(std::move(analysis)), root, label);
}

}  // namespace dynsyslab::workflow::postprocess_detail
