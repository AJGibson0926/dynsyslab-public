#include "ControllerJob.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/ControlDefaults.hpp>
#include <dynsyslab/core/EstimatorDefaults.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/KoopmanModel.hpp>
#include <dynsyslab/core/Targets.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>

namespace dsl {
namespace {
namespace c = dynsyslab::core;
using J = json::Value;

constexpr const char* kSines = "sum of sines";
constexpr const char* kFixed = "fixed state";
constexpr const char* kFormula = "formula in t";

std::string text(double v) { char out[40]; std::snprintf(out, sizeof out, "%.6g", v); return out; }
std::string text(const std::vector<double>& v) {
    std::string out;
    for (const double x : v) out += (out.empty() ? "" : ", ") + text(x);
    return out;
}

const std::string& raw(const ControllerValues& values, const std::string& key) {
    static const std::string empty;
    const auto found = values.find(key);
    return found == values.end() ? empty : found->second;
}

std::vector<double> numbers(const ControllerValues& values, const std::string& key) {
    auto entry = raw(values, key);
    std::replace_if(entry.begin(), entry.end(), [](char ch) { return ch == ',' || ch == ';' || ch == '[' || ch == ']'; }, ' ');
    std::istringstream in(entry);
    std::vector<double> out;
    for (std::string word; in >> word;) {
        std::size_t used = 0;
        double value = 0;
        try { value = std::stod(word, &used); } catch (const std::exception&) {}
        if (used != word.size() || !std::isfinite(value)) throw std::invalid_argument("\"" + word + "\" is not a number (" + key + ")");
        out.push_back(value);
    }
    return out;
}

double number(const ControllerValues& values, const std::string& key) {
    const auto v = numbers(values, key);
    if (v.size() != 1) throw std::invalid_argument("Enter one number for " + key);
    return v.front();
}

J array(const std::vector<double>& v) {
    J::Array out;
    for (const double x : v) out.emplace_back(x);
    return J(std::move(out));
}

// Left out of the job when the field is empty; one number, or a list.
void put(J::Object& object, const char* key, const ControllerValues& values) {
    const auto v = numbers(values, key);
    if (v.size() == 1) object[key] = v.front();
    else if (!v.empty()) object[key] = array(v);
}

void require(const ControllerValues& values, std::initializer_list<const char*> keys) {
    for (const char* key : keys) if (numbers(values, key).empty()) throw std::invalid_argument(std::string("Enter a value for ") + key);
}

J target(const ControllerPlant& plant, const ControllerValues& values) {
    const auto n = plant.states.size();
    const auto& kind = raw(values, "target");
    J state;
    if (kind == kFormula) {
        J::Array components;
        for (std::size_t j = 0; j < n; ++j) components.emplace_back(raw(values, "formula" + std::to_string(j + 1)));
        state = J(J::Object{{"kind", "expression"}, {"components", J(std::move(components))}});
    } else if (kind == kFixed || kind == kSines) {
        auto offset = numbers(values, "centre");
        if (offset.size() != n) throw std::invalid_argument("The centre needs " + std::to_string(n) + " numbers, one per state");
        if (kind == kFixed) state = J(J::Object{{"kind", "constant"}, {"state", array(offset)}});
        else {
            const auto amplitudes = numbers(values, "amplitudes"), frequencies = numbers(values, "frequencies");
            auto phases = numbers(values, "phases");
            if (phases.empty()) phases.assign(amplitudes.size(), 0.0);
            if (amplitudes.empty() || amplitudes.size() != frequencies.size() || amplitudes.size() != phases.size())
                throw std::invalid_argument("Give as many amplitudes as angular frequencies (and phases)");
            state = J(J::Object{{"kind", "waveform"}, {"offset", array(offset)}, {"amplitudes", array(amplitudes)},
                                {"angular_frequencies", array(frequencies)}, {"phases_rad", array(phases)}});
        }
    } else state = J(J::Object{{"kind", "rpe_canonical"}, {"name", kind}});
    if (plant.historyClock <= 0) return state;
    return J(J::Object{{"space", "observable"}, {"kind", "from_state"}, {"state_target", state}});
}

J controller(const std::string& kind, const ControllerPlant& plant, const ControllerValues& values) {
    J::Object s{{"krom", plant.krom.generic_u8string()}, {"control_representation", raw(values, "input_map")}};
    if (kind == "kpid") {
        require(values, {"Kp"});
        for (const char* key : {"Kp", "Ki", "Kd", "derivative_filter_time", "integrator_limit"}) put(s, key, values);
    } else {
        require(values, {"Q", "R"});
        put(s, "Q", values);
        put(s, "R", values);
    }
    if (kind == "kmpc") { require(values, {"horizon"}); put(s, "horizon", values); }
    if (kind != "kmpc") {
        if (kind != "kpid") put(s, "loop_rate", values);
        if (raw(values, "feedforward") == "yes") s["feedforward"] = true;
        if (raw(values, "twist") == "yes") s["twist"] = true;
        if (kind == "klqr" && raw(values, "moving_target") == "yes") s["moving_target"] = true;
    }
    if (kind == "klqr_integral" || kind == "klqr_pid") {
        const auto component = number(values, "tracked_state");
        if (!(component >= 1) || component != std::floor(component)) throw std::invalid_argument("tracked_state is 1, 2, ...");
        J::Object channel{{"reconstruction", raw(values, "readout")}, {"components", array({component - 1})}};
        if (kind == "klqr_integral") { require(values, {"penalty"}); put(channel, "penalty", values); s["integral_action"] = J(std::move(channel)); }
        else {
            for (const char* key : {"Kp", "Ki", "Kd", "derivative_filter_time"}) put(channel, key, values);
            s["pid_correction"] = J(std::move(channel));
        }
    }
    put(s, "control_limit", values);
    const auto name = kind == "kpid" || kind == "kmpc" ? kind : std::string("klqr");
    return J(J::Object{{"kind", name}, {"settings", J(std::move(s))}, {"target", target(plant, values)}});
}

J solver(const std::string& kind, const ControllerPlant& plant, const ControllerValues& values) {
    J::Object out{{"method", "automatic"}, {"rtol", 1e-8}, {"atol", 1e-10}};
    const double clock = plant.historyClock > 0 ? plant.historyClock : number(values, "sample_time");
    const bool needsClock = kind != "klqr";
    if (!(clock >= 0) || (needsClock && clock == 0)) throw std::invalid_argument("This law runs on a clock: enter a positive sample time");
    if (clock > 0) { out["control_evaluation"] = "sampled"; out["control_sample_time"] = clock; }
    return J(std::move(out));
}

}  // namespace

const std::vector<ControllerKind>& controllerKinds() {
    static const std::vector<ControllerKind> kinds{
        {"klqr", "KLQR", "Linear-quadratic regulator on the eigenfunction values: Q weighs the lifted error, R the input."},
        {"klqr_integral", "KLQR + integral action", "KLQR with the integral of one tracked state added to the model, which removes a constant offset."},
        {"klqr_pid", "KLQR + PID correction", "KLQR with a PID on one tracked state's error added to its input."},
        {"kpid", "KPID", "PID on the lifted error along the input direction. Kp is the rate at which the error decays."},
        {"kmpc", "KMPC", "Model predictive control: the lifted error over a horizon is minimised at every sample, within the input limit."},
    };
    return kinds;
}

ControllerPlant controllerPlant(const std::filesystem::path& krom) {
    ControllerPlant out;
    out.krom = krom;
    const auto model = c::loadKoopmanModel(krom);
    const auto& system = model.systemConfiguration();
    if (system.identifier.empty()) throw std::runtime_error("This K-ROM names no system, so no controller can be built for it");
    const auto plant = c::createSystem(system);
    out.system = system.identifier;
    out.parameters = system.parameters;
    out.states = plant->descriptor().stateLabels.size() == plant->descriptor().stateDimension ? plant->descriptor().stateLabels : plant->descriptor().stateNames;
    out.rest = plant->controlledInitialState();
    out.modes = model.spectrum().size();
    for (const auto& item : model.reconstructions()) out.readouts.push_back(item.first);
    const bool history = model.coordinates().computableFromMeasurements();
    if (history) {
        out.historyClock = model.spectrum().sampleInterval();
    } else out.representations.push_back("exact");
    for (const auto& item : model.controlMaps()) out.representations.push_back(item.first);
    if (history) out.representations.push_back("history_exact");   // last: controller_loops does not linearise it
    for (const char* law : {"klqr", "kpid", "kmpc"}) out.defaults[law] = c::controlDefaults(law, system, &model);
    return out;
}

std::vector<ControllerField> controllerFields(const std::string& kind, const ControllerPlant& plant) {
    std::vector<ControllerField> f;
    const std::string law = "Law", aim = "Target", analysis = "Analysis";
    const auto found = plant.defaults.find(kind.rfind("klqr", 0) == 0 ? "klqr" : kind);
    const J defaults = found == plant.defaults.end() ? J{} : found->second;
    const auto given = [](const J& value) {
        std::string out;
        if (std::holds_alternative<J::Array>(value.storage())) for (const auto& v : value.array()) out += (out.empty() ? "" : ", ") + text(v.number());
        else if (std::holds_alternative<double>(value.storage())) out = text(value.number());
        return out;
    };
    const auto& usual = defaults.at("settings");
    const auto& path = defaults.at("target");
    const bool waves = path.at("kind").string() == "waveform";
    const auto add = [&](const std::string& section, const char* key, const std::string& label, const std::string& value, const std::string& help,
                         std::vector<std::string> choices = {}) { f.push_back({key, label, value, help, std::move(choices), section}); };
    const std::vector<std::string> toggle{"no", "yes"};
    if (kind == "kpid") {
        add(law, "Kp", "Kp (rate of the loop)", given(usual.at("Kp")), "The lifted error along the input decays at about this rate");
        add(law, "Ki", "Ki", given(usual.at("Ki")), "Integral of the lifted error; 0 for none");
        add(law, "Kd", "Kd", given(usual.at("Kd")), "Filtered derivative of the lifted error; 0 for none");
        add(law, "derivative_filter_time", "Derivative filter time", "0.01", "Time constant of the derivative's filter");
        add(law, "integrator_limit", "Integrator limit", "", "Largest integral state; empty for none");
    } else {
        add(law, "Q", "Q", given(usual.at("Q")), "Weight of the lifted error. One number counts once per stored eigenfunction, so a conjugate pair has 2Q on each of its two coordinates; a list [q, q] gives q on each");
        add(law, "R", "R", given(usual.at("R")), "Weight of the input");
    }
    if (kind == "klqr_integral" || kind == "klqr_pid") {
        const auto state = std::find(plant.readouts.begin(), plant.readouts.end(), "state") != plant.readouts.end() || plant.readouts.empty() ? "state" : plant.readouts.front();
        add(law, "readout", "Readout", state, "The K-ROM's reconstruction that gives the tracked quantity", plant.readouts);
        add(law, "tracked_state", "Tracked component (1, 2, ...)", "1", "Component of the readout whose error is corrected");
    }
    if (kind == "klqr_integral") add(law, "penalty", "Integral penalty", "50", "Weight of the error's integral");
    if (kind == "klqr_pid") {
        add(law, "Kp", "PID Kp", "1", "Proportional gain on the tracked error");
        add(law, "Ki", "PID Ki", "0.5", "Integral gain");
        add(law, "Kd", "PID Kd", "0", "Derivative gain");
        add(law, "derivative_filter_time", "Derivative filter time", "0.01", "Time constant of the derivative's filter");
    }
    if (kind == "kmpc") add(law, "horizon", "Horizon (samples)", given(usual.at("horizon")), "Number of samples predicted ahead");
    if (kind != "kmpc") {
        if (kind != "kpid") add(law, "loop_rate", "Loop rate", "", "Scales R by |B|^2 so that the loop keeps this rate, or low, high; empty: R as given");
        add(law, "feedforward", "Feedforward", usual.at("feedforward").boolean(false) ? "yes" : "no", "Adds the input that holds the moving target", toggle);
        add(law, "twist", "Remove the twist", usual.at("twist").boolean(false) ? "yes" : "no", "For K-ROMs built with a twist", toggle);
        if (kind == "klqr") add(law, "moving_target", "Gain for the moving target", "no", "Solves the gain along the target, motion included; for targets that move as fast as the mode", toggle);
    }
    add(law, "control_limit", "Input limit", "", "Largest |u|, or low, high; empty for none");
    add(law, "input_map", "Input map", plant.representations.front(), "exact: grad psi times the input vector field; others are stored with the K-ROM", plant.representations);

    std::vector<std::string> kinds{kSines, kFixed, kFormula};
    if (plant.system == "rpe" && plant.states.size() == 2) for (const auto& t : c::rpeControlTargets()) kinds.push_back(t.name);
    add(aim, "target", "Target", waves ? kSines : kFixed, "The motion the controller follows", kinds);
    const auto& rest = plant.rest;
    add(aim, "centre", "Centre (one per state)", waves ? given(path.at("offset")) : text(rest), "The fixed state, or what the sines are about");
    add(aim, "amplitudes", "Amplitudes", given(path.at("amplitudes")), "Of the first state; the second is its derivative");
    add(aim, "frequencies", "Angular frequencies", given(path.at("angular_frequencies")), "Radians per model time unit");
    add(aim, "phases", "Phases (rad)", given(path.at("phases_rad")), "One per sine");
    for (std::size_t j = 0; j < plant.states.size(); ++j)
        f.push_back({"formula" + std::to_string(j + 1), plant.states[j] + " =", j < rest.size() ? text(rest[j]) : "0", "A formula in t, such as 1 + 0.2*sin(t)", {}, aim});
    add(analysis, "start", "From time", "0", "First time along the target");
    add(analysis, "stop", "To time", "10", "Last time along the target");
    add(analysis, "count", "Number of times", "41", "The loop is linearised at each one");
    add(analysis, "frequency_points", "Frequencies per curve", "400", "Points of each Nyquist and Bode curve");
    if (plant.historyClock <= 0)
        add(analysis, "sample_time", "Control sample time", given(defaults.at("solver").at("control_sample_time")), kind == "klqr" ? "0: the law acts continuously" : "This law runs on a clock");
    add(analysis, "initial_state", "Start the run from", text(rest), "Initial state of Simulate, one number per state");
    return f;
}

bool controllerFieldShown(const ControllerField& field, const ControllerValues& values) {
    const auto& kind = raw(values, "target");
    if (field.key == "centre") return kind == kSines || kind == kFixed;
    if (field.key == "amplitudes" || field.key == "frequencies" || field.key == "phases") return kind == kSines;
    if (field.key.rfind("formula", 0) == 0) return kind == kFormula;
    return true;
}

json::Value controllerLoopsJob(const std::string& kind, const ControllerPlant& plant, const ControllerValues& values) {
    const double start = number(values, "start"), stop = number(values, "stop"), count = number(values, "count");
    if (!(stop > start) || !(count >= 2) || count != std::floor(count)) throw std::invalid_argument("Give a last time after the first one and at least 2 times");
    J::Object settings{{"controller", controller(kind, plant, values)}, {"solver", solver(kind, plant, values)}, {"initial_state", array(plant.rest)},
        {"times", J(J::Object{{"start", start}, {"stop", stop}, {"count", count}})}, {"frequency_points", number(values, "frequency_points")}};
    return J(J::Object{{"schema", "dynsyslab.compute-job/v1"}, {"kind", "postprocess"},
        {"label", "Loop along the target, " + (kind.rfind("klqr", 0) == 0 ? std::string("KLQR") : kind == "kpid" ? "KPID" : "KMPC")},
        {"sources", J(J::Array{J(plant.krom.generic_u8string())})},
        {"methods", J(J::Array{J(J::Object{{"name", "controller_loops"}, {"settings", J(std::move(settings))}})})}});
}

json::Value controllerRunJob(const std::string& kind, const ControllerPlant& plant, const ControllerValues& values) {
    const auto initial = numbers(values, "initial_state");
    if (initial.size() != plant.states.size()) throw std::invalid_argument("The initial state needs one number per state");
    const double start = number(values, "start"), stop = number(values, "stop");
    if (!(stop > start)) throw std::invalid_argument("Give a last time after the first one");
    J::Object parameters;
    for (const auto& [name, value] : plant.parameters) parameters[name] = value;
    return J(J::Object{{"schema", "dynsyslab.compute-job/v1"}, {"kind", "solve"},
        {"label", plant.system + " with " + (kind.rfind("klqr", 0) == 0 ? "KLQR" : kind == "kpid" ? "KPID" : "KMPC")},
        {"system", J(J::Object{{"name", plant.system}, {"parameters", J(std::move(parameters))}})},
        {"time", J(J::Object{{"start", start}, {"stop", stop}, {"output_step", (stop - start) / 4000}})},
        {"initial_conditions", J(J::Object{{"mode", "explicit"}, {"count", 1.0}, {"clusters", 1.0}, {"values", J(J::Array{array(initial)})}})},
        {"controller", controller(kind, plant, values)}, {"solver", solver(kind, plant, values)},
        {"archive", J(J::Object{{"enabled", true}})}});
}

json::Value kromExtractJob(const Payload& payload) {
    if (payload.selectedModes.empty()) throw std::invalid_argument("Click the eigenvalues to keep first (Shift adds, Alt removes)");
    std::string source;
    std::set<std::size_t> modes;
    J::Array members;
    for (const auto id : payload.selectedModes) {
        const auto choice = id < payload.spectralChoices.size() ? payload.spectralChoices[id] : SpectralChoice{payload.source, id, {}, 0};
        if (source.empty()) source = choice.source;
        else if (source != choice.source) throw std::invalid_argument("The selected eigenvalues come from different K-ROMs; select from one at a time");
        if (choice.exponents.empty()) { modes.insert(choice.mode); continue; }
        J::Array powers;
        for (const auto n : choice.exponents) powers.emplace_back(double(n));
        if (choice.lattice) members.emplace_back(J::Object{{"lattice", double(choice.lattice)}, {"powers", J(std::move(powers))}});
        else members.emplace_back(std::move(powers));
    }
    J::Object settings;
    if (!modes.empty()) {
        J::Array list;
        for (const auto j : modes) list.emplace_back(double(j));
        settings["selected_modes"] = J(std::move(list));
    }
    const auto count = modes.size() + members.size();
    if (!members.empty()) settings["lattice_members"] = J(std::move(members));
    return J(J::Object{{"schema", "dynsyslab.compute-job/v1"}, {"kind", "postprocess"},
        {"label", "K-ROM of " + std::to_string(count) + (count == 1 ? " eigenvalue" : " eigenvalues") + " from " + std::filesystem::u8path(source).stem().u8string()},
        {"sources", J(J::Array{J(source)})},
        {"methods", J(J::Array{J(J::Object{{"name", "krom_extract"}, {"settings", J(std::move(settings))}})})}});
}

json::Value kromEstimatorReadoutJob(const std::filesystem::path& krom) {
    const auto model = dynsyslab::core::loadKoopmanModel(krom);
    if (!model.hasPhysicalSystem()) return {};
    J::Array readouts;
    for (const auto& name : dynsyslab::core::estimatorReadouts(model.systemConfiguration()))
        if (!model.hasReconstruction(name)) readouts.emplace_back(J::Object{{"name", J(name)}, {"kind", J("fit")}});
    if (readouts.empty()) return {};
    return J(J::Object{{"schema", "dynsyslab.compute-job/v1"}, {"kind", "postprocess"},
        {"label", "estimator readouts of " + krom.stem().u8string()}, {"sources", J(J::Array{J(krom.u8string())})},
        {"methods", J(J::Array{J(J::Object{{"name", "krom_readout"}, {"settings", J(J::Object{{"readouts", J(std::move(readouts))}})}})})}});
}

std::string loopSummary(const json::Value& meta) {
    std::size_t total = 0, stable = 0;
    struct Worst { double value = std::numeric_limits<double>::infinity(), time = 0; } phase, gain, delay, distance;
    for (const auto& name : meta.at("loop_names").array()) {
        const auto& loop = meta.at("loop_robustness").at(name.string());
        const double t = loop.at("time").number();
        ++total;
        stable += loop.at("closed_loop_stable").boolean(false) ? 1 : 0;
        const auto take = [&](Worst& worst, const char* key) {
            const double v = loop.at(key).number(std::numeric_limits<double>::infinity());
            if (v < worst.value) worst = {v, t};
        };
        take(phase, "phase_margin_deg"); take(gain, "gain_margin_upper"); take(delay, "delay_margin"); take(distance, "minimum_return_difference");
    }
    const auto show = [&](const char* label, const Worst& w, const char* unit) {
        return std::string(label) + (std::isfinite(w.value) ? text(w.value) + unit + " at t = " + text(w.time) : std::string("unlimited"));
    };
    return (stable == total ? "Stable at all " + std::to_string(total) + " times" : "Stable at " + std::to_string(stable) + " of " + std::to_string(total) + " times")
        + ".  Smallest phase margin " + show("", phase, " deg") + ";  gain margin " + show("", gain, "x")
        + ";  delay margin " + show("", delay, "") + ";  min |1 + L| " + show("", distance, "") + ".";
}

}  // namespace dsl
