// `loop_analysis` post-processing: classical analysis of feedback loops closed with a GIVEN controller (static
// gain, state space, transfer function, delay taps, input delay), several loops side by side in one archive,
// so a model's loop and the plant's own loop can be compared. Nothing is designed here; `linear_systems` does
// the design. References: core/LoopAnalysis.hpp (Nyquist 1932; Evans 1948; Astrom & Murray 2008).
#include <dynsyslab/core/LongPath.hpp>
#include "PostprocessInternal.hpp"
#include "JobDefaults.hpp"

#include <dynsyslab/core/ControlDesign.hpp>
#include <dynsyslab/core/FrequencyResponseFit.hpp>
#include <dynsyslab/core/LoopAnalysis.hpp>
#include <dynsyslab/core/SystemNorms.hpp>

#include <cmath>
#include <complex>
#include <cstdint>
#include <set>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace {
using namespace dynsyslab::core;
using Cx = std::complex<double>;

json::Value finite(double v) { return std::isfinite(v) ? json::Value(v) : json::Value{}; }

std::vector<double> row(const json::Value& value, const std::string& what) {
    std::vector<double> out;
    for (const auto& item : value.array()) {
        out.push_back(item.number(std::nan("")));
        if (!std::isfinite(out.back())) throw std::invalid_argument(what + " must hold finite numbers");
    }
    return out;
}

// A matrix as a list of rows, or one row as a flat list.
std::vector<double> matrix(const json::Value& value, std::size_t rows, std::size_t columns, const std::string& what) {
    std::vector<double> out;
    const auto& items = value.array();
    if (!items.empty() && std::holds_alternative<json::Value::Array>(items.front().storage())) {
        if (items.size() != rows) throw std::invalid_argument(what + " has the wrong number of rows");
        for (const auto& item : items) {
            const auto r = row(item, what);
            if (r.size() != columns) throw std::invalid_argument(what + " has the wrong number of columns");
            out.insert(out.end(), r.begin(), r.end());
        }
    } else out = row(value, what);
    if (out.size() != rows * columns) throw std::invalid_argument(what + " has the wrong size");
    return out;
}

std::size_t length(const json::Value& m, const char* what) {
    if (m.at(what).array().empty()) throw std::invalid_argument(std::string("missing matrix ") + what);
    return m.at(what).array().size();
}

// The plant: the loop's "plant" object {A, B, C[, D]}, else the same arrays of the source archive.
StateSpaceModel plantModel(const json::Value& spec, const NpzRecord& source) {
    if (!spec.isNull()) {
        const std::size_t n = length(spec, "A"), p = length(spec, "C");
        const bool flatC = !std::holds_alternative<json::Value::Array>(spec.at("C").array().front().storage());
        const std::size_t outputs = flatC ? 1 : p;
        return makeStateSpace(matrix(spec.at("A"), n, n, "plant A"), matrix(spec.at("B"), n, 1, "plant B"),
            matrix(spec.at("C"), outputs, n, "plant C"),
            spec.at("D").isNull() ? std::vector<double>{} : matrix(spec.at("D"), outputs, 1, "plant D"), n, 1, outputs);
    }
    for (const char* name : {"A", "B", "C"})
        if (!source.contains(name)) throw std::invalid_argument("loop_analysis needs \"plant\": {A, B, C} or a source archive holding them");
    const auto& a = source.at("A"); const auto& c = source.at("C");
    if (a.shape.size() != 2 || c.shape.size() != 2) throw std::invalid_argument("source A and C must be matrices");
    return makeStateSpace(a.doubles(), source.at("B").doubles(), c.doubles(),
        source.contains("D") ? source.at("D").doubles() : std::vector<double>{}, a.shape[0], 1, c.shape[0]);
}

FeedbackController controllerModel(const json::Value& spec, std::size_t p, double inputDelay) {
    if (spec.isNull()) throw std::invalid_argument("each loop needs a controller");
    FeedbackController c;
    c.rational.inputs = p; c.rational.outputs = 1;
    const bool scalar = !spec.at("pid").isNull() || !spec.at("zeros").isNull() || !spec.at("poles").isNull();
    if (scalar && p != 1) throw std::invalid_argument("PID and zero-pole controllers need a single plant output");
    if (!spec.at("pid").isNull()) {
        const auto& pid = spec.at("pid");
        std::vector<double> k{pid.at("kp").number(), pid.at("ki").number(), pid.at("kd").number()};
        const auto& zn = pid.at("ziegler_nichols");
        if (!zn.isNull()) k = zieglerNichols(zn.at("type").string("pid"), zn.at("ultimate_gain").number(),
                                             zn.at("ultimate_period").number());
        const double filter = pid.at("filter_time").number(k[2] != 0 ? 0.1 * k[2] / std::max(std::abs(k[0]), 1e-300) : 0.0);
        c.rational = pidModel(k[0], k[1], k[2], filter);
    } else if (scalar) {
        const auto roots = [&](const char* key) {
            std::vector<Cx> out;
            if (spec.at(key).isNull()) return out;
            for (const auto& item : spec.at(key).array()) {
                if (std::holds_alternative<json::Value::Array>(item.storage())) {
                    const auto z = row(item, key);
                    if (z.size() != 2) throw std::invalid_argument("complex roots are [re, im]");
                    out.emplace_back(z[0], z[1]);
                } else out.emplace_back(item.number(std::nan("")), 0.0);
            }
            return out;
        };
        c.rational = zeroPoleGainModel(roots("zeros"), roots("poles"), spec.at("overall_gain").number(1.0));
    } else if (!spec.at("gain").isNull()) c = staticController(matrix(spec.at("gain"), 1, p, "controller gain"));
    else if (!spec.at("numerator").isNull()) {
        if (p != 1) throw std::invalid_argument("a transfer-function controller needs a single plant output");
        c.rational = transferFunctionModel(row(spec.at("numerator"), "numerator"), row(spec.at("denominator"), "denominator"));
    } else if (!spec.at("A").isNull()) {
        const std::size_t n = length(spec, "A");
        c.rational = makeStateSpace(matrix(spec.at("A"), n, n, "controller A"), matrix(spec.at("B"), n, p, "controller B"),
            matrix(spec.at("C"), 1, n, "controller C"),
            spec.at("D").isNull() ? std::vector<double>{} : matrix(spec.at("D"), 1, p, "controller D"), n, p, 1);
    } else if (spec.at("taps").isNull())
        throw std::invalid_argument("controller needs gain, pid, zeros/poles, numerator/denominator, A/B/C or taps");
    if (!spec.at("taps").isNull())
        for (const auto& tap : spec.at("taps").array())
            c.taps.push_back({tap.at("delay").number(std::nan("")), matrix(tap.at("gain"), 1, p, "tap gain")});
    c.inputDelay = inputDelay;
    return c;
}

std::vector<double> diagonal(const json::Value& value, std::size_t n, const std::string& what) {
    std::vector<double> d;
    if (std::holds_alternative<json::Value::Array>(value.storage())) d = row(value, what);
    else d.assign(n, value.number(std::nan("")));
    if (d.size() == n * n && n > 1) return d;
    if (d.size() != n) throw std::invalid_argument(what + " is a number, a diagonal or a full matrix");
    std::vector<double> m(n * n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        if (!std::isfinite(d[i])) throw std::invalid_argument(what + " must be finite");
        m[i * n + i] = d[i];
    }
    return m;
}

// State-space designs made here from the plant (ControlDesign.hpp): pole placement and LQR need the plant outputs
// to be the whole state (C = I); LQG estimates the state from the outputs. `record` receives the gains.
bool designed(const json::Value& spec, const StateSpaceModel& plant, FeedbackController& c, json::Value::Object& record) {
    const auto &place = spec.at("pole_placement"), &lqr = spec.at("lqr"), &lqg = spec.at("lqg");
    if (place.isNull() && lqr.isNull() && lqg.isNull()) return false;
    const std::size_t n = plant.states, p = plant.outputs;
    const auto numbers = [](const std::vector<double>& v) { json::Value::Array a; for (double x : v) a.push_back(x); return a; };
    if (!lqg.isNull()) {
        const auto d = designLQG(plant, diagonal(lqg.at("state_penalty"), n, "state_penalty"),
            diagonal(lqg.at("input_penalty"), 1, "input_penalty"),
            diagonal(lqg.at("process_covariance"), n, "process_covariance"),
            diagonal(lqg.at("measurement_covariance"), p, "measurement_covariance"));
        c.rational = d.compensator;
        for (double& v : c.rational.C) v = -v;  // u = -C y
        for (double& v : c.rational.D) v = -v;
        record["state_feedback_gain"] = numbers(d.regulator.gain);
        record["estimator_gain"] = numbers(d.estimator.gain);
        return true;
    }
    bool identity = p == n;
    for (std::size_t i = 0; identity && i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) identity = identity && plant.C[i * n + j] == (i == j ? 1.0 : 0.0);
    if (!identity) throw std::invalid_argument("pole_placement and lqr feed back the state: give the plant C = I");
    std::vector<double> gain;
    if (!place.isNull()) {
        std::vector<Cx> poles;
        for (const auto& item : place.at("poles").array()) {
            if (std::holds_alternative<json::Value::Array>(item.storage())) {
                const auto z = row(item, "poles");
                if (z.size() != 2) throw std::invalid_argument("complex poles are [re, im]");
                poles.emplace_back(z[0], z[1]);
            } else poles.emplace_back(item.number(std::nan("")), 0.0);
        }
        gain = placePoles(plant, poles);
    } else
        gain = designLQR(plant, diagonal(lqr.at("state_penalty"), n, "state_penalty"),
                         diagonal(lqr.at("input_penalty"), 1, "input_penalty")).gain;
    c = staticController(gain);
    record["state_feedback_gain"] = numbers(gain);
    return true;
}

void complexArray(NpzRecord& out, const std::string& name, const std::vector<Cx>& v, std::size_t columns = 1) {
    std::vector<double> flat;
    for (const auto& x : v) { flat.push_back(x.real()); flat.push_back(x.imag()); }
    std::vector<std::size_t> shape{v.size() / columns};
    if (columns > 1) shape.push_back(columns);
    shape.push_back(2);
    out.arrays[name] = NpyArray::fromDoubles(shape, flat);
}

void realArray(NpzRecord& out, const std::string& name, const std::vector<double>& v) {
    out.arrays[name] = NpyArray::fromDoubles({v.size()}, v);
}

json::Value pairs(const std::vector<Cx>& v) {
    json::Value::Array out;
    for (const auto& x : v) out.push_back(json::Value::Array{x.real(), x.imag()});
    return out;
}
// Unit steps of the reference and of an input disturbance: y (first output) and u, stored per entry.
void stepArrays(NpzRecord& out, json::Value::Object& summary, const std::string& prefix, const StateSpaceModel& system,
                std::size_t uRow, double horizon, std::size_t samples) {
    const auto r = stepResponse(system, 0, horizon, samples), d = stepResponse(system, 1, horizon, samples);
    std::vector<double> y, u, yd, ud;
    for (std::size_t k = 0; k < r.samples; ++k) {
        y.push_back(r.outputs[k * system.outputs]); u.push_back(r.outputs[k * system.outputs + uRow]);
        yd.push_back(d.outputs[k * system.outputs]); ud.push_back(d.outputs[k * system.outputs + uRow]);
    }
    realArray(out, prefix + "step_time", r.time);
    realArray(out, prefix + "step_output", y);
    realArray(out, prefix + "step_input", u);
    realArray(out, prefix + "disturbance_output", yd);
    realArray(out, prefix + "disturbance_input", ud);
    // Overshoot and settling relative to the unit reference; null when never reached.
    double peak = 0, effort = 0, rise10 = -1, rise90 = -1, settle = 0;
    for (std::size_t k = 0; k < y.size(); ++k) {
        peak = std::max(peak, y[k]); effort = std::max(effort, std::abs(u[k]));
        if (rise10 < 0 && y[k] >= 0.1) rise10 = r.time[k];
        if (rise90 < 0 && y[k] >= 0.9) rise90 = r.time[k];
        if (std::abs(y[k] - 1.0) > 0.02) settle = k + 1 < y.size() ? r.time[k + 1] : -1.0;
    }
    summary["step_overshoot_percent"] = finite(100.0 * std::max(peak - 1.0, 0.0));
    summary["step_rise_time"] = rise90 >= 0 ? json::Value(rise90 - rise10) : json::Value{};
    summary["step_settling_time"] = settle >= 0 && std::isfinite(y.back()) ? json::Value(settle) : json::Value{};
    summary["step_final_error"] = finite(1.0 - y.back());
    summary["step_peak_input"] = finite(effort);
    summary["disturbance_final_output"] = finite(yd.back());
    double worst = 0;
    for (double v : yd) worst = std::max(worst, std::abs(v));
    summary["disturbance_peak_output"] = finite(worst);
}

// Open loop y = P(s) (F(s) r + d): same inputs and outputs as referenceLoop.
StateSpaceModel openLoopModel(const StateSpaceModel& plant, const StateSpaceModel& f) {
    const std::size_t n = plant.states, m = f.states, p = plant.outputs, N = n + m;
    const double df = f.D.empty() ? 0.0 : f.D[0];
    std::vector<double> A(N * N, 0.0), B(N * 2, 0.0), C((p + 1) * N, 0.0), D((p + 1) * 2, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) A[i * N + j] = plant.A[i * n + j];
        for (std::size_t j = 0; j < m; ++j) A[i * N + n + j] = plant.B[i] * f.C[j];
        B[i * 2] = plant.B[i] * df; B[i * 2 + 1] = plant.B[i];
    }
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < m; ++j) A[(n + i) * N + n + j] = f.A[i * m + j];
        B[(n + i) * 2] = f.B[i];
    }
    for (std::size_t r = 0; r < p; ++r)
        for (std::size_t j = 0; j < n; ++j) C[r * N + j] = plant.C[r * n + j];
    for (std::size_t j = 0; j < m; ++j) C[p * N + n + j] = f.C[j];
    D[p * 2] = df; D[p * 2 + 1] = 1.0;
    return makeStateSpace(std::move(A), std::move(B), std::move(C), std::move(D), N, 2, p + 1);
}
}  // namespace

// "minimum_phase": true reads, at the gain crossover of a stable loop, the excess lag of L (and of a
// single-output plant and its controller) over Bode's minimum phase; "plant_fit": {"numerator_degree",
// "denominator_degree", "maximum_frequency"} fits the single-output plant by Levy's method
// (core/FrequencyResponseFit.hpp: Bode 1945, Levy 1959).
void phaseReadings(const json::Value& s, const FeedbackAnalysis& a, json::Value::Object& summary) {
    const auto& r = a.loop;
    const auto reading = [&](const std::vector<Cx>& h) {
        const auto m = minimumPhaseReading(r.frequencies, h, r.gainCrossover);
        return json::Value::Object{{"frequency", m.frequency}, {"measured_phase_deg", m.measuredPhase * 180 / 3.14159265358979323846},
            {"minimum_phase_deg", m.minimumPhase * 180 / 3.14159265358979323846},
            {"excess_phase_deg", m.excessPhase * 180 / 3.14159265358979323846}, {"equivalent_delay", m.equivalentDelay}};
    };
    if (s.at("minimum_phase").boolean(false)) {
        if (!std::isfinite(r.gainCrossover) || a.openLoopUnstablePoles) {
            summary["minimum_phase"] = json::Value::Object{{"skipped", "needs a stable open loop with a gain crossover"}};
        } else {
            auto block = reading(r.response);
            if (std::isfinite(r.phaseMargin))
                block["phase_margin_if_minimum_phase_deg"] = r.phaseMargin + block["excess_phase_deg"].number();
            if (a.outputs == 1) { block["plant"] = reading(a.plant); block["controller"] = reading(a.controller); }
            summary["minimum_phase"] = std::move(block);
        }
    }
    if (const auto& fit = s.at("plant_fit"); !fit.isNull()) {
        if (a.outputs != 1) { summary["plant_fit"] = json::Value::Object{{"skipped", "needs a single-output plant"}}; return; }
        const auto f = levyRationalFit(r.frequencies, a.plant, static_cast<std::size_t>(fit.at("numerator_degree").number(jobDefault("loop-analysis-postprocess.numerator_degree"))),
            static_cast<std::size_t>(fit.at("denominator_degree").number(jobDefault("loop-analysis-postprocess.denominator_degree"))), fit.at("maximum_frequency").number(0));
        json::Value::Array num, den;
        for (const auto c : f.numerator) num.emplace_back(c);
        for (const auto c : f.denominator) den.emplace_back(c);
        summary["plant_fit"] = json::Value::Object{{"numerator", num}, {"denominator", den}, {"zeros", pairs(f.zeros)},
            {"poles", pairs(f.poles)}, {"maximum_relative_error", f.maximumRelativeError}, {"samples", double(f.samples)}};
    }
}

std::filesystem::path runLoopAnalysis(const std::filesystem::path& sourcePath, const json::Value& s,
                                      const std::filesystem::path& root, const std::string& label) {
    const auto archive = readNpz(sourcePath);
    SourceData source; source.path = sourcePath; source.metadataJson = archive.metadataJson();
    const auto& specs = s.at("loops").array();
    if (specs.empty()) throw std::invalid_argument("loop_analysis needs a nonempty \"loops\" list");
    const double points = s.at("frequency_points").number(jobDefault("loop-analysis-postprocess.frequency_points"));
    if (!(points >= 16) || points > 1e6) throw std::invalid_argument("frequency_points must be 16..1e6");
    NpzRecord out;
    json::Value::Object loops; json::Value::Array order, responses;
    const auto& steps = s.at("step_responses");
    const double horizon = steps.isNull() ? 0.0 : steps.at("horizon").number(jobDefault("loop-analysis-postprocess.horizon"));
    const double stepSamples = steps.isNull() ? 0.0 : steps.at("samples").number(jobDefault("loop-analysis-postprocess.samples"));
    if (!steps.isNull() && (!(horizon > 0) || !(stepSamples >= 2) || stepSamples > 1e6))
        throw std::invalid_argument("step_responses needs a positive horizon and 2..1e6 samples");
    std::set<std::string> seen;
    for (const auto& spec : specs) {
        const auto name = spec.at("name").string();
        if (name.empty() || name.find_first_of("/\\ ") != std::string::npos || name.find("__") != std::string::npos || !seen.insert(name).second)
            throw std::invalid_argument("each loop needs a unique name without spaces, slashes or \"__\"");
        const auto plant = plantModel(spec.at("plant"), archive);
        FeedbackController controller;
        json::Value::Object design;
        if (designed(spec.at("controller"), plant, controller, design)) controller.inputDelay = spec.at("input_delay").number();
        else controller = controllerModel(spec.at("controller"), plant.outputs, spec.at("input_delay").number());
        if (spec.at("open_loop").boolean(false)) {  // a prefilter alone: no loop, only its responses
            if (steps.isNull() || plant.outputs != 1 || !controller.taps.empty() || controller.inputDelay != 0.0)
                throw std::invalid_argument("an open-loop entry needs step_responses, one output and no delay");
            json::Value::Object summary{{"label", spec.at("label").string(name)}, {"open_loop", true}};
            stepArrays(out, summary, "loop__" + name + "__", openLoopModel(plant, controller.rational), 1,
                       horizon, static_cast<std::size_t>(stepSamples));
            loops[name] = std::move(summary);
            responses.push_back(name);
            continue;
        }
        const auto a = analyzeFeedback(plant, controller, static_cast<std::size_t>(points));
        const auto& r = a.loop;
        const std::string prefix = "loop__" + name + "__";
        const std::size_t p = a.outputs;
        realArray(out, prefix + "frequencies", r.frequencies);
        complexArray(out, prefix + "response", r.response);
        std::vector<double> distance;
        for (const auto& l : r.response) distance.push_back(std::abs(1.0 + l));
        realArray(out, prefix + "return_difference", distance);
        complexArray(out, prefix + "sensitivity", a.sensitivity);
        complexArray(out, prefix + "complementary_sensitivity", a.complementarySensitivity);
        complexArray(out, prefix + "plant", a.plant, p);
        complexArray(out, prefix + "controller", a.controller, p);
        complexArray(out, prefix + "load_sensitivity", a.loadSensitivity, p);
        complexArray(out, prefix + "control_sensitivity", a.controlSensitivity, p);
        const auto peak = [](const std::vector<Cx>& v) { double m = 0; for (const auto& x : v) m = std::max(m, std::abs(x)); return m; };
        json::Value::Object summary{
            {"label", spec.at("label").string(name)},
            {"closed_loop_stable", r.closedLoopStable},
            {"open_loop_unstable_poles", double(a.openLoopUnstablePoles)},
            {"closed_loop_unstable_poles", double(a.closedLoopUnstablePoles)},
            {"gain_margin_upper", finite(r.gainMarginUpper)}, {"gain_margin_lower", r.gainMarginLower},
            {"phase_margin_deg", finite(r.phaseMargin)}, {"delay_margin", finite(r.delayMargin)},
            {"phase_crossover", finite(r.phaseCrossover)}, {"gain_crossover", finite(r.gainCrossover)},
            {"minimum_return_difference", r.minimumReturnDifference},
            {"return_difference_frequency", finite(r.returnDifferenceFrequency)},
            {"disk_gain_lower", r.diskGainLower}, {"disk_gain_upper", finite(r.diskGainUpper)},
            {"disk_phase_margin_deg", r.diskPhaseMargin},
            {"sensitivity_peak", finite(r.sensitivityPeak)},
            {"complementary_sensitivity_peak", finite(r.complementarySensitivityPeak)},
            {"load_sensitivity_peak", finite(peak(a.loadSensitivity))},
            {"control_sensitivity_peak", finite(peak(a.controlSensitivity))},
            {"input_delay", controller.inputDelay}, {"taps", double(controller.taps.size())}};
        for (const auto& [key, v] : design) summary[key] = v;
        for (const char* key : {"time", "state", "input"})  // the operating point (controller_loops)
            if (!spec.at(key).isNull()) summary[key] = spec.at(key);
        auto closedPoles = a.closedLoopPoles;
        if (closedPoles.empty()) for (const auto& z : spec.at("sampled_poles").array()) closedPoles.emplace_back(z.array().at(0).number(), z.array().at(1).number());
        if (!a.openLoopPoles.empty()) {
            complexArray(out, prefix + "open_loop_poles", a.openLoopPoles);
            summary["open_loop_poles"] = pairs(a.openLoopPoles);
        }
        if (!closedPoles.empty()) {
            complexArray(out, prefix + "closed_loop_poles", closedPoles);
            summary["closed_loop_poles"] = pairs(closedPoles);
        }
        if (a.rational) {
            complexArray(out, prefix + "open_loop_zeros", a.openLoopZeros);
            summary["open_loop_zeros"] = pairs(a.openLoopZeros);
            summary["controller_poles"] = pairs(a.controllerPoles);
            if (s.at("root_locus").boolean(true)) {
                const auto locus = rootLocus(a.loopModel, s.at("root_locus_gains").array().empty()
                    ? std::vector<double>{} : row(s.at("root_locus_gains"), "root_locus_gains"));
                realArray(out, prefix + "root_locus_gains", locus.gains);
                complexArray(out, prefix + "root_locus_poles", locus.poles, locus.order);
                json::Value::Array intervals;
                for (const auto& [low, high] : locus.stableGains) intervals.push_back(json::Value::Array{low, high});
                summary["root_locus_stable_gains"] = intervals;
                summary["root_locus_gain_range"] = json::Value::Array{locus.gains.front(), locus.gains.back()};
            }
        }
        if (!steps.isNull() && a.rational) {
            // Reference enters output 0 unless weighted; "unit_dc_gain" prefilters a state feedback to track it.
            std::vector<double> weights(p, 0.0);
            weights[0] = 1.0;
            if (!spec.at("reference").isNull()) weights = matrix(spec.at("reference"), 1, p, "reference");
            auto system = referenceLoop(plant, controller, weights);
            if (spec.at("unit_dc_gain").boolean(false)) {
                const double gain = dcGain(system)[0];
                if (!std::isfinite(gain) || std::abs(gain) < 1e-12) throw std::invalid_argument("loop has no finite DC gain to normalize");
                for (double& w0 : weights) w0 /= gain;
                system = referenceLoop(plant, controller, weights);
                summary["reference_prefilter"] = 1.0 / gain;
            }
            stepArrays(out, summary, prefix, system, p, horizon, static_cast<std::size_t>(stepSamples));
            responses.push_back(name);
        }
        phaseReadings(s, a, summary);
        loops[name] = std::move(summary);
        order.push_back(name);
    }
    json::Value::Object details{{"schema", "dynsyslab.linear-systems/v1"}, {"time_domain", "continuous"},
        {"loop_names", order}, {"loop_robustness", loops}, {"response_names", responses}};
    if (!s.at("moving_loop").isNull()) details["moving_loop"] = s.at("moving_loop");   // controller_loops
    const auto serialized = json::dump(json::Value(details));
    out.arrays["metadata_json"] = NpyArray::fromString(metadata(source, "loop-analysis", label,
        serialized.substr(1, serialized.size() - 2)));
    return publishObject(root, source, dynsyslab::core::object_kind::report, "loop-analysis", std::move(out));
}

std::filesystem::path runInlineLoopAnalysis(const json::Value& s, const std::filesystem::path& root,
                                            const std::string& label) {
    for (const auto& spec : s.at("loops").array())
        if (spec.at("plant").isNull()) throw std::invalid_argument("without sources every loop needs its own \"plant\"");
    const auto text = json::dump(s);
    std::uint64_t hash = 1469598103934665603ull;  // FNV-1a, names the record by its content
    for (unsigned char c : text) hash = (hash ^ c) * 1099511628211ull;
    const auto directory = root / "inputs";
    std::filesystem::create_directories(dynsyslab::core::extendedLengthPath(directory));
    const auto path = directory / ("loops-" + std::to_string(hash) + ".npz");
    if (!std::filesystem::exists(dynsyslab::core::extendedLengthPath(path))) {
        NpzRecord record;
        record.arrays["metadata_json"] = NpyArray::fromString(json::dump(json::Value(json::Value::Object{
            {"label", "loop definitions"}, {"loop_settings", s}})));
        writeNpzAtomic(path, record);
    }
    return runLoopAnalysis(path, s, root, label);
}

}  // namespace dynsyslab::workflow::postprocess_detail
