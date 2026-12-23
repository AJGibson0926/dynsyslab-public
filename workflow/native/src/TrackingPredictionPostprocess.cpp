// What a controller will do along a target, before it is run (core/TrackingPrediction.hpp, docs/architecture/TRACKING_PREDICTION.md).
//   {"name": "tracking_prediction", "settings": {"controller": {a solve's controller block}, "kroms": [candidates, optional],
//      "initial_state": [1, 0], "time": {"start": 0, "stop": 30, "step": 0.005}, "settle": 10, "output": 0, "tolerance": 5}}
// The stage's sources only name what the report is about; the plant is the K-ROM's own system.
#include "HistoryTrackingPrediction.hpp"
#include "JobDefaults.hpp"
#include "KlqrAugmentation.hpp"
#include "PostprocessInternal.hpp"
#include "PulseControlPostprocess.hpp"

#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/LinearizedCertificate.hpp>
#include <dynsyslab/core/LQR.hpp>
#include <dynsyslab/core/TrackingPrediction.hpp>
#include <dynsyslab/workflow/ControlFactory.hpp>
#include <dynsyslab/workflow/ControlTargets.hpp>

#include <algorithm>
#include <optional>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace c = dynsyslab::core;
using J = json::Value;

namespace {

J number(double v) { return std::isfinite(v) ? J(v) : J(); }

std::vector<double> list(const J& v) {
    std::vector<double> out;
    for (const auto& x : v.array()) out.push_back(x.number());
    return out;
}

// Minimum, median and maximum after the settling time.
J spread(const std::vector<double>& v, const std::vector<double>& time, double from) {
    std::vector<double> kept;
    for (std::size_t k = 0; k < v.size(); ++k) if (time[k] >= from && std::isfinite(v[k])) kept.push_back(v[k]);
    if (kept.empty()) return {};
    std::sort(kept.begin(), kept.end());
    return J(J::Object{{"minimum", kept.front()}, {"median", kept[kept.size() / 2]}, {"maximum", kept.back()}});
}

// Root-mean-square after the settling time, as a percentage of the target's own standard deviation (or absolute when it is constant).
struct Score {
    const c::TrackingPrediction& p;
    std::size_t n, output;
    double from, unit;
    Score(const c::TrackingPrediction& q, std::size_t states, std::size_t component, double begin) : p(q), n(states), output(component), from(begin), unit(1) {
        double mean = 0, square = 0, total = 0;
        for (std::size_t k = 0; k + 1 < p.time.size(); ++k) { const double w = p.time[k + 1] - p.time[k]; mean += w * p.target[k * n + output]; total += w; }
        mean /= total;
        for (std::size_t k = 0; k + 1 < p.time.size(); ++k) square += (p.time[k + 1] - p.time[k]) * std::pow(p.target[k * n + output] - mean, 2) / total;
        if (square > 1e-24) unit = std::sqrt(square) / 100;
    }
    template <class F> double rms(const F& f) const {
        double sum = 0, total = 0;
        for (std::size_t k = 0; k + 1 < p.time.size(); ++k) {
            if (p.time[k] < from) continue;
            const double w = p.time[k + 1] - p.time[k], e = f(k);
            sum += w * e * e;
            total += w;
        }
        return std::sqrt(sum / total) / unit;
    }
};

bool twisted(const J& law) {
    const auto& twist = law.at("twist");
    return !twist.isNull() && !(std::holds_alternative<bool>(twist.storage()) && !twist.boolean(false));
}

// A waveform with commensurate parts repeats; only one frequency is recognised here, `certificate_period` states any other.
double targetPeriod(const J& settings, const J& target) {
    if (!settings.at("certificate_period").isNull()) return settings.at("certificate_period").number(0);
    const auto frequencies = list(target.at("angular_frequencies"));
    return target.at("kind").string() == "waveform" && frequencies.size() == 1 && frequencies.front() > 0 && !rampRequested(target.at("ramp"))
        ? 2 * 3.14159265358979323846 / frequencies.front() : 0;
}

// Statement 14, for a law whose nominal loop moves along the target: psi without its twist, or a loop rate that depends on the
// state. z and its input map are the ones the law itself acts on.
c::LinearizedCertificate linearizedCertificate(const c::ODESystem& plant, const c::KoopmanModel& model, const J& law,
                                               c::LinearizedCertificateInput input, J::Object& report) {
    const std::size_t m = model.inputDimension();
    std::vector<double> R(m * m);
    for (std::size_t a = 0; a < m; ++a) R[a * m + a] = 1;
    const auto reader = std::make_shared<c::KoopmanLQRController>(std::make_shared<const c::KoopmanModel>(model),
        std::vector<double>{1, 0, 0, 1}, std::move(R), c::StateTargetFunction{});
    if (twisted(law)) applyKlqrAugmentations(*reader, model, J(J::Object{{"twist", law.at("twist")}}));
    input.psi = [reader](const double* x) { return reader->feedbackPair(x).first; };
    input.inputMap = [reader](const double* x) { return reader->feedbackPair(x).second; };
    auto cert = c::certifyLinearized(plant, input);
    report["method"] = "linearised along the target (statement 14)";
    report["loop_gain"] = number(cert.gain);
    report["loop_peak"] = number(cert.peak);
    report["nonlinearity_maximum"] = number(cert.delta);
    report["nonlinearity_limit"] = number(1 / cert.gain);
    report["forcing_maximum"] = number(cert.etaMax);
    report["nu_start"] = number(cert.nuStart);
    report["nu_start_allowed"] = number(cert.nuAllowed);
    report["nu_ultimate"] = number(cert.certified ? cert.nuBound : INFINITY);
    report["decay_rate"] = number(cert.decayRate);
    if (cert.hasMultipliers) {
        J::Array both;
        for (const auto& mu : cert.multipliers) both.push_back(J::Array{mu.real(), mu.imag()});
        report["floquet_multipliers"] = J(std::move(both));
        report["target_period"] = input.period;
    }
    return cert;
}

}  // namespace

std::filesystem::path runTrackingPrediction(const std::vector<std::filesystem::path>& sources, const J& settings,
                                            const std::filesystem::path& root, const std::string& label) {
    if (sources.empty()) throw std::invalid_argument("tracking_prediction needs a source");
    const auto& base = settings.at("controller");
    const auto kind = base.at("kind").string();
    if (kind.empty() || kind == "pid" || kind == "kpid" || (kind == "klqr" && klqrIsStateful(base.at("settings"))) || !base.at("settings").at("estimator").isNull())
        throw std::invalid_argument("tracking_prediction needs a controller whose input depends on the state and the time only");
    std::vector<std::string> kroms;
    for (const auto& k : settings.at("kroms").array()) kroms.push_back(k.string());
    if (kroms.empty()) kroms.push_back(base.at("settings").at("krom").string());
    c::TrackingOptions options;
    const auto& time = settings.at("time");
    options.start = time.at("start").number(0);
    options.stop = time.at("stop").number(jobDefault("tracking-prediction-postprocess.stop"));
    options.step = time.at("step").number(options.step);
    options.settle = settings.at("settle").number((options.stop - options.start) / 3);
    options.initialState = list(settings.at("initial_state"));
    options.scale = list(settings.at("state_scale"));
    options.path = settings.at("path").boolean(true);
    options.tube = settings.at("tube").boolean(true);
    options.bound = settings.at("bound").boolean(true);
    options.initialRadius = settings.at("initial_radius").number(options.initialRadius);
    options.disturbance = settings.at("disturbance").number(0);
    options.directions = std::size_t(settings.at("directions").number(double(options.directions)));
    const double tolerance = settings.at("tolerance").number(jobDefault("tracking-prediction-postprocess.tolerance"));
    const auto output = std::size_t(settings.at("output").number(0));
    J::Array rows;
    c::NpzRecord archive;
    for (std::size_t i = 0; i < kroms.size(); ++i) {
        J::Object row{{"krom", kroms[i]}};
        try {
            if (kroms[i].empty()) throw std::invalid_argument("tracking_prediction: name the K-ROM of the controller");
            auto spec = base.object();
            auto inner = base.at("settings").object();
            inner["krom"] = kroms[i];
            spec["settings"] = J(std::move(inner));
            const auto model = c::loadKoopmanModel(std::filesystem::u8path(kroms[i]));
            if (model.systemConfiguration().identifier.empty()) throw std::invalid_argument("tracking_prediction: the K-ROM names no system");
            auto plant = c::createSystem(model.systemConfiguration());
            const auto n = plant->descriptor().stateDimension;
            if (output >= n) throw std::invalid_argument("tracking_prediction: output is a state index");
            auto here = options;
            if (here.initialState.empty()) here.initialState = plant->controlledInitialState();
            const auto setup = buildController(J(std::move(spec)), settings.at("solver"), *plant, 1, options.step, here.initialState);
            if (!setup.target) throw std::invalid_argument("tracking_prediction needs a target in the states");
            // A causal-history law reads a window of past measurements: its first order is that of the equivalent law
            // (the window as the unforced past of the state), its delay is in the frozen sampled loop along the target,
            // and its run is the deployed law itself (HistoryTrackingPrediction.hpp). No tube or bound: they would leave
            // the delay out.
            c::TrackingPrediction p;
            std::optional<detail::HistoryLoop> loop;
            if (setup.historyCoordinateLaw || setup.historyStateLaw) {
                std::shared_ptr<const c::ODESystem> lawPlant = c::createSystem(model.systemConfiguration());
                const detail::HistoryLawPieces law{setup.historyCoordinateLaw, setup.target, setup.historyCoordinateTarget,
                    setup.historyTransform, std::make_shared<const c::Observable>(plant->observableCatalog().at(setup.historyMeasurement)),
                    setup.historyModel, setup.historyRepresentation, setup.historyStateLaw, setup.historyInputMap};
                const auto equivalent = detail::historyEquivalentPolicy(lawPlant, law, setup.policy.evaluation, setup.policy.sampleTime);
                auto quiet = here; quiet.path = false; quiet.tube = false; quiet.bound = false;
                p = c::predictTracking(*plant, equivalent, setup.target, quiet);
                if (here.path) {
                    const auto& solver = settings.at("solver");
                    c::IntegrationOptions run;
                    run.initialTime = here.start; run.finalTime = here.stop; run.outputStep = here.step;
                    run.method = c::IntegrationMethod::bdf; run.truncateOnFailure = true;
                    run.relativeTolerance = solver.at("rtol").number(jobDefault("tracking-prediction-postprocess.rtol")); run.absoluteTolerance = solver.at("atol").number(jobDefault("tracking-prediction-postprocess.atol"));
                    run.maximumStep = setup.policy.sampleTime > 0 ? setup.policy.sampleTime : here.step;
                    try {
                        const auto solved = c::integrateControlled(*plant, here.initialState, 1, run, setup.policy);
                        p.path.assign(p.time.size() * n, NAN);
                        const auto done = std::min({solved.sampleCount, p.time.size(), solved.completedSamples.empty() ? solved.sampleCount : solved.completedSamples.front()});
                        std::copy(solved.values.begin(), solved.values.begin() + std::ptrdiff_t(done * n), p.path.begin());
                        if (done < p.time.size())
                            p.pathFailure = solved.terminationReasons.empty() || solved.terminationReasons.front().empty()
                                ? "the run stopped early" : solved.terminationReasons.front();
                    } catch (const std::exception& failure) { p.path.assign(p.time.size() * n, NAN); p.pathFailure = failure.what(); }
                }
                const double stride = settings.at("history_loop_stride").number(std::max(here.step, (here.stop - here.start) / 2000));
                loop = detail::frozenHistoryLoop(*plant, law, equivalent, here.start, here.stop, stride);
            } else p = c::predictTracking(*plant, setup.policy, setup.target, here);
            // KLQR on an exact eigenfunction with the exact map: statement 13 at a fixed loop rate, statement 14 with the twist
            // removed or a loop rate that depends on the state.
            const auto& law = base.at("settings");
            double theoremBound = INFINITY;
            if (settings.at("certificate").boolean(true) && kind == "klqr" && !loop) {
                J::Object certificate;
                const bool exact = law.at("control_representation").string("exact") == "exact";
                const double rate = law.at("loop_rate").number(0);
                std::size_t mode = model.liftedDimension();
                const auto rates = model.spectrum().continuousRates();
                for (std::size_t j = 0; j < rates.size() && mode == model.liftedDimension(); ++j) if (std::abs(rates[j].imag()) > 0) mode = j;
                const bool fixedLoop = exact && !twisted(law) && rate > 0 && !law.at("moving_target").boolean(false);
                if (!exact || n != 2 || mode == model.liftedDimension() || (!fixedLoop && (model.splitDimension() != 2 || p.sampleTime > 0))) {
                    certificate["applies"] = false;
                    certificate["reason"] = std::string("needs klqr on one complex eigenpair with the exact map, a continuous clock and two states");
                } else {
                    c::LinearizedCertificateInput input;
                    auto shared = std::make_shared<c::KoopmanModel>(model);
                    input.psi = [shared, mode](const double* x) { return shared->evaluate(x).at(mode); };
                    input.inputMap = [shared, mode](const double* x) { return shared->exactControlMap(x).at(mode); };
                    input.lambda = rates[mode]; input.loopRate = rate;
                    input.target = setup.target; input.law = setup.policy.value;
                    input.start = here.start; input.stop = here.stop;
                    input.step = settings.at("certificate_step").number(std::max(here.step, (here.stop - here.start) / 250));
                    input.initialState = here.initialState;
                    input.scale = here.scale.empty() ? std::vector<double>(n, 1.0) : here.scale;
                    input.lower = list(settings.at("certificate_domain").at("lower"));
                    input.upper = list(settings.at("certificate_domain").at("upper"));
                    certificate["applies"] = true;
                    bool certified = false;
                    std::string reason;
                    std::vector<double> times, halfWidth;
                    const auto key = "prediction_" + std::to_string(i) + "_certificate_";
                    const auto keep = [&](const char* name, const std::vector<double>& values) {
                        if (!values.empty()) archive.arrays[key + name] = c::NpyArray::fromDoubles({values.size()}, values);
                    };
                    if (!fixedLoop) {
                        input.period = targetPeriod(settings, base.at("target"));
                        auto cert = linearizedCertificate(*plant, model, law, input, certificate);
                        certified = cert.certified; reason = cert.reason;
                        keep("time", cert.time); keep("nonlinearity", cert.nonlinearity); keep("forcing", cert.forcing);
                        times = std::move(cert.time); halfWidth = std::move(cert.halfWidth);
                    } else {
                        const auto cert = c::certifyOnePair(*plant, input);
                        certified = cert.certified; reason = cert.reason; times = cert.time; halfWidth = cert.halfWidth;
                        keep("time", cert.time); keep("turning", cert.turning); keep("forcing", cert.forcing);
                        certificate["method"] = "one fixed design loop (statement 13)";
                        certificate["gamma"] = number(cert.gamma);
                        certificate["small_gain_limit"] = number(1 / cert.gain);
                        certificate["varying_gain_limit"] = number(1 / cert.varyingGain);
                        certificate["spread_maximum"] = number(cert.spread);
                        certificate["turning_maximum"] = number(cert.delta);
                        certificate["forcing_maximum"] = number(cert.etaMax);
                        certificate["nu_start"] = number(cert.nuStart);
                        certificate["nu_ultimate"] = number(cert.nuUltimate);
                        certificate["decay_rate"] = number(cert.decayRate);
                        if (!p.path.empty()) {   // how large nu actually got on the run: the certificate's tightness
                            double reached = 0;
                            for (std::size_t k = 0; k < p.time.size(); ++k) {
                                const double* x = &p.path[k * n];
                                if (!std::isfinite(x[0])) break;
                                const auto xd = setup.target(p.time[k]);
                                reached = std::max(reached, std::abs((input.psi(x) - input.psi(xd.data())) / input.inputMap(xd.data())));
                            }
                            certificate["nu_run_maximum"] = number(reached);
                        }
                    }
                    certificate["certified"] = certified;
                    if (!reason.empty()) certificate["reason"] = reason;
                    certificate["domain"] = input.lower.empty() && input.upper.empty() ? "unbounded: give certificate_domain {lower, upper}" : "certificate_domain";
                    if (certified) {
                        const auto unit = Score(p, n, output, here.start + here.settle).unit;
                        double width = 0;
                        for (std::size_t k = 0; k < times.size(); ++k)
                            if (times[k] >= here.start + here.settle) width = std::max(width, halfWidth[k * n + output]);
                        certificate["error_bound"] = number(width / unit);
                        theoremBound = width / unit;
                    }
                }
                row["certificate"] = J(std::move(certificate));
            }
            const double from = here.start + here.settle;
            const Score score(p, n, output, from);
            const auto m = setup.policy.inputDimension, K = p.time.size();
            const double first = score.rms([&](std::size_t k) { return p.firstOrder[k * n + output]; });
            const auto error = [&](std::size_t k) { return p.path[k * n + output] - p.target[k * n + output]; };
            const bool ran = !p.path.empty() && p.pathFailure.empty(), lasts = p.hasTube && !std::isfinite(p.tubeEnd);
            const double run = ran ? score.rms(error) : INFINITY;
            const double bound = lasts ? score.rms([&](std::size_t k) { return std::abs(error(k)) + p.halfWidth[k * n + output]; }) : INFINITY;
            const double certain = p.hasOffset && !std::isfinite(p.offsetEnd)
                ? score.rms([&](std::size_t k) { return std::abs(p.firstOrder[k * n + output]) + p.offset[k * n + output]; }) : INFINITY;
            row["first_order_error"] = number(first);
            if (p.hasOffset) {
                row["first_order_bound"] = number(certain);
                row["first_order_bound_ends"] = number(p.offsetEnd);
            }
            row["growth_exponent"] = number(p.exponent);
            row["damping"] = spread(p.damping, p.time, from);
            if (!p.slowRate.empty()) {
                row["slow_rate"] = spread(p.slowRate, p.time, from);
                double mean = 0, total = 0;
                for (std::size_t k = 0; k + 1 < K; ++k) if (p.time[k] >= from) { mean += (p.time[k + 1] - p.time[k]) * p.slowRate[k]; total += p.time[k + 1] - p.time[k]; }
                row["slow_rate_mean"] = number(mean / total);
            }
            double inputSquare = 0;
            for (std::size_t k = 0; k < K; ++k) for (std::size_t a = 0; a < m; ++a) if (p.time[k] >= from) inputSquare = std::max(inputSquare, std::abs(p.inputError[k * m + a]));
            row["input_error_maximum"] = number(inputSquare);
            row["unreachable"] = spread(p.unreachable, p.time, from);
            if (p.sampleTime > 0) row["damping_times_clock"] = number(*std::max_element(p.damping.begin(), p.damping.end()) * p.sampleTime);
            if (loop) {
                row["first_order_law"] = "equivalent memoryless law: the measured window as the unforced past of the state";
                row["history_loop_radius"] = spread(loop->radius, loop->time, from);
                row["history_loop_unstable_fraction"] = number(loop->unstableFraction);
                row["history_loop_pole_real"] = spread(loop->poleReal, loop->time, from);
                if (!loop->betaMagnitude.empty()) {
                    row["input_map_fidelity_magnitude"] = spread(loop->betaMagnitude, loop->time, from);
                    row["input_map_fidelity_angle_deg"] = spread(loop->betaAngle, loop->time, from);
                }
            }
            if (options.path) {
                row["run_error"] = number(run);
                if (!p.pathFailure.empty()) row["run_failure"] = p.pathFailure;
            }
            if (p.hasTube) {
                row["bound"] = number(bound);
                row["tube_ends"] = number(p.tubeEnd);
            }
            // A history law is attracting only if its frozen sampled loop (the window's delay included) is stable too: the
            // equivalent law's first order leaves the delay out and can decay where the deployed loop does not.
            const bool attracting = p.exponent < 0 && (!loop || loop->unstableFraction == 0);
            // Statement 5 needs a positive slow rate (stiffness over damping) along the whole target: where it is negative the
            // radius feedback has the wrong sign, and a decaying first order can still hide a run that fails (6 of the 8 runs the
            // first order called wrongly in research/klqr-success-criteria-2026-12-01; research/klqr-one-pair-certificate-2026-12-03).
            bool stiff = true;
            for (std::size_t k = 0; k < p.slowRate.size(); ++k) if (p.time[k] >= from && !(p.slowRate[k] > 0)) { stiff = false; break; }
            if (!p.slowRate.empty()) row["slow_rate_positive"] = stiff;
            if (loop) row["history_loop_verdict"] = loop->unstableFraction == 0 ? std::string("stable along the target")
                : "unstable on " + std::to_string(int(std::lround(100 * loop->unstableFraction))) + "% of the target";
            row["verdict"] = theoremBound <= tolerance || (std::min(bound, certain) <= tolerance && attracting) ? "certified"
                : run <= tolerance ? (attracting ? "predicted" : "predicted, not attracting")
                : !options.path && first <= tolerance && attracting && stiff ? "predicted to first order" : "fails";
            const auto key = "prediction_" + std::to_string(i) + "_";
            const auto store = [&](const std::string& name, std::vector<std::size_t> shape, const std::vector<double>& values) {
                if (!values.empty()) archive.arrays[key + name] = c::NpyArray::fromDoubles(std::move(shape), values);
            };
            store("time", {K}, p.time);
            store("target", {K, n}, p.target);
            store("equivalent_gains", {K, m, n}, p.gains);
            store("input_error", {K, m}, p.inputError);
            store("damping", {K}, p.damping);
            store("slow_rate", {p.slowRate.size()}, p.slowRate);
            store("first_order", {K, n}, p.firstOrder);
            if (!p.path.empty()) store("run", {K, n}, p.path);
            store("half_width", {K, n}, p.halfWidth);
            store("first_order_offset", {p.hasOffset ? K : 0, n}, p.offset);
            if (loop) {
                const auto L = loop->time.size();
                store("history_loop_time", {L}, loop->time);
                store("history_loop_radius", {L}, loop->radius);
                store("history_loop_pole_real", {L}, loop->poleReal);
                store("history_loop_pole_imag", {L}, loop->poleImag);
                store("input_map_fidelity_magnitude", {loop->betaMagnitude.size()}, loop->betaMagnitude);
                store("input_map_fidelity_angle_deg", {loop->betaAngle.size()}, loop->betaAngle);
            }
        } catch (const std::exception& error) {
            if (kroms.size() == 1) throw;
            row["verdict"] = "undefined";
            row["error"] = std::string(error.what());
        }
        rows.emplace_back(std::move(row));
    }
    const auto first = loadSource(sources.front());
    auto meta = json::parse(metadata(first, "tracking-prediction", label, "\"schema\":\"dynsyslab.tracking-prediction/v1\"")).object();
    meta["settings"] = settings;
    meta["predictions"] = J(std::move(rows));
    meta["errors_are"] = "rms of the output after settle, percent of the target's standard deviation (absolute for a constant target)";
    meta["certificate"] = "the tube's boundary is sampled, not enclosed by interval arithmetic";
    meta["references"] = J::Array{"Tobenkin, Manchester and Tedrake 2011, IFAC Proc. 44:9218-9223", "Majumdar and Tedrake 2017, Int. J. Robot. Res. 36:947-982",
                                  "Lohmiller and Slotine 1998, Automatica 34:683-696"};
    archive.arrays["metadata_json"] = c::NpyArray::fromString(json::dump(J(meta)));
    return publishObject(root, first, c::object_kind::report, "tracking-prediction", std::move(archive));
}

}  // namespace dynsyslab::workflow::postprocess_detail
