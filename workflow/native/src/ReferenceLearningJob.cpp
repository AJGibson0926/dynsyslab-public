#include "ReferenceLearningJob.hpp"

#include "JobDefaults.hpp"
#include "WorkflowSupport.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/LongPath.hpp>
#include <dynsyslab/core/ReferenceLearning.hpp>
#include <dynsyslab/core/Text.hpp>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <fstream>
#include <mutex>
#include <stdexcept>
#include <thread>

namespace dynsyslab::workflow::detail {
namespace {

namespace fs = std::filesystem;

// The waveform the controller follows: its target, or for a Koopman controller the state target behind it.
json::Value& waveformOf(json::Value& solve) {
    const auto& given = solve;               // reading only: the other at() adds a missing entry
    if (given.at("controller").at("target").isNull()) throw std::invalid_argument("reference learning: the solve job has no controller target");
    const bool behind = !given.at("controller").at("target").at("state_target").isNull();
    auto& target = solve.at("controller").at("target");
    auto& waveform = behind ? target.at("state_target") : target;
    if (waveform.at("kind").string() != "waveform")
        throw std::invalid_argument("reference learning needs a controller whose target is a waveform (offset, amplitudes, angular_frequencies, phases_rad)");
    return waveform;
}

std::vector<double> numbers(const json::Value& list) {
    std::vector<double> out;
    for (const auto& v : list.array()) out.push_back(v.number());
    return out;
}

core::ReferenceTones tonesOf(const json::Value& waveform) {   // offset + sum a sin(w t + phase)
    core::ReferenceTones out;
    out.offset = waveform.at("offset").array().empty() ? 0.0 : waveform.at("offset").array().front().number();
    out.frequencies = numbers(waveform.at("angular_frequencies"));
    const auto amplitudes = numbers(waveform.at("amplitudes")), phases = numbers(waveform.at("phases_rad"));
    if (amplitudes.size() != out.frequencies.size() || phases.size() != amplitudes.size())
        throw std::invalid_argument("reference learning: the waveform needs one amplitude and one phase per angular frequency");
    for (std::size_t j = 0; j < amplitudes.size(); ++j) {
        out.sines.push_back(amplitudes[j] * std::cos(phases[j]));
        out.cosines.push_back(amplitudes[j] * std::sin(phases[j]));
    }
    return out;
}

json::Value waveformWith(json::Value waveform, const core::ReferenceTones& r) {
    json::Value::Array amplitudes, frequencies, phases;
    for (std::size_t j = 0; j < r.frequencies.size(); ++j) {
        amplitudes.emplace_back(std::hypot(r.sines[j], r.cosines[j]));
        phases.emplace_back(std::atan2(r.cosines[j], r.sines[j]));
        frequencies.emplace_back(r.frequencies[j]);
    }
    auto offset = waveform.at("offset").array();
    if (offset.empty()) offset.emplace_back(0.0);
    offset.front() = r.offset;
    waveform.object()["offset"] = json::Value(std::move(offset));
    waveform.object()["amplitudes"] = json::Value(std::move(amplitudes));
    waveform.object()["angular_frequencies"] = json::Value(std::move(frequencies));
    waveform.object()["phases_rad"] = json::Value(std::move(phases));
    return waveform;
}

double entry(const json::Value& job, const char* name, double fallback) {
    const double v = job.at("learning").at(name).number(fallback);
    if (!std::isfinite(v) || v < 0) throw std::invalid_argument(std::string("learning.") + name + " must not be negative");
    return v;
}

core::ReferenceLearningOptions options(const json::Value& job) {
    core::ReferenceLearningOptions o;
    o.iterations = std::size_t(entry(job, "iterations", jobDefault("reference-learning-job.iterations")));
    o.extraTones = std::size_t(entry(job, "extra_tones", jobDefault("reference-learning-job.extra_tones")));
    o.probe = entry(job, "probe", jobDefault("reference-learning-job.probe"));
    o.damping = entry(job, "damping", jobDefault("reference-learning-job.damping"));
    o.attempts = std::size_t(entry(job, "attempts", jobDefault("reference-learning-job.attempts")));
    o.toneSpacing = entry(job, "tone_spacing", jobDefault("reference-learning-job.tone_spacing"));
    return o;
}

// The first state of a run at these times, by linear interpolation.
std::vector<double> stateAt(const fs::path& file, const std::vector<double>& times) {
    const auto archive = core::readNpz(file);
    const auto t = archive.at("time").doubles(), x = archive.at("values").doubles();
    const std::size_t n = x.size() / std::max<std::size_t>(1, t.size());
    if (t.size() < 2 || n == 0) throw std::runtime_error("the solve recorded no trajectory");
    if (t.back() < times.back() - 1e-9 * std::abs(times.back())) throw std::runtime_error("the run ended early");
    std::vector<double> out;
    std::size_t k = 0;
    for (const double at : times) {
        while (k + 2 < t.size() && t[k + 1] < at) ++k;
        const double w = std::clamp((at - t[k]) / (t[k + 1] - t[k]), 0.0, 1.0);
        out.push_back((1 - w) * x[k * n] + w * x[(k + 1) * n]);
        if (!std::isfinite(out.back())) throw std::runtime_error("the run is not finite");
    }
    return out;
}

void writeText(const fs::path& file, const std::string& text) {
    std::ofstream stream(core::extendedLengthPath(file), std::ios::binary);
    stream << text;
    if (!stream) throw std::runtime_error("cannot write " + file.u8string());
}
}  // namespace

json::Value planReferenceLearning(const json::Value& job) {
    auto solve = job.at("solve");
    if (solve.at("kind").string() != "solve") throw std::invalid_argument("reference learning: \"solve\" must be a solve job");
    const auto tones = tonesOf(waveformOf(solve));
    const auto o = options(job);
    if (!o.iterations || !o.attempts || !(o.probe > 0) || !(o.damping > 0)) throw std::invalid_argument("reference learning: iterations, attempts, probe and damping must be positive");
    const std::size_t numbersNow = 1 + 2 * tones.frequencies.size();
    return json::Value::Object{{"schema", "dynsyslab.workflow-plan/v1"}, {"status", "planned"}, {"kind", "reference_learning"},
        {"system", solve.at("system").at("name")}, {"iterations", double(o.iterations)}, {"tones", double(tones.frequencies.size())},
        {"least_runs", double(2 + o.iterations * (numbersNow + 1))}, {"python_required", false},
        {"archive_policy", "the learned run, its job file and the record of every step; trial runs are deleted"}};
}

RunResult executeReferenceLearning(const json::Value& job, const fs::path& archiveRoot, const fs::path& progressPath,
                                   const core::ExecutionContext* execution) {
    (void)planReferenceLearning(job);
    auto base = job.at("solve");
    const auto label = safeName(job.at("label").string(), "reference-learning");
    const auto waveform = waveformOf(base);
    const auto wanted = tonesOf(waveform);
    const auto o = options(job);
    const double start = base.at("time").at("start").number(), stop = base.at("time").at("stop").number();
    const double from = std::max(start, start + entry(job, "discard_time", 0.0));
    const auto samples = std::size_t(entry(job, "samples", jobDefault("reference-learning-job.samples")));
    if (!(stop > from) || samples < 2) throw std::invalid_argument("reference learning: no time left to compare in");
    std::vector<double> times(samples);
    for (std::size_t i = 0; i < samples; ++i) times[i] = from + (stop - from) * double(i) / double(samples - 1);
    const auto side = std::max<std::size_t>(1, std::size_t(entry(job, "parallel_runs", std::max(1u, std::thread::hardware_concurrency() / 2))));

    const auto directory = archiveRoot / "derived" / "reference-learning" / (label + "__" + timestamp());
    const auto trials = archiveRoot / ("trials-" + uniqueToken());   // each run is an archive of its own: keep its paths short
    fs::create_directories(core::extendedLengthPath(directory));
    fs::create_directories(trials);
    struct Cleanup { fs::path path; ~Cleanup() { std::error_code e; fs::remove_all(path, e); } } cleanup{trials};
    const std::size_t expected = 2 + o.iterations * (2 + 2 * wanted.frequencies.size());
    std::atomic<std::size_t> done{0};
    std::mutex reporting;
    std::string failure;
    const auto jobWith = [&](const core::ReferenceTones& r, const std::string& name) {
        auto solve = base;
        waveformOf(solve) = waveformWith(waveform, r);
        solve.object()["label"] = name;
        return solve;
    };
    const auto runs = [&](const std::vector<core::ReferenceTones>& references) {
        std::vector<std::vector<double>> errors(references.size());
        std::atomic<std::size_t> next{0};
        const auto work = [&] {
            for (std::size_t i; (i = next++) < references.size();) {
                if (execution && execution->cancelled()) return;
                const auto number = ++done;
                const auto root = trials / std::to_string(number);
                try {
                    core::ExecutionContext child;
                    if (execution) { child.limits = execution->limits; child.cancellation = [&] { return execution->cancelled(); }; }
                    const auto result = executeJob(jobWith(references[i], "trial"), root, {}, &child);
                    if (result.archives.empty()) throw std::runtime_error("the solve wrote no archive");
                    auto x = stateAt(result.archives.front(), times);
                    for (std::size_t k = 0; k < x.size(); ++k) x[k] -= wanted.value(times[k]);
                    errors[i] = std::move(x);
                } catch (const std::exception& error) {
                    const std::lock_guard lock(reporting);
                    failure = error.what();
                }
                std::error_code ignored;
                fs::remove_all(root, ignored);
                const std::lock_guard lock(reporting);
                const double fraction = std::min(0.98, double(number) / double(expected));
                atomicProgress(progressPath, fraction, std::min(number, expected), expected, "Run " + std::to_string(number));
                if (execution) execution->report({"reference-learning", "Run " + std::to_string(number), fraction, std::min(number, expected), expected});
            }
        };
        std::vector<std::thread> threads;
        for (std::size_t t = 1; t < std::min(side, references.size()); ++t) threads.emplace_back(work);
        work();
        for (auto& t : threads) t.join();
        if (execution && execution->cancelled()) throw core::ExecutionCancelled();
        return errors;
    };
    std::vector<core::ReferenceLearningStep> steps;
    try { steps = core::learnReference(wanted, times, runs, o); }
    catch (const std::runtime_error& error) { throw std::runtime_error(std::string(error.what()) + (failure.empty() ? "" : ": " + failure)); }

    // The run that is kept, and what the learning did.
    const auto learned = jobWith(steps.back().reference, job.at("label").string("reference-learning") + "-learned");
    writeText(directory / "learned-solve.job.json", json::dump(learned));
    auto result = executeJob(learned, archiveRoot, {}, execution);
    if (result.archives.empty()) throw std::runtime_error("the learned run wrote no archive");
    double mean = 0, spread = 0;
    std::vector<double> target;
    for (const double t : times) target.push_back(wanted.value(t));
    for (const double v : target) mean += v / double(target.size());
    for (const double v : target) spread += (v - mean) * (v - mean) / double(target.size());
    spread = std::sqrt(spread);
    std::vector<double> number, rms, relative;
    json::Value::Array history;
    for (std::size_t i = 0; i < steps.size(); ++i) {
        number.push_back(double(i));
        rms.push_back(steps[i].rmsError);
        relative.push_back(spread > 0 ? steps[i].rmsError / spread : steps[i].rmsError);
        history.emplace_back(json::Value::Object{{"step", double(i)}, {"rms_error", rms.back()}, {"relative_error", relative.back()},
                                                 {"reference", waveformWith(waveform, steps[i].reference)}});
    }
    const auto metadata = json::Value::Object{{"schema", "dynsyslab.derived/v1"}, {"method", "reference-learning"}, {"label", job.at("label").string()},
        {"system", base.at("system").at("name").string()}, {"source_archive", result.archives.front().generic_u8string()},
        {"result_archives", json::Value::Array{result.archives.front().generic_u8string()}}, {"wanted", waveform}, {"steps", json::Value(std::move(history))},
        {"runs", double(done.load())}, {"compared_from", from}, {"learned_job", (directory / "learned-solve.job.json").generic_u8string()},
        {"references", "Arimoto, Kawamura & Miyazaki 1984; Bristow, Tharayil & Alleyne 2006; Levenberg 1944; Marquardt 1963"}};
    core::NpzRecord record;
    record.arrays["metadata_json"] = core::NpyArray::fromString(json::dump(metadata));
    record.arrays["step"] = core::NpyArray::fromDoubles({number.size()}, number);
    record.arrays["rms_error"] = core::NpyArray::fromDoubles({rms.size()}, rms);
    record.arrays["relative_error"] = core::NpyArray::fromDoubles({relative.size()}, relative);
    record.arrays["time"] = core::NpyArray::fromDoubles({times.size()}, times);
    record.arrays["wanted"] = core::NpyArray::fromDoubles({times.size()}, target);
    record.arrays["learned_output"] = core::NpyArray::fromDoubles({times.size()}, stateAt(result.archives.front(), times));
    const auto archive = directory / "learning.npz";
    core::writeNpzAtomic(archive, record);
    char text[160];
    std::snprintf(text, sizeof text, "Reference learning: error %.3g%% -> %.3g%% of the target's spread in %zu steps, %zu runs", 100 * relative.front(),
                  100 * relative.back(), steps.size() - 1, done.load());
    atomicProgress(progressPath, 1.0, expected, expected, text);
    result.archives.push_back(archive);
    return {"reference_learning", core::wide(text), std::move(result.archives), {}};
}

}  // namespace dynsyslab::workflow::detail
