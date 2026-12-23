// Parameter sweeps (docs/architecture/PARAMETER_SWEEPS.md): stroboscopic and Poincare reduction of a
// driven linear oscillator against its closed-form steady state, a continuation sweep of the driven
// pendulum run chunk by chunk on the queue (status file, chunk archives, validation), repair after a
// cancelled chunk, recovery of a job whose worker process died, several starts per point, a decreasing
// continuation axis, and the point store: reuse, partial overlap and refinement. Tiny sweeps.
#include <dynsyslab/core/JobStore.hpp>
#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/CampaignRegistry.hpp>
#include <dynsyslab/core/FileDigest.hpp>
#include <dynsyslab/core/SweepOrbitLabels.hpp>
#include <dynsyslab/core/SweepPack.hpp>
#include <dynsyslab/core/SweepPointIndex.hpp>
#include <dynsyslab/core/SweepResults.hpp>
#include <dynsyslab/workflow/Queue.hpp>
#include <dynsyslab/workflow/Solve.hpp>
#include <dynsyslab/workflow/Sweep.hpp>
#include <dynsyslab/workflow/SweepStarter.hpp>
#include <dynsyslab/workflow/SweepCurveSearch.hpp>

#include "../src/SweepDesign.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <stdexcept>
#include <set>
#include <string>
#include <thread>
#include <vector>

namespace {

namespace json = dynsyslab::workflow::json;
namespace fs = std::filesystem;
using dynsyslab::core::JobStatus;
using State = dynsyslab::workflow::QueueRunResult::State;
constexpr double pi = 3.14159265358979323846;

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

std::size_t drain(dynsyslab::workflow::JobQueue& queue) {
    std::size_t runs = 0;
    while (queue.runNext("sweep-test").state != State::empty) ++runs;
    return runs;
}

// x'' + c x' + k x = A cos(w t): steady state x = Re(X e^{iwt}), X = A / (k - w^2 + i c w).
json::Value oscillator(const std::string& sampling) {
    auto job = json::parse(R"({
      "schema":"dynsyslab.compute-job/v1","kind":"solve","label":"oscillator-sweep",
      "system":{"name":"harmonic_oscillator","parameters":{"mass_kg":1,"stiffness_n_m":1,"damping_kg_s":0.5},
                "driver":{"amplitude":1,"frequency_hz":0.238732414637843,"phase_rad":0}},
      "time":{"start":0,"transient_cycles":60,"retained_cycles":3,"samples_per_cycle":32},
      "initial_conditions":{"mode":"explicit","count":1,"values":[[0,0]]},
      "controller":{"kind":"none"},
      "solver":{"method":"dop853","rtol":1e-11,"atol":1e-13},
      "campaign":{"enabled":true,"kind":"bifurcation_sweep","systems_per_job":2,
        "axes":[{"path":"system.driver.amplitude","label":"A","values":[1,2]}],
        "sweep":{"sampling":"stroboscopic","value_component":0}}
    })");
    job.at("campaign").at("sweep").at("sampling") = sampling;
    if (sampling == "poincare")
        job.at("campaign").at("sweep").at("section") = json::parse(R"({"component":1,"value":0,"direction":-1})");
    return job;
}

void linearOscillator(const fs::path& root, const std::string& sampling) {
    dynsyslab::workflow::JobQueue queue(root);
    const auto submitted = dynsyslab::workflow::submitSweep(root, oscillator(sampling));
    const auto id = submitted.at("sweep_id").string();
    require(submitted.at("chunk_count").number() == 1.0, "two points in one chunk");
    auto status = json::load(fs::u8path(submitted.at("status_file").string()).wstring());
    require(status.at("schema").string() == dynsyslab::core::kSweepStatusSchema
            && status.at("state").string() == "queued" && status.at("points").at("total").number() == 2.0,
            "status written at submission");
    require(drain(queue) == 1, "one chunk job");
    status = dynsyslab::workflow::sweepStatus(root, id);
    require(status.at("state").string() == "completed" && status.at("points").at("done").number() == 2.0
            && status.at("results").array().size() == 1 && status.at("eta_seconds").number(-1) == 0.0,
            "completed status");
    const auto chunk = dynsyslab::core::readSweepChunk(
        dynsyslab::core::sweepDirectory(root, id) / fs::u8path(status.at("results").array()[0].string()));
    const double w = 1.5;
    for (std::size_t row = 0; row < chunk.values.size(); ++row) {
        const double amplitude = chunk.orbitPoints[static_cast<std::size_t>(chunk.sampleOrbits[row])] == 0.0 ? 1.0 : 2.0;
        const auto X = amplitude / std::complex<double>(1.0 - w * w, 0.5 * w);
        const double expected = sampling == "poincare" ? std::abs(X) : X.real();
        require(std::abs(chunk.values[row] - expected) < 1e-7,
                sampling + " sample " + std::to_string(chunk.values[row]) + " vs " + std::to_string(expected));
        if (sampling == "stroboscopic")  // samples at whole driver periods after the transient
            require(std::abs(std::remainder(chunk.sampleTimes[row] * w, 2 * pi)) < 1e-9, "stroboscopic phase");
    }
    require(chunk.values.size() == 6, sampling + ": 3 retained cycles x 2 points");
    require(dynsyslab::workflow::campaignValidation(root, id).at("valid").boolean(), "campaign validates");
    std::cout << sampling << " oscillator sweep\n";
}

// theta'' + 0.75 theta' + 2.25 sin theta = 2.25 gamma cos t (Taylor 2005, sec. 12.5), short transient.
json::Value pendulum() {
    return json::parse(R"({
      "schema":"dynsyslab.compute-job/v1","kind":"solve","label":"pendulum-sweep",
      "system":{"name":"nonlinear_pendulum","parameters":{"length_m":1,"mass_kg":1,"gravity_m_s2":2.25,
                "damping_n_m_s":0.75},"driver":{"amplitude":2.385,"frequency_hz":0.15915494309189535,"phase_rad":0}},
      "time":{"start":0,"transient_cycles":8,"retained_cycles":4,"samples_per_cycle":16,
              "coordinate_system":"dimensional"},
      "initial_conditions":{"mode":"explicit","count":1,"values":[[-1.5707963267948966,0]]},
      "controller":{"kind":"none"},
      "solver":{"method":"RK45","rtol":1e-9,"atol":1e-11,"max_internal_steps":100000000},
      "campaign":{"enabled":true,"kind":"bifurcation_sweep","systems_per_job":2,
        "axes":[{"path":"system.driver.amplitude","label":"gamma","scale":2.25,"values":[1.06,1.07,1.08,1.09]}],
        "sweep":{"sampling":"stroboscopic","value_component":0,"wrap_period":6.283185307179586,
                 "value_label":"theta","continuation":true}}
    })");
}

void continuation(const fs::path& root) {
    dynsyslab::workflow::JobQueue queue(root);
    const auto submitted = dynsyslab::workflow::submitSweep(root, pendulum());
    const auto id = submitted.at("sweep_id").string();
    const auto& jobs = submitted.at("job_ids").array();
    require(jobs.size() == 2, "two chunks");
    const auto second = queue.find(jobs[1].string());
    require(second->dependencies.size() == 1 && second->dependencies[0].job == jobs[0].string(),
            "the second chunk of a line waits for the first");
    // Cancel the first chunk: the second can never run; the sweep fails until repaired.
    (void)queue.cancel(jobs[0].string());
    require(drain(queue) == 0, "nothing runnable");
    auto status = dynsyslab::workflow::sweepStatus(root, id);
    require(status.at("state").string() == "failed" && dynsyslab::workflow::sweepSettled(status), "failed sweep");
    const double counter = status.at("update_counter").number();
    const auto repaired = dynsyslab::workflow::campaignRepair(root, id);
    require(repaired.at("resubmitted").array().size() == 2, "both chunks resubmitted");
    const auto rerun = queue.find(repaired.at("resubmitted").array()[1].at("job_id").string());
    require(rerun->dependencies.size() == 1
            && rerun->dependencies[0].job == repaired.at("resubmitted").array()[0].at("job_id").string(),
            "the repaired chain keeps its order");
    require(drain(queue) == 2, "two repaired chunks run");
    {
        bool sawCandidates = false;
        dynsyslab::core::ExecutionContext execution;
        execution.cancellation = [&] { return sawCandidates; };
        execution.progress = [&](const auto& update) {
            if (update.stage == "searching") {
                require(update.completed == 0 && update.planned > 0,
                    "first measured curve-search progress knows its candidate count");
                sawCandidates = true;
            }
        };
        bool cancelled = false;
        try {
            (void)dynsyslab::workflow::findSweepCurves(root, json::Value::Object{{"source", id}}, execution);
        } catch (const dynsyslab::core::ExecutionCancelled&) {
            cancelled = true;
        }
        require(sawCandidates && cancelled, "curve-search progress can be observed before integration finishes");
    }
    const json::Value point = json::Value::Object{{"source", id}, {"parameter", 1.07}, {"ordinate", 0.0}};
    const auto trajectory = dynsyslab::workflow::sweepTrajectory(root, point);
    require(!trajectory.at("reused").boolean() && trajectory.at("torus").array().size() >= 1000
            && fs::is_regular_file(fs::u8path(trajectory.at("archive").string())),
            "point inspection computes and archives a continuous driven trajectory");
    const auto& crossings = trajectory.at("section_points").array();
    require(!trajectory.at("section_phase").isNull() && !crossings.empty(), "point inspection includes recorded drive-phase intersections");
    const double phase = trajectory.at("section_phase").number();
    for (const auto& crossing : crossings) {
        const auto& q = crossing.array();
        require(q.size() == 3 && std::abs(q[0].number()*std::sin(phase) - q[1].number()*std::cos(phase)) < 1e-10
            && q[0].number()*std::cos(phase) + q[1].number()*std::sin(phase) > 0, "intersections lie on the sampled half-plane");
    }
    const auto recovered = dynsyslab::workflow::sweepTrajectory(root, point);
    require(recovered.at("reused").boolean() && recovered.at("archive").string() == trajectory.at("archive").string(),
            "a matching second point inspection reuses the archived trajectory");
    require(dynsyslab::core::json::dump(recovered.at("section_points"))
            == dynsyslab::core::json::dump(trajectory.at("section_points")),
            "reopening an archived trajectory reproduces the same section");
    {   // The torus sections of the point: every coexisting attractor on a drive-phase grid, and the periodic orbits.
        const json::Value request = json::Value::Object{{"source", id}, {"parameter", 1.07}, {"ordinate", 0.0},
            {"contract", "dynsyslab.torus-sections/1"}, {"periods", 24.0}};
        const auto sections = dynsyslab::workflow::sweepTorusSections(root, request);
        require(sections.at("contract").string() == "dynsyslab.torus-sections/1" && sections.at("phases").number() == 128.0,
                "torus sections contract");
        const auto& attractors = sections.at("attractors").array();
        require(!attractors.empty(), "at least one attractor");
        std::size_t selected = 0;
        for (const auto& a : attractors) selected += a.at("selected").boolean() ? 1 : 0;
        require(selected == 1, "exactly one attractor holds the picked point");
        const auto& grid = attractors.front().at("grid");
        require(grid.at("states").array().size() == (24 * 128 + 1) * 2, "phase grid of 24 periods");
        const auto& orbits = sections.at("orbits").array();
        require(!orbits.empty() && orbits.front().at("multipliers").array().size() == 2 && !orbits.front().at("stability").string().empty(),
                "periodic orbits with multipliers");
        const auto stored = fs::u8path(sections.at("archive").string());
        require(!sections.at("reused").boolean() && fs::is_regular_file(stored), "what was computed is stored with the sweep");
        const auto trajectoryArchive = dynsyslab::core::readNpz(stored);
        require(trajectoryArchive.at("values").shape == std::vector<std::size_t>({24 * 128 + 1, 2})
                && trajectoryArchive.at("time").shape.front() == 24 * 128 + 1
                && !json::parse(trajectoryArchive.metadataJson()).at("run_provenance").at("resolved_job").isNull(),
                "as a solution archive with the job that repeats it");
        const auto again = dynsyslab::workflow::sweepTorusSections(root, request);
        require(again.at("reused").boolean() && json::dump(again.at("attractors")) == json::dump(sections.at("attractors"))
                && json::dump(again.at("orbits")) == json::dump(sections.at("orbits")), "and read back, not computed again");
        auto alone = request;
        alone.at("search") = false;
        alone.at("coexisting") = false;
        const auto picked = dynsyslab::workflow::sweepTorusSections(root, alone);
        require(!picked.at("reused").boolean() && picked.at("attractors").array().size() == 1 && picked.at("orbits").array().size() <= 1,
                "the picked attractor alone");
        // The same request through the sweepTrajectory entry point (the C ABI's route) gives the same contract.
        require(dynsyslab::workflow::sweepTrajectory(root, request).at("contract").string() == "dynsyslab.torus-sections/1",
                "sweepTrajectory dispatches the contract");
    }
    status = dynsyslab::workflow::sweepStatus(root, id);
    require(status.at("state").string() == "completed" && status.at("update_counter").number() > counter
            && status.at("points").at("done").number() == 4.0 && status.at("results").array().size() == 2,
            "repaired sweep completes");
    const auto folder = dynsyslab::core::sweepDirectory(root, id);
    const auto first = dynsyslab::core::readSweepChunk(folder / fs::u8path(status.at("results").array()[0].string()));
    const auto next = dynsyslab::core::readSweepChunk(folder / fs::u8path(status.at("results").array()[1].string()));
    require(next.initialStates[0] == first.finalStates[2] && next.initialStates[1] == first.finalStates[3],
            "point 2 starts from point 1's final state");
    require(first.orbitCoordinates[0] == 1.06 && next.orbitCoordinates[1] == 1.09, "unscaled coordinates recorded");
    for (const double value : first.values) require(value >= -pi && value < pi, "wrapped angle");
    require(next.metadata.at("orbits").array()[0].at("initial_state").string() == "continued", "continued note");
    require(!fs::exists(folder / "running") || fs::is_empty(folder / "running"), "heartbeats removed");
    require(dynsyslab::workflow::campaignValidation(root, id).at("valid").boolean(), "validated");
    require(dynsyslab::workflow::sweepList(root).at("sweeps").array().size() == 1, "listed");
    bool refused = false;
    try { (void)dynsyslab::workflow::campaignRestructure(root, id, 1, "test"); }
    catch (const std::invalid_argument&) { refused = true; }
    require(refused, "continuation sweeps are not restructured");
    std::cout << "continuation, repair and status\n";
}

void orphan(const fs::path& root) {
    dynsyslab::workflow::JobQueue queue(root);
    auto job = oscillator("stroboscopic");
    const auto id = dynsyslab::workflow::submitSweep(root, job).at("job_ids").array()[0].string();
    dynsyslab::core::JobStore store(queue.database());
    const std::uint64_t dead = 0x7FFFFFF0ull;  // no such process
    require(store.claimNext("crashed-worker", {}, dead).has_value(), "claimed by a dead worker");
    require(store.recoverOrphans() == 1 && store.find(id)->status == JobStatus::queued, "orphan requeued");
    require(drain(queue) == 1, "requeued chunk runs");
    std::cout << "orphan recovery\n";
}

json::Value pendulumOver(std::initializer_list<double> gammas) {
    auto job = pendulum();
    json::Value::Array values(gammas.begin(), gammas.end());
    job.at("campaign").at("axes").array()[0].at("values") = json::Value(std::move(values));
    return job;
}

const json::Value& lastOrbitNote(const dynsyslab::core::SweepChunkRecord& chunk) {
    return chunk.metadata.at("orbits").array().back();
}

// Two starts per point: every orbit is tagged with its start, and each start continues its own orbit.
void multiStart(const fs::path& root) {
    dynsyslab::workflow::JobQueue queue(root);
    auto job = pendulum();
    job.at("initial_conditions") = json::parse(R"({"mode":"explicit","count":2,"values":[[-1.5707963267948966,0],[0,2.8]]})");
    const auto submitted = dynsyslab::workflow::submitSweep(root, job);
    require(submitted.at("orbit_count").number() == 8.0 && submitted.at("reused_orbits").number() == 0.0, "8 orbits planned");
    require(drain(queue) == 2, "two chunks");
    const auto id = submitted.at("sweep_id").string();
    const auto status = dynsyslab::workflow::sweepStatus(root, id);
    require(status.at("state").string() == "completed" && status.at("sweep").at("starts").number() == 2.0
            && status.at("orbits").at("computed").number() == 8.0, "status counts starts");
    const auto folder = dynsyslab::core::sweepDirectory(root, id);
    const auto first = dynsyslab::core::readSweepChunk(folder / fs::u8path(status.at("results").array()[0].string()));
    const auto next = dynsyslab::core::readSweepChunk(folder / fs::u8path(status.at("results").array()[1].string()));
    require(first.orbitCount() == 4 && first.orbitStarts[0] == 0.0 && first.orbitStarts[1] == 1.0
            && first.orbitPoints[1] == 0.0 && first.orbitPoints[2] == 1.0, "orbits in (point, start) order");
    require(first.initialStates[2] == 0.0 && first.initialStates[3] == 2.8, "start 1 begins at its own state");
    for (std::size_t start = 0; start < 2; ++start)  // point 2, start s continues point 1, start s
        for (std::size_t c = 0; c < 2; ++c)
            require(next.initialStates[start * 2 + c] == first.finalStates[(2 + start) * 2 + c], "per-start continuation");
    const auto starts = dynsyslab::core::readNpz(folder / fs::u8path(status.at("results").array()[0].string())).at("sample_start").doubles();
    require(starts.size() == first.values.size() && starts[0] == 0.0 && starts.back() == 1.0, "samples tagged with start");
    // What the diagram shows at a parameter is what its torus sections hold: every archived orbit there lies on an attractor
    // of the reply. Any point of the parameter asks for the same result; the picked one is marked.
    const auto at = [&](double ordinate) {
        return dynsyslab::workflow::sweepTorusSections(root, json::Value::Object{{"source", id}, {"parameter", next.orbitCoordinates[0]},
            {"ordinate", ordinate}, {"contract", "dynsyslab.torus-sections/1"}, {"periods", 24.0}, {"search", false}});
    };
    const auto sections = at(next.finalStates[0]);
    const auto gapTo = [&](const json::Value& attractor, const double* state) {
        const auto& states = attractor.at("grid").at("states").array();
        double best = 1e300;
        for (std::size_t k = 0; k + 256 < states.size(); k += 256)
            best = std::min(best, std::hypot(std::remainder(states[k].number() - state[0], 2 * pi), states[k + 1].number() - state[1]));
        return best;
    };
    for (std::size_t start = 0; start < 2; ++start) {
        double best = 1e300;
        for (const auto& a : sections.at("attractors").array()) best = std::min(best, gapTo(a, &next.finalStates[2 * start]));
        require(best < 0.05, "each start's archived orbit lies on a returned attractor");
    }
    for (std::size_t start = 0; start < 2; ++start) {
        const auto again = at(next.finalStates[2 * start]);
        require(again.at("reused").boolean() && again.at("attractors").array().size() == sections.at("attractors").array().size(),
                "another pick at the same parameter reuses the result");
        require(gapTo(again.at("attractors").array().front(), &next.finalStates[2 * start]) < 0.05, "and selects its own attractor");
    }
    // Basins: each archived orbit's end lies in the basin of the attractor it is on, and nearly every state settles.
    const auto mapped = dynsyslab::workflow::sweepTorusSections(root, json::Value::Object{{"source", id}, {"parameter", next.orbitCoordinates[0]},
        {"ordinate", next.finalStates[0]}, {"contract", "dynsyslab.torus-sections/1"}, {"periods", 24.0}, {"search", false}, {"basins", true}});
    const auto& basins = mapped.at("basins");
    const std::size_t columns = std::size_t(basins.at("columns").number()), rows = std::size_t(basins.at("rows").number());
    const auto& labels = basins.at("labels").array();
    require(labels.size() == columns * rows, "one label for each cell");
    require(std::count_if(labels.begin(), labels.end(), [](const auto& l) { return l.number() >= 0; }) > std::ptrdiff_t(0.98 * double(labels.size())), "the states settle");
    for (std::size_t start = 0; start < 2; ++start) {
        const double low = basins.at("low").number(), high = basins.at("high").number();
        const double angle = std::remainder(next.finalStates[2 * start], 2 * pi), rate = next.finalStates[2 * start + 1];
        const auto i = std::min(columns - 1, std::size_t((angle + pi) / (2 * pi) * double(columns)));
        const auto j = std::min(rows - 1, std::size_t((rate - low) / (high - low) * double(rows)));
        const auto label = labels[j * columns + i].number();
        require(label >= 0 && gapTo(mapped.at("attractors").array()[std::size_t(label)], &next.finalStates[2 * start]) < 0.05, "an attractor lies in its own basin");
    }
    std::cout << "several starts per point\n";
}

// A decreasing axis runs its continuation downward; it is a different branch from the upward sweep.
void downward(const fs::path& root) {
    dynsyslab::workflow::JobQueue queue(root);
    const auto up = dynsyslab::workflow::submitSweep(root, pendulumOver({1.06, 1.07, 1.08}));
    require(drain(queue) == 2, "upward sweep runs");
    const auto down = dynsyslab::workflow::submitSweep(root, pendulumOver({1.08, 1.07, 1.06}));
    require(down.at("reused_orbits").number() == 0.0, "a downward branch reuses nothing of the upward one");
    require(drain(queue) == 2, "downward sweep runs");
    const auto id = down.at("sweep_id").string();
    const auto status = dynsyslab::workflow::sweepStatus(root, id);
    require(status.at("state").string() == "completed", "downward sweep completes");
    const auto folder = dynsyslab::core::sweepDirectory(root, id);
    const auto first = dynsyslab::core::readSweepChunk(folder / fs::u8path(status.at("results").array()[0].string()));
    const auto next = dynsyslab::core::readSweepChunk(folder / fs::u8path(status.at("results").array()[1].string()));
    require(first.orbitCoordinates[0] == 1.08 && first.orbitCoordinates[1] == 1.07 && next.orbitCoordinates[0] == 1.06,
            "points run from the top down");
    require(next.initialStates[0] == first.finalStates[2] && next.initialStates[1] == first.finalStates[3],
            "1.06 continues from 1.07 on the way down");
    require(lastOrbitNote(next).at("continued_from").number() == 1.07, "continued from the point above");
    std::cout << "decreasing continuation axis\n";
}

// The point store: an identical sweep is the same sweep, an overlapping one computes only its new points.
void reuse(const fs::path& root) {
    dynsyslab::workflow::JobQueue queue(root);
    auto longName = oscillator("stroboscopic");
    longName.at("label") = std::string(260, 'n');   // longer than a path may be
    const auto first = dynsyslab::workflow::submitSweep(root, longName);
    require(drain(queue) == 1, "first sweep runs");
    require(dynsyslab::workflow::sweepStatus(root, first.at("sweep_id").string()).at("state").string() == "completed", "a long label is no obstacle");
    const auto plan = dynsyslab::workflow::planSweep(root, oscillator("stroboscopic"));
    require(plan.at("sweep_reuse").at("reused_orbits").number() == 2.0 && plan.at("queue_tasks").number() == 0.0,
            "plan: everything known");
    // The sweep id is a content hash of the spec: submitting it again returns the same, completed sweep.
    const auto again = dynsyslab::workflow::submitSweep(root, oscillator("stroboscopic"));
    require(again.at("sweep_id").string() == first.at("sweep_id").string() && again.at("existing").boolean()
            && again.at("reused_orbits").number() == 2.0 && again.at("orbits_to_compute").number() == 0.0
            && again.at("chunk_count").number() == 0.0, "identical sweep: the same sweep, nothing queued");
    // Another label and chunk size make a different spec text but the same sweep.
    auto relabelled = oscillator("stroboscopic");
    relabelled.at("label") = "relabelled";
    relabelled.at("campaign").at("systems_per_job") = 1.0;
    require(dynsyslab::workflow::submitSweep(root, relabelled).at("sweep_id").string() == first.at("sweep_id").string(),
            "label and chunking are not part of the identity");
    auto status = dynsyslab::workflow::sweepStatus(root, again.at("sweep_id").string());
    require(status.at("state").string() == "completed", "the identical sweep is complete");
    require(dynsyslab::workflow::campaignValidation(root, again.at("sweep_id").string()).at("valid").boolean(),
            "a resubmitted sweep validates");
    auto overlap = oscillator("stroboscopic");
    overlap.at("campaign").at("axes").array()[0].at("values") = json::parse("[2, 3]");
    const auto partial = dynsyslab::workflow::submitSweep(root, overlap);
    require(partial.at("reused_orbits").number() == 1.0 && partial.at("orbits_to_compute").number() == 1.0, "partial overlap");
    require(drain(queue) == 1, "one chunk for the new point");
    status = dynsyslab::workflow::sweepStatus(root, partial.at("sweep_id").string());
    require(status.at("state").string() == "completed" && status.at("results").array().size() == 2
            && status.at("orbits").at("computed").number() == 1.0, "only the new orbit computed");
    std::cout << "point store reuse\n";
}

// Continuation refinement: a denser grid computes only the new values, continuing the known branch.
void refinement(const fs::path& root) {
    dynsyslab::workflow::JobQueue queue(root);
    const auto coarse = dynsyslab::workflow::submitSweep(root, pendulumOver({1.06, 1.08}));
    require(drain(queue) == 1, "coarse sweep");
    json::Value selected = json::Value::Object{{"schema", "dynsyslab.sweep-refinement/v1"},
        {"source", coarse.at("sweep_id")}, {"first", 1.06}, {"last", 1.08}, {"points", 3.0}};
    const auto denser = dynsyslab::workflow::submitSweepRefinement(root, selected);
    require(denser.at("reused_orbits").number() == 2.0 && denser.at("orbits_to_compute").number() == 1.0, "only 1.07 is new");
    require(drain(queue) == 3, "one chunk, and the labels of what is there now and of the chunk");
    // A sub-interval joins the known branch at 1.07 (seeded at 1.06): only 1.075 is new.
    const auto plan = dynsyslab::workflow::planSweep(root, pendulumOver({1.07, 1.075, 1.08}));
    require(plan.at("sweep_reuse").at("reused_orbits").number() == 2.0, "plan sees the sub-interval's known points");
    selected.at("first") = 1.07;
    const auto sub = dynsyslab::workflow::submitSweepRefinement(root, selected);
    require(sub.at("reused_orbits").number() == 2.0 && sub.at("orbits_to_compute").number() == 1.0, "sub-interval");
    require(drain(queue) == 3, "one chunk for 1.075, and labels");
    const auto status = dynsyslab::workflow::sweepStatus(root, sub.at("sweep_id").string());
    require(status.at("state").string() == "completed", "refined sweep completes");
    const auto settings = status.at("sweep").at("settings_key").string();
    const auto known = dynsyslab::workflow::sweepPoints(root, {"", settings, {}});
    require(known.at("orbit_count").number() == 4.0 && known.at("orbits_by_sweep").object().size() == 3,
            "four orbits from three sweeps");
    const auto groups = dynsyslab::workflow::sweepPoints(root, {"nonlinear_pendulum", "", {}});
    require(groups.at("groups").array().size() == 1, "one settings group");
    const auto csv = root / "points.csv";
    const auto exported = dynsyslab::workflow::sweepPoints(root, {"", settings.substr(0, 8), csv});
    require(exported.at("sample_rows").number() == 16.0 && fs::file_size(csv) > 0, "exported samples");
    std::cout << "refinement and point queries\n";
}

// `sweep index`: a sweep published in another root joins this root's store under its own keys, so
// a new sweep there reuses it; its chunk is referenced in place and indexing twice changes nothing.
void indexElsewhere(const fs::path& root) {
    dynsyslab::workflow::JobQueue queue(root / "a");
    const auto ran = dynsyslab::workflow::submitSweep(root / "a", oscillator("stroboscopic"));
    require(drain(queue) == 1, "sweep runs in root a");
    const auto id = ran.at("sweep_id").string();
    const auto folder = dynsyslab::core::sweepDirectory(root / "a", id);
    const auto chunk = folder / "chunks" / dynsyslab::core::sweepChunkFileName(0, 1);
    const auto before = fs::last_write_time(chunk);
    auto indexed = dynsyslab::workflow::indexSweep(root / "b", folder);
    require(indexed.at("orbits").number() == 2.0 && indexed.at("chunks").number() == 1.0, "two orbits indexed");
    indexed = dynsyslab::workflow::indexSweep(root / "b", folder / "status.json");
    const auto points = dynsyslab::workflow::sweepPoints(root / "b", {"", indexed.at("settings_key").string(), {}});
    require(points.at("orbit_count").number() == 2.0 && points.at("orbits_by_sweep").object().count(id), "indexed once");
    const auto plan = dynsyslab::workflow::planSweep(root / "b", oscillator("stroboscopic"));
    require(plan.at("sweep_reuse").at("reused_orbits").number() == 2.0, "root b reuses the indexed orbits");
    const auto csv = root / "indexed.csv";
    const auto exported = dynsyslab::workflow::sweepPoints(root / "b", {"", indexed.at("settings_key").string(), csv});
    require(exported.at("sample_rows").number() == 6.0, "samples read through the relative chunk path");
    require(fs::last_write_time(chunk) == before && !fs::exists(root / "b" / "sweeps" / id), "chunk referenced, not copied");
    std::cout << "index a sweep from another root\n";
}

// Starts on a grid over a box: endpoints included, the first state component varying fastest.
void gridStarts(const fs::path& root) {
    auto job = oscillator("stroboscopic");
    job.at("initial_conditions") = json::parse(R"({"mode":"grid","count":6,"ranges":[[-1,1],[0,2]],"points":[3,2]})");
    const auto starts = dynsyslab::workflow::resolveOdeInitialConditions(job);
    const std::vector<double> expected{-1, 0, 0, 0, 1, 0, -1, 2, 0, 2, 1, 2};
    require(starts.trajectoryCount == 6 && starts.values == expected, "grid starts");
    const auto plan = dynsyslab::workflow::planSweep(root, job);
    require(plan.at("sweep_reuse").at("orbit_count").number() == 12.0, "two points x six starts");
    std::cout << "grid starts\n";
}

// Adaptive transient (campaign.sweep.transient): a damped linear oscillator settles to its period-1
// steady state long before the maximum transient; the transient used is recorded per orbit in the chunk
// notes and the point store, and the option makes different orbit keys from the fixed transient.
// The pendulum at gamma = 1.073 settles on period 2 and at gamma = 1.5 (chaotic, Taylor 2005, sec. 12.5)
// never settles, so it runs the full transient.
dynsyslab::core::SweepChunkRecord onlyChunk(const fs::path& root, const std::string& id) {
    const auto status = dynsyslab::workflow::sweepStatus(root, id);
    require(status.at("state").string() == "completed" && status.at("results").array().size() == 1, "one chunk");
    return dynsyslab::core::readSweepChunk(
        dynsyslab::core::sweepDirectory(root, id) / fs::u8path(status.at("results").array()[0].string()));
}

void adaptiveTransient(const fs::path& root) {
    dynsyslab::workflow::JobQueue queue(root);
    const auto fixed = dynsyslab::workflow::submitSweep(root, oscillator("stroboscopic"));
    require(drain(queue) == 1, "fixed-transient sweep runs");
    const auto fixedChunk = onlyChunk(root, fixed.at("sweep_id").string());
    for (const auto& note : fixedChunk.metadata.at("orbits").array())
        require(note.at("transient_cycles").number() == 60.0 && note.at("converged_period").isNull(),
                "a fixed transient runs every cycle");
    auto job = oscillator("stroboscopic");
    job.at("campaign").at("sweep").at("transient") = json::parse(R"({"minimum_cycles":10,"tolerance":1e-9})");
    const auto adaptive = dynsyslab::workflow::submitSweep(root, job);
    require(adaptive.at("reused_orbits").number() == 0.0, "the adaptive transient makes new orbit keys");
    require(drain(queue) == 1, "adaptive sweep runs");
    const auto id = adaptive.at("sweep_id").string();
    const auto chunk = onlyChunk(root, id);
    for (const auto& note : chunk.metadata.at("orbits").array()) {
        const double used = note.at("transient_cycles").number();
        require(used >= 10.0 && used < 60.0 && note.at("converged_period").number() == 1.0,
                "the oscillator settles early on period 1: " + std::to_string(used));
    }
    const double w = 1.5;  // the steady state is still the closed form (see linearOscillator)
    for (std::size_t row = 0; row < chunk.values.size(); ++row) {
        const double amplitude = chunk.orbitPoints[static_cast<std::size_t>(chunk.sampleOrbits[row])] == 0.0 ? 1.0 : 2.0;
        require(std::abs(chunk.values[row] - (amplitude / std::complex<double>(1.0 - w * w, 0.5 * w)).real()) < 1e-7,
                "adaptive samples on the steady state");
        require(std::abs(std::remainder(chunk.sampleTimes[row] * w, 2 * pi)) < 1e-9, "whole driver periods");
    }
    for (const auto& [member, point] : dynsyslab::core::SweepPointIndex(root / "job_manager" / "state.sqlite").members(id))
        require(point && point->transientCycles >= 10 && point->transientCycles < 60, "point store records the transient");

    auto pendulumAt = [](double gamma) {
        auto pendulumJob = pendulumOver({gamma});
        pendulumJob.at("time").at("transient_cycles") = 600.0;
        pendulumJob.at("initial_conditions").at("values") = json::parse("[[-0.07,2.79]]");
        pendulumJob.at("campaign").at("sweep").at("transient") =
            json::parse(R"({"minimum_cycles":20,"tolerance":1e-7,"max_period":4})");
        return pendulumJob;
    };
    const auto twice = dynsyslab::workflow::submitSweep(root, pendulumAt(1.073));
    const auto chaos = dynsyslab::workflow::submitSweep(root, pendulumAt(1.5));
    require(drain(queue) == 2, "pendulum sweeps run");
    const auto settledChunk = onlyChunk(root, twice.at("sweep_id").string());
    const auto& settled = settledChunk.metadata.at("orbits").array()[0];
    require(settled.at("converged_period").number() == 2.0 && settled.at("transient_cycles").number() < 600.0,
            "gamma 1.073 settles on period 2");
    const auto chaoticChunk = onlyChunk(root, chaos.at("sweep_id").string());
    const auto& chaotic = chaoticChunk.metadata.at("orbits").array()[0];
    require(chaotic.at("converged_period").isNull() && chaotic.at("transient_cycles").number() == 600.0,
            "the chaotic orbit runs the full transient");
    std::cout << "adaptive transient\n";
}

// Segmented continuation (campaign.sweep.segments): a line of 8 points in 3 segments starts at points
// 0, 2 and 5. A coarse chain of one-point chunks at 0 -> 2 -> 5 seeds each segment, and each segment's
// remaining points continue from its start, so after the coarse point of a segment its body and the
// next coarse point are ready together.
void segmented(const fs::path& root) {
    namespace d = dynsyslab::workflow::detail;
    require(d::sweepPreviousPoint(0, 8, 3) == 0 && d::sweepPreviousPoint(1, 8, 3) == 0
            && d::sweepPreviousPoint(2, 8, 3) == 0 && d::sweepPreviousPoint(5, 8, 3) == 2
            && d::sweepPreviousPoint(6, 8, 3) == 5 && d::sweepPreviousPoint(13, 8, 3) == 10
            && d::sweepPreviousPoint(5, 8, 1) == 4, "previous point of a segmented line");
    dynsyslab::workflow::JobQueue queue(root);
    auto job = pendulumOver({1.060, 1.062, 1.064, 1.066, 1.068, 1.070, 1.072, 1.074});
    job.at("campaign").at("sweep").at("segments") = 3.0;
    const auto submitted = dynsyslab::workflow::submitSweep(root, job);
    const auto& ids = submitted.at("job_ids").array();
    require(ids.size() == 6, "chunks (0) (1) (2) (3,4) (5) (6,7): " + std::to_string(ids.size()));
    const auto waitsFor = [&](std::size_t chunk) -> std::string {
        const auto found = queue.find(ids[chunk].string());
        return found->dependencies.empty() ? std::string("none") : found->dependencies[0].job;
    };
    require(waitsFor(0) == "none" && waitsFor(1) == ids[0].string() && waitsFor(2) == ids[0].string()
            && waitsFor(3) == ids[2].string() && waitsFor(4) == ids[2].string() && waitsFor(5) == ids[4].string(),
            "coarse chain 0 -> 2 -> 5, each segment after its start");
    require(drain(queue) == 6, "six chunks run");
    const auto id = submitted.at("sweep_id").string();
    const auto status = dynsyslab::workflow::sweepStatus(root, id);
    require(status.at("state").string() == "completed" && status.at("points").at("done").number() == 8.0,
            "segmented sweep completes");
    const auto folder = dynsyslab::core::sweepDirectory(root, id) / "chunks";
    const auto two = dynsyslab::core::readSweepChunk(folder / dynsyslab::core::sweepChunkFileName(2, 2));
    const auto five = dynsyslab::core::readSweepChunk(folder / dynsyslab::core::sweepChunkFileName(5, 5));
    const auto body = dynsyslab::core::readSweepChunk(folder / dynsyslab::core::sweepChunkFileName(6, 7));
    require(five.initialStates == two.finalStates && lastOrbitNote(five).at("continued_from").number() == 1.064,
            "point 5 continues from point 2 (coarse pass)");
    require(std::vector<double>(body.initialStates.begin(), body.initialStates.begin() + 2) == five.finalStates,
            "point 6 continues from point 5");
    // Segments change the continuation path, so the orbits are not those of the plain sweep.
    auto plain = job;
    plain.at("campaign").at("sweep").object().erase("segments");
    require(dynsyslab::workflow::planSweep(root, plain).at("sweep_reuse").at("reused_orbits").number() == 0.0,
            "plain continuation reuses no segmented orbit");
    auto shifted = job;
    shifted.at("campaign").at("axes").array().front().at("values").array().at(1) = 1.061;
    require(dynsyslab::workflow::planSweep(root, shifted).at("sweep_reuse").at("reused_orbits").number() == 0.0,
            "changing an intermediate grid value changes the segmented continuation path");
    bool rejected = false;
    auto noContinuation = job;
    noContinuation.at("campaign").at("sweep").at("continuation") = false;
    try { (void)dynsyslab::workflow::submitSweep(root, noContinuation); } catch (const std::invalid_argument&) { rejected = true; }
    require(rejected, "segments need continuation");
    std::cout << "segmented continuation\n";
}

void refinementStrategies(const fs::path& root) {
    namespace wf = dynsyslab::workflow;
    const auto source = wf::submitSweep(root, pendulumOver({1.06, 1.09})).at("sweep_id").string();
    const dynsyslab::core::CampaignRegistry registry(root / "job_manager" / "state.sqlite");
    const auto design = [&](const char* strategy) {
        const auto result = wf::submitSweepRefinement(root, json::Value::Object{
            {"schema", "dynsyslab.sweep-refinement/v1"}, {"source", source},
            {"first", 1.06}, {"last", 1.09}, {"points", 3.0}, {"strategy", strategy}, {"stable_windows", false}});
        require(result.at("point_count").number() == 3.0, "strategy keeps the requested resolution");
        return json::parse(registry.plan(result.at("sweep_id").string())->planJson);
    };
    const auto progressive = wf::submitSweepRefinement(root, json::Value::Object{
        {"schema", "dynsyslab.sweep-refinement/v1"}, {"source", source},
        {"first", 1.06}, {"last", 1.09}, {"points", 13.0}, {"order", "progressive"}});
    const auto& passes = progressive.at("passes").array();
    require(passes.size() == 3 && progressive.at("point_count").number() == 13.0,
        "progressive order preserves the requested grid size");
    const dynsyslab::core::JobStore jobStore(root / "job_manager" / "state.sqlite");
    std::set<double> stagedCoordinates;
    for (std::size_t i = 0; i < passes.size(); ++i) {
        const auto& pass = passes[i];
        const auto plan = json::parse(registry.plan(pass.at("sweep_id").string())->planJson);
        const auto& campaign = plan.at("campaign");
        const auto& coords = campaign.at("axes").array().front().at("values").array();
        require(!campaign.at("sweep").at("continuation").boolean(), "progressive passes restart independently");
        for (const auto& coordinate : coords)
            require(stagedCoordinates.insert(coordinate.number()).second, "progressive grids never double-compute a coordinate");
        for (const auto& jobId : pass.at("job_ids").array())
            require(jobStore.find(jobId.string())->priority == 2 - static_cast<int>(i),
                "coarse chunks have earlier dispatch priority");
    }
    require(stagedCoordinates.size() == 13 && *stagedCoordinates.begin() == 1.06 && *stagedCoordinates.rbegin() == 1.09,
        "progressive passes cover the complete requested grid");

    // Log-distance: as many values in each decade of the distance from the accumulation point, on both sides.
    const double center = 1.0828403;
    const auto logarithmic = wf::submitSweepRefinement(root, json::Value::Object{{"schema", "dynsyslab.sweep-refinement/v1"}, {"source", source},
        {"first", center - 1e-2}, {"last", center + 1e-3}, {"points", 91.0}, {"log_center", center}, {"order", "progressive"}});
    std::map<int, int> below, above;
    std::set<double> spaced;
    for (const auto& pass : logarithmic.at("passes").array()) {
        const auto planned = json::parse(registry.plan(pass.at("sweep_id").string())->planJson);
        for (const auto& value : planned.at("campaign").at("axes").array().front().at("values").array()) {
            const double d = value.number() - center;
            spaced.insert(value.number());
            if (d != 0.0) ++(d < 0 ? below : above)[int(std::floor(std::log10(std::abs(d)) + 1e-6))];
        }
    }
    require(spaced.size() == 91 && std::abs(*spaced.begin() - (center - 1e-2)) < 1e-11 && std::abs(*spaced.rbegin() - (center + 1e-3)) < 1e-11,
            "a log-spaced range keeps its ends and size: " + std::to_string(spaced.size()) + " values");
    for (int decade = -6; decade <= -4; ++decade)
        require(std::abs(below[decade] - 10) <= 1 && std::abs(above[decade] - 10) <= 1, "each decade of the distance gets as many values");

    // Consolidation: one batch of every sweep of this problem, undone on request; the orbits and their sweeps stay.
    const json::Value consolidate = json::Value::Object{{"schema", "dynsyslab.sweep-consolidate/v1"}, {"source", source}};
    dynsyslab::workflow::JobQueue queue(root);
    (void)queue.runNext("test");
    const auto merged = wf::consolidateSweeps(root, consolidate);
    require(merged.at("sweeps").number() >= 1.0 && merged.at("stored").number() >= 1.0, "published chunks join the combined store");
    require(wf::consolidateSweeps(root, consolidate).at("stored").number() == 0.0, "and are stored once");
    std::this_thread::sleep_for(std::chrono::milliseconds(2100));   // a reader that found no store looks again after 2 s (SweepPack.cpp)
    std::size_t compared = 0;
    for (const auto& entry : fs::recursive_directory_iterator(root / "sweeps")) {
        if (entry.path().extension() != ".npz" || entry.path().parent_path().filename() != "chunks") continue;
        const auto packed = dynsyslab::core::readPackedSweepChunk(entry.path());
        if (!packed) continue;
        std::ifstream file(entry.path(), std::ios::binary);
        const std::vector<std::uint8_t> bytes((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
        require(bytes == *packed, "the stored chunk is the file, byte for byte");
        require(dynsyslab::core::packedSweepChunkInfo(entry.path())->sha256 == dynsyslab::core::sha256File(entry.path()), "with its digest");
        ++compared;
    }
    require(compared >= 1, "chunks were compared");

    const auto attractors = design("attractors");
    require(attractors.at("initial_conditions").at("count").number() == 24.0
            && !attractors.at("campaign").at("sweep").at("continuation").boolean()
            && attractors.at("time").at("transient_cycles").number() >= 750.0,
            "attractor search prepares independent phase-space starts");
    // The search by Newton's method follows the cycles it finds: here one born in a fold, which no start of the source reaches.
    const auto searched = wf::submitSweepRefinement(root, json::Value::Object{{"schema", "dynsyslab.sweep-refinement/v1"}, {"source", source},
        {"first", 1.0765}, {"last", 1.0785}, {"points", 3.0}, {"strategy", "attractors"}});
    const auto& windows = searched.at("stable_windows");
    require(windows.at("found").number() >= 1.0 && !windows.at("sweeps").array().empty(), "windows are found and followed: " + json::dump(windows).substr(0, 300));
    require(searched.at("labels").at("job_ids").array().size() >= 1 + windows.at("sweeps").array().size(), "and their orbits are labelled");
    require(design("density").at("time").at("retained_cycles").number() >= 2048.0,
            "density lengthens the retained orbit");
    const auto cascade = design("cascade");
    require(cascade.at("time").at("transient_cycles").number() >= 1500.0
            && cascade.at("campaign").at("sweep").at("continuation").boolean(),
            "cascade follows one branch after a long transient");
    const auto reverse = design("reverse");
    const auto& values = reverse.at("campaign").at("axes").array().front().at("values").array();
    require(values.front().number() == 1.09 && values.back().number() == 1.06,
            "reverse continuation starts at the opposite endpoint");
}

// Even density: new values only where the computed ones (here at the two ends and near 1.0602) are far apart.
void evenDensity(const fs::path& root) {
    namespace wf = dynsyslab::workflow;
    wf::JobQueue queue(root);
    const auto source = wf::submitSweep(root, pendulumOver({1.06, 1.07})).at("sweep_id").string();
    (void)wf::submitSweep(root, pendulumOver({1.0601, 1.0602, 1.0603, 1.0604}));
    (void)drain(queue);
    const dynsyslab::core::SweepPointIndex index(root / "job_manager" / "state.sqlite");
    const auto key = wf::sweepStatus(root, source).at("sweep").at("settings_key").string();
    std::vector<double> all{1.06, 1.07};
    for (const auto& [value, _] : index.coordinatesIn(key, 1.06, 1.07)) all.push_back(value);
    const auto computed = all.size();
    const auto even = wf::submitSweepRefinement(root, json::Value::Object{{"schema", "dynsyslab.sweep-refinement/v1"}, {"source", source},
        {"first", 1.06}, {"last", 1.07}, {"points", 24.0}, {"strategy", "even"}});
    require(even.at("point_count").number() == 24.0, "as many new values as asked for");
    const auto evenPlan = json::parse(dynsyslab::core::CampaignRegistry(root / "job_manager" / "state.sqlite").plan(even.at("sweep_id").string())->planJson);
    for (const auto& value : evenPlan.at("campaign").at("axes").array().front().at("values").array()) all.push_back(value.number());
    std::sort(all.begin(), all.end());
    double widest = 0;
    for (std::size_t i = 1; i < all.size(); ++i) widest = std::max(widest, all[i] - all[i - 1]);
    require(computed >= 6 && widest < 1.25 * 0.0096 / 24, "no gap stays wide: " + std::to_string(widest));
    for (const double value : all) require(!(value > 1.06011 && value < 1.06019), "and the crowded part gets none");
    std::cout << "even density\n";
}

// Values gather where the band count changes: the first flip, 1.0663729, between period 1 at 1.06 and period 2 at 1.07 and 1.075.
void bandGuided(const fs::path& root) {
    namespace wf = dynsyslab::workflow;
    wf::JobQueue queue(root);
    auto job = pendulumOver({1.055, 1.06, 1.07, 1.075});
    job.at("time").at("transient_cycles") = 600.0;
    job.at("time").at("retained_cycles") = 64.0;       // enough to see a period
    const auto source = wf::submitSweep(root, job).at("sweep_id").string();
    const json::Value request = json::Value::Object{{"schema", "dynsyslab.sweep-refinement/v1"}, {"source", source}, {"strategy", "bands"},
        {"first", 1.055}, {"last", 1.075}, {"points", 12.0}, {"known_attractors", false}, {"labels", false}};
    bool refused = false;
    try { (void)wf::submitSweepRefinement(root, request); } catch (const std::invalid_argument&) { refused = true; }
    require(refused, "without labels there is nothing to go by");
    (void)drain(queue);
    (void)wf::submitSweepLabels(root, {source}, {}, 1, 0);
    (void)drain(queue);
    const auto refined = wf::submitSweepRefinement(root, request);
    const auto plan = json::parse(dynsyslab::core::CampaignRegistry(root / "job_manager" / "state.sqlite").plan(refined.at("sweep_id").string())->planJson);
    const auto& values = plan.at("campaign").at("axes").array().front().at("values").array();
    const auto near = std::count_if(values.begin(), values.end(), [](const auto& v) { return v.number() > 1.06 && v.number() < 1.07; });
    if (near < 11) for (const auto& v : values) std::cout << v.number() << ' ';
    for (const auto& file : fs::directory_iterator(root / "sweep_labels"))
        if (const auto labels = dynsyslab::core::readSweepLabels(file.path()))
            for (const auto& o : labels->orbits) if (near < 11) std::cout << "\n" << o.coordinate << " period " << o.period << " bands " << o.bands << " start " << o.start << ' ' << o.error;
    require(values.size() == 12 && near >= 11, "the values lie around the flip: " + std::to_string(near));
    std::cout << "band-guided values\n";
}

// A refinement follows the attractors the diagram shows, though its own start misses them; orbits on one cycle are repeats of it.
void knownAttractors(const fs::path& root) {
    namespace wf = dynsyslab::workflow;
    wf::JobQueue queue(root);
    auto one = pendulumOver({1.0785, 1.0795});
    one.at("campaign").at("sweep").at("continuation") = false;
    one.at("time").at("transient_cycles") = 120.0;
    auto many = one;
    many.at("initial_conditions") = json::parse(R"({"mode":"grid","count":24,"points":[8,3],"ranges":[[-2.748893571891069,2.748893571891069],[-3,3]]})");
    const auto source = wf::submitSweep(root, one).at("sweep_id").string();
    (void)wf::submitSweep(root, many);
    (void)drain(queue);
    const json::Value request = json::Value::Object{{"schema", "dynsyslab.sweep-refinement/v1"}, {"source", source}, {"first", 1.0785}, {"last", 1.0795}, {"points", 3.0}};
    const auto refined = wf::submitSweepRefinement(root, request);
    const auto known = refined.at("known_attractors").number();
    require(known >= 2.0 && known <= 6.0, "the diagram's attractors are starts: " + std::to_string(known));
    require(!refined.at("labels").at("job_ids").array().empty(), "labels follow a refinement");
    const auto id = refined.at("sweep_id").string();
    const auto plan = json::parse(dynsyslab::core::CampaignRegistry(root / "job_manager" / "state.sqlite").plan(id)->planJson);
    require(plan.at("initial_conditions").at("count").number() == 1.0 + known, "beside the sweep's own");
    (void)drain(queue);
    // The period-3 attractor near 0.67, 1.2 and 1.35 rad at the new value, 1.079.
    bool found = false;
    const auto status = wf::sweepStatus(root, id);
    for (const auto& name : status.at("results").array()) {
        const auto chunk = dynsyslab::core::readSweepChunk(dynsyslab::core::sweepDirectory(root, id) / fs::u8path(name.string()));
        for (std::size_t i = 0; i < chunk.orbitCoordinates.size(); ++i) {
            const double angle = std::remainder(chunk.finalStates[i * chunk.dimension], 6.283185307179586);
            found = found || (std::abs(chunk.orbitCoordinates[i] - 1.079) < 1e-9 && angle > 0.5 && angle < 1.5);
        }
    }
    require(found, "the period-3 attractor is on the new value too");
    auto off = request;
    off.at("known_attractors") = false;
    off.at("labels") = false;
    const auto plain = wf::submitSweepRefinement(root, off);
    require(plain.at("known_attractors").number() == 0.0 && plain.at("labels").isNull(), "and both can be left out");
    std::cout << "known attractors: " << known << "\n";
}

// The starter finds the end of chaos past the band near 6.55 at damping 0.75 and fills the range with nested grids.
void starterDiagram(const fs::path& root) {
    auto request = json::parse(R"({"schema":"dynsyslab.sweep-starter/v1","submit":false,"points":100,"last":2,"system":{"name":"nonlinear_pendulum",
        "parameters":{"length_m":1,"mass_kg":1,"gravity_m_s2":2.25,"damping_n_m_s":0.75},"driver":{"frequency_hz":0.15915494309189535,"phase_rad":0}}})");
    const auto given = dynsyslab::workflow::submitStarterDiagram(root, request);
    std::size_t total = 0, before = 0;
    std::set<double> all;
    for (const auto& job : given.at("jobs").array()) {
        const auto& values = job.at("campaign").at("axes").array().front().at("values").array();
        require(values.size() > before, "each pass is finer"); before = values.size(); total += values.size();
        for (const auto& v : values) all.insert(v.number());
    }
    require(given.at("jobs").array().size() == 3 && total == 101 && all.size() == 101 && *all.rbegin() == 2.0, "nested grids share no value");
    require(given.at("theory").array().size() == 2, "Melnikov's threshold and one band lie below 2");
    request.object().erase("last");
    const auto scouted = dynsyslab::workflow::submitStarterDiagram(root, request);
    const double last = scouted.at("chaos").at("last").number(), end = scouted.at("range").array()[1].number();
    require(last > 6.4 && last < 7.2 && end >= last && end <= 9, "the scout finds the last chaotic band: " + std::to_string(last));
    std::cout << "starter: chaos to " << last << ", range to " << end << "\n";
}

void invalid(const fs::path& root) {
    auto job = oscillator("stroboscopic");
    job.at("campaign").at("sweep").at("sampling") = "sideways";
    bool rejected = false;
    try { (void)dynsyslab::workflow::submitSweep(root, job); } catch (const std::invalid_argument&) { rejected = true; }
    require(rejected, "unknown sampling rejected");
    job = oscillator("stroboscopic");
    job.at("time") = json::parse(R"({"start":0,"stop":10,"output_step":0.1})");
    rejected = false;
    try { (void)dynsyslab::workflow::submitSweep(root, job); } catch (const std::invalid_argument&) { rejected = true; }
    require(rejected, "a sweep needs cycle-based time");
}

}  // namespace

// With arguments, only the named parts run; CTest runs groups of them side by side.
int main(int count, char** arguments) {
    std::cout << std::unitbuf;  // progress survives a crash
    const std::vector<std::pair<std::string, std::function<void(const fs::path&)>>> parts{
        {"stroboscopic", [](const fs::path& root) { linearOscillator(root, "stroboscopic"); }},
        {"poincare", [](const fs::path& root) { linearOscillator(root, "poincare"); }},
        {"continuation", continuation}, {"orphan", orphan}, {"multistart", multiStart}, {"downward", downward}, {"reuse", reuse},
        {"refinement", refinement}, {"strategies", refinementStrategies}, {"index", indexElsewhere}, {"grid", gridStarts},
        {"adaptive", adaptiveTransient}, {"segmented", segmented}, {"even", evenDensity}, {"bands", bandGuided},
        {"starter", starterDiagram}, {"known", knownAttractors}, {"invalid", invalid}};
    const std::vector<std::string> asked(arguments + 1, arguments + count);
    for (const auto& name : asked)
        if (std::none_of(parts.begin(), parts.end(), [&](const auto& part) { return part.first == name; })) { std::cerr << "no part " << name << '\n'; return 2; }
    // A root of its own per run, so concurrent or crashed runs never share archives or databases.
    const auto root = fs::temp_directory_path() / ("dynsyslab-sweep-test-" + (asked.empty() ? "all" : asked.front()) + "-"
        + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    std::error_code ignored;
    fs::remove_all(root, ignored);
    int code = 0;
    try {
        for (const auto& [name, run] : parts) {
            if (!asked.empty() && std::find(asked.begin(), asked.end(), name) == asked.end()) continue;
            const auto begun = std::chrono::steady_clock::now();
            run(root / name);
            std::cout << name << ": " << std::chrono::duration<double>(std::chrono::steady_clock::now() - begun).count() << " s\n";
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        code = 1;
    }
    fs::remove_all(root, ignored);
    return code;
}
