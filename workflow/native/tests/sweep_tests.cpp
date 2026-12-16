// Parameter sweeps (docs/architecture/PARAMETER_SWEEPS.md): stroboscopic and Poincare reduction of a
// driven linear oscillator against its closed-form steady state, a continuation sweep of the driven
// pendulum run chunk by chunk on the queue (status file, chunk archives, validation), repair after a
// cancelled chunk, recovery of a job whose worker process died, several starts per point, a decreasing
// continuation axis, and the point store: reuse, partial overlap and refinement. Tiny sweeps.
#include <dynsyslab/core/JobStore.hpp>
#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/CampaignRegistry.hpp>
#include <dynsyslab/core/SweepPointIndex.hpp>
#include <dynsyslab/core/SweepResults.hpp>
#include <dynsyslab/workflow/Queue.hpp>
#include <dynsyslab/workflow/Solve.hpp>
#include <dynsyslab/workflow/Sweep.hpp>
#include <dynsyslab/workflow/SweepCurveSearch.hpp>

#include "../src/SweepDesign.hpp"

#include <chrono>
#include <cmath>
#include <complex>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <set>
#include <string>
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
    const auto first = dynsyslab::workflow::submitSweep(root, oscillator("stroboscopic"));
    require(drain(queue) == 1, "first sweep runs");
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
    require(drain(queue) == 1, "one chunk");
    // A sub-interval joins the known branch at 1.07 (seeded at 1.06): only 1.075 is new.
    const auto plan = dynsyslab::workflow::planSweep(root, pendulumOver({1.07, 1.075, 1.08}));
    require(plan.at("sweep_reuse").at("reused_orbits").number() == 2.0, "plan sees the sub-interval's known points");
    selected.at("first") = 1.07;
    const auto sub = dynsyslab::workflow::submitSweepRefinement(root, selected);
    require(sub.at("reused_orbits").number() == 2.0 && sub.at("orbits_to_compute").number() == 1.0, "sub-interval");
    require(drain(queue) == 1, "one chunk for 1.075");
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
            {"first", 1.06}, {"last", 1.09}, {"points", 3.0}, {"strategy", strategy}});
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

    const auto attractors = design("attractors");
    require(attractors.at("initial_conditions").at("count").number() == 24.0
            && !attractors.at("campaign").at("sweep").at("continuation").boolean()
            && attractors.at("time").at("transient_cycles").number() >= 750.0,
            "attractor search prepares independent phase-space starts");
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

int main() {
    std::cout << std::unitbuf;  // progress survives a crash
    // A root of its own per run, so concurrent or crashed runs never share archives or databases.
    const auto root = fs::temp_directory_path() / ("dynsyslab-sweep-test-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    std::error_code ignored;
    fs::remove_all(root, ignored);
    try {
        linearOscillator(root / "stroboscopic", "stroboscopic");
        linearOscillator(root / "poincare", "poincare");
        continuation(root / "pendulum");
        orphan(root / "orphan");
        multiStart(root / "multistart");
        downward(root / "downward");
        reuse(root / "reuse");
        refinement(root / "refinement");
        refinementStrategies(root / "refinement-strategies");
        indexElsewhere(root / "index");
        gridStarts(root / "grid");
        adaptiveTransient(root / "adaptive");
        segmented(root / "segmented");
        invalid(root / "invalid");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        fs::remove_all(root, ignored);
        return 1;
    }
    fs::remove_all(root, ignored);
    return 0;
}
