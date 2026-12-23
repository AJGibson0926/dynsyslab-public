#pragma once
// Unattended parameter sweeps (bifurcation diagrams) on the native queue:
// docs/architecture/PARAMETER_SWEEPS.md. A sweep is a solve job with `campaign.sweep`; its chunks run
// as queue jobs, each publishing one immutable archive under <archive root>/sweeps/<id>/chunks/, and
// its status file <archive root>/sweeps/<id>/status.json (dynsyslab.sweep-status/v1) is rewritten
// atomically, at most every `status_interval_seconds`, by running chunks and by `queue serve`.

#include <dynsyslab/core/Execution.hpp>
#include <dynsyslab/workflow/Json.hpp>

#include <cstddef>
#include <filesystem>
#include <string>
#include <vector>

namespace dynsyslab::workflow {

// Recomputes the sweep's status (registry, published chunk files, running-chunk heartbeats and, for
// unpublished chunks only, short job-store reads) and publishes it when the previous file is older
// than the sweep's status interval or `force` is set. The update counter rises only when the content
// (state, counts, results, worker progress) changes. Returns the document now on disk; when another
// process is writing it, the previous document.
json::Value refreshSweepStatus(const std::filesystem::path& archiveRoot, const std::string& sweepId,
                               bool force = false);
// A sweep id or the path of its status file; refreshes (forced) and returns the status.
json::Value sweepStatus(const std::filesystem::path& archiveRoot, const std::string& idOrPath);
// Every sweep under archiveRoot/sweeps that has not completed, refreshed (throttled). Returns how many
// status files were examined. Called by `queue serve` between jobs.
std::size_t refreshActiveSweeps(const std::filesystem::path& archiveRoot);
// dynsyslab.sweep-list/v1: id, label, state, points done/total and status path of every sweep.
json::Value sweepList(const std::filesystem::path& archiveRoot);
// Completed, or failed with nothing left that can run.
[[nodiscard]] bool sweepSettled(const json::Value& status);
// The sweep id of an id or status-file path (the status file's sweep_id).
[[nodiscard]] std::string resolveSweepId(const std::filesystem::path& archiveRoot, const std::string& idOrPath);

// The worker hosts that take this archive's sweep chunks (job_manager/sweep-workers.json), or ["local"].
json::Value configuredSweepWorkers(const std::filesystem::path& archiveRoot);

// The point store (core/SweepPointIndex.hpp, in the job store database): every computed orbit
// (point x start) by content key. A sweep reuses known orbits and computes only the rest.
// planSweep: planJob of the spec plus sweep_reuse {orbit_count, reused_orbits, orbits_to_compute,
// settings_key} and the queue tasks still needed; records nothing.
json::Value planSweep(const std::filesystem::path& archiveRoot, const json::Value& job);
struct SweepPointsQuery {
    std::string system;              // settings groups of this system (empty: all)
    std::string settings;            // a settings key (or unique prefix): its orbits
    std::filesystem::path output;    // with settings: export every sample as CSV here
};
// dynsyslab.sweep-points/v1: settings groups, or the known orbits of one group with per-sweep counts.
json::Value sweepPoints(const std::filesystem::path& archiveRoot, const SweepPointsQuery& query);
// Records the orbits of an already published sweep (its folder or status.json, in this or another
// archive root) in archiveRoot's point store, keyed as the sweep would have keyed them; its chunks are
// referenced, never copied. Idempotent. Returns {sweep_id, label, settings_key, chunks, orbits, samples}.
json::Value indexSweep(const std::filesystem::path& archiveRoot, const std::filesystem::path& sweep);
// Records single long runs (solution archives sampled once per drive period) as one-point orbits of
// the problem of `likeSweep` (a stroboscopic one-axis sweep): coordinate = swept parameter / scale,
// the last `last` samples, under one settings group and the sweep name `label`. Archives of another
// system, other fixed parameters or another sampling are skipped with a reason. Referenced, not copied.
json::Value indexSolutionArchives(const std::filesystem::path& archiveRoot, const std::filesystem::path& likeSweep,
                                  const std::vector<std::filesystem::path>& archives, std::size_t last,
                                  const std::string& label);

// Label sidecars (core/SweepOrbitLabels.hpp) for every published chunk of `sweeps` (ids, folders or
// status files) and every long run indexed under the labels `runs`, skipping archives already labelled.
// Reads samples and final states only; re-sweeps nothing. Returns dynsyslab.sweep-labels/v1 with the
// count labelled and the seconds spent. Chunks are labelled on up to `threads` threads, in batches written in
// point order. A root without an ergodic box gets one spanning every sweep listed. docs/architecture/SWEEP_COLOURING.md.
json::Value labelSweeps(const std::filesystem::path& archiveRoot, const std::vector<std::string>& sweeps,
                        const std::vector<std::string>& runs, std::size_t threads = 1);

// Writes the Psi-clock (core/SweepOrbitLabels.hpp, sweepClockPath) of `sweep`'s problem, or of the root's only one, from a file of flip and merge
// parameters: {flips: [x...] or [{amplitude: A}...], merges: [x...] or {"2": x, ...}, inf}, or an object of
// such records chosen by `key`; the reports of the analytic queries flip_cascade and band_merges fit as they are. Values are divided by `scale` (a driver amplitude to the axis coordinate).
json::Value writeSweepClock(const std::filesystem::path& archiveRoot, const std::filesystem::path& source,
                            const std::string& key, double scale, const std::string& sweep = {});

// Queue library: submits labelSweeps as `sweep_labels` jobs at `priority` (negative: after the sweeps'
// own jobs): one now, and one after every `every`-th unpublished chunk job of each sweep (afterany),
// so labels follow a running sweep. Returns dynsyslab.sweep-labels-submit/v1 with the job ids.
json::Value submitSweepLabels(const std::filesystem::path& archiveRoot, const std::vector<std::string>& sweeps,
                              const std::vector<std::string>& runs, std::size_t every, int priority);

// Queue library (dynsyslab_queue): validates a sweep spec, submits its chunks (with continuation
// dependencies), writes the first status file and returns dynsyslab.sweep-submit/v1: sweep_id,
// status_file, job_ids, point_count, chunk_count.
json::Value submitSweep(const std::filesystem::path& archiveRoot, const json::Value& job);
// Submit a denser registered sweep range in plotted coordinates, retaining
// the original physics, sampling and continuation direction.
json::Value submitSweepRefinement(const std::filesystem::path& archiveRoot, const json::Value& request);
// Makes the sweeps of one diagram (one problem: core/SweepProblem.hpp) a single sweep to every view, whichever sweep computed an
// orbit, and adds their chunk files to the combined store that loads fastest (core/SweepPack.hpp). Request
// dynsyslab.sweep-consolidate/v1: source (any sweep of the diagram), label, pack (true), undo (false: true separates them again).
// Sweeps issued later stay separate until this is asked for again. No orbit, chunk file or plan changes.
json::Value consolidateSweeps(const std::filesystem::path& archiveRoot, const json::Value& request, const core::ExecutionContext& execution = {});
[[nodiscard]] json::Value findSweepCurves(const std::filesystem::path& archiveRoot, const json::Value& request);
json::Value sweepTrajectory(const std::filesystem::path& archiveRoot, const json::Value& request);
// The torus view of one sweep point, contract "dynsyslab.torus-sections/1" (sweepTrajectory with request.contract set to
// it): the attractor of the picked point (request.coexisting: and every other one), sampled on a drive-phase grid, and the
// periodic orbits with Floquet multipliers and eigen-directions (core/TorusSections.hpp); request.search adds the unstable
// ones. Stored in sweeps/<id>/trajectories and read back. docs/architecture/TORUS_SECTIONS.md.
json::Value sweepTorusSections(const std::filesystem::path& archiveRoot, const json::Value& request);

}  // namespace dynsyslab::workflow
