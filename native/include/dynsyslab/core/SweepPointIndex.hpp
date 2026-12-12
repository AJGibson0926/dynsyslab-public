#pragma once
// Content-addressed index of computed sweep orbits (docs/architecture/PARAMETER_SWEEPS.md, "Point
// store"). One row per orbit (parameter point x start) that some sweep computed: its key, where its
// samples live (an immutable chunk archive and the orbit's row in it) and its provenance. A second
// table lists the orbits each sweep plans, so status, reuse and the Viewer join plan and results with
// indexed lookups. It lives beside the job store (job_manager/state.sqlite).
//
// Keys (hex strings) are computed by the workflow (SweepKeys.cpp):
//   settings_key  everything but the swept values and the start (groups sweeps for the union view)
//   branch_key    continuation: settings, values of the other axes, start state, direction, origin
//   orbit_key     the orbit itself: branch_key + first-axis value, or settings + all values + start

#include <cstddef>
#include <filesystem>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace dynsyslab::core {

struct SweepPointRecord {
    std::string orbitKey, settingsKey, branchKey;
    std::string coordinatesJson;   // the point's axis values (JSON array)
    double coordinate{};           // first-axis value
    std::size_t startIndex{};      // start number within the computing sweep
    std::string startStateHash;    // hash of the state the orbit was integrated from
    double origin{};               // continuation: first-axis value where the branch was seeded
    std::string chunkPath;         // relative to the archive root
    std::size_t orbitRow{};        // row in the chunk archive's orbit arrays
    std::string sweepId;           // the sweep that computed it
    std::size_t sampleCount{};
    std::string createdUtc;
    // Transient cycles integrated before sampling; -1 when not recorded (orbits computed before the
    // column existed). Below time.transient_cycles when an adaptive transient converged early.
    long long transientCycles{-1};
};

// A settings group: every orbit sharing a settings key (system, fixed parameters, time, solver,
// sampling, axis paths). description_json is a readable summary of those settings.
struct SweepSettingsGroup {
    std::string settingsKey, system, descriptionJson;
    std::size_t orbitCount{};
};

struct SweepMember {
    std::string sweepId;
    std::size_t point{}, startIndex{};
    std::string orbitKey;
};

struct SweepDisplayReference {
    std::string chunkPath, sweepId, createdUtc;
    std::string runOrbitKey;  // empty for regular sweep chunks
    std::size_t orbitRow{}, sampleCount{};
    double coordinate{};
};

class SweepPointIndex {
public:
    explicit SweepPointIndex(const std::filesystem::path& database);
    ~SweepPointIndex();
    SweepPointIndex(const SweepPointIndex&) = delete;
    SweepPointIndex& operator=(const SweepPointIndex&) = delete;

    // Records computed orbits in one transaction; an orbit already known keeps its first record.
    void record(const std::vector<SweepPointRecord>& orbits);
    [[nodiscard]] std::map<std::string, SweepPointRecord> find(const std::vector<std::string>& orbitKeys) const;
    [[nodiscard]] std::vector<SweepPointRecord> bySettings(const std::string& settingsKey) const;
    [[nodiscard]] std::vector<SweepDisplayReference> displayReferences(const std::string& settingsKey) const;
    [[nodiscard]] std::vector<SweepPointRecord> nearCoordinate(const std::string& settingsKey,
                                                               double coordinate, std::size_t perSide = 12) const;
    [[nodiscard]] std::vector<SweepPointRecord> byBranch(const std::string& branchKey) const;
    void recordSettings(const std::string& settingsKey, const std::string& system, const std::string& descriptionJson);
    // Settings groups, optionally of one system, with how many orbits each holds.
    [[nodiscard]] std::vector<SweepSettingsGroup> settingsGroups(const std::string& system = {}) const;
    // Replaces the planned orbits of a sweep (submission).
    void setMembers(const std::string& sweepId, const std::vector<SweepMember>& members);
    // Member rows per sweep id (cleanup of members left by submissions that never registered a plan).
    [[nodiscard]] std::vector<std::pair<std::string, std::size_t>> memberCounts() const;
    std::size_t removeMembers(const std::string& sweepId);  // planned-orbit rows only; computed orbits stay
    // Planned orbits of a sweep in (point, start) order, each with its record when computed.
    [[nodiscard]] std::vector<std::pair<SweepMember, std::optional<SweepPointRecord>>> members(
        const std::string& sweepId) const;

private:
    struct Implementation;
    std::unique_ptr<Implementation> implementation_;
};

}  // namespace dynsyslab::core
