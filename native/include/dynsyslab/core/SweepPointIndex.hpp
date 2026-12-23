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
#include <functional>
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

// The periodic cycle an examined orbit ends on (period 0: none short enough), the first of its kind at its parameters.
struct SweepCycle {
    std::string orbitKey, settingsKey, coordinatesJson;
    double coordinate{};
    std::size_t period{};
    std::vector<double> states;   // period x dimension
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
    // The nearest orbit of every line of the diagram on each side of `coordinate`, at most `within` away. A line is one start of
    // one sweep (its branch). Read outward from the coordinate; a side ends when 4096 orbits in a row brought no new line.
    [[nodiscard]] std::vector<SweepPointRecord> nearLines(const std::string& settingsKey, double coordinate, double within,
        const std::function<bool(const SweepPointRecord&)>& accept = {}) const;
    [[nodiscard]] std::vector<SweepPointRecord> byBranch(const std::string& branchKey) const;
    // The distinct parameter values with an orbit in [first, last], rising, each with its coordinates.
    [[nodiscard]] std::vector<std::pair<double, std::string>> coordinatesIn(const std::string& settingsKey, double first, double last) const;
    void recordSettings(const std::string& settingsKey, const std::string& system, const std::string& descriptionJson);
    // Settings groups, optionally of one system, with how many orbits each holds.
    [[nodiscard]] std::vector<SweepSettingsGroup> settingsGroups(const std::string& system = {}) const;
    // Replaces the planned orbits of a sweep (submission).
    void setMembers(const std::string& sweepId, const std::vector<SweepMember>& members);
    // The sweeps that computed the orbits of a settings group.
    [[nodiscard]] std::vector<std::string> sweepsOf(const std::string& settingsKey) const;
    // Diagrams show the sweeps of one batch as a single sweep with this label. An empty batch takes them out of theirs. Only
    // this table changes: orbits, chunks, plans and the scheduler keep the sweep that computed them.
    void setBatch(const std::vector<std::string>& sweepIds, const std::string& batch, const std::string& label);
    // Orbits that repeat another one at the same parameters (workflow, SweepRepeats.hpp). displayReferences and nearLines leave
    // the repeats out; every other query and the samples keep them.
    [[nodiscard]] std::vector<SweepCycle> cyclesAt(const std::vector<std::string>& settingsKeys, double coordinate) const;
    void recordCycles(const std::vector<SweepCycle>& cycles, const std::vector<std::pair<std::string, std::string>>& repeats);
    [[nodiscard]] std::vector<SweepPointRecord> unexamined(const std::string& settingsKey) const;
    void forgetCycles(const std::string& settingsKey);   // its orbits all show again, until they are examined
    // settingsGroups without the orbit counts, which take a scan of the whole store.
    [[nodiscard]] std::vector<SweepSettingsGroup> settingsDescriptions() const;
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
