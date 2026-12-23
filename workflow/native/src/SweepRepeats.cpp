#include "SweepRepeats.hpp"
#include "SweepSeeds.hpp"

#include <dynsyslab/workflow/Json.hpp>

#include <dynsyslab/core/Settings.hpp>
#include <dynsyslab/core/SweepProblem.hpp>

#include <algorithm>
#include <cmath>
#include <map>

namespace dynsyslab::workflow::detail {
namespace {

bool within(const double* a, const double* b, std::size_t n, std::size_t component, double wrap, double distance) {
    for (std::size_t i = 0; i < n; ++i) {
        double d = a[i] - b[i];
        if (i == component && wrap > 0) d -= wrap * std::round(d / wrap);
        if (!(std::abs(d) < distance)) return false;
    }
    return true;
}

// The two lists of p states are one cycle, started anywhere on it.
bool sameCycle(const std::vector<double>& a, const std::vector<double>& b, std::size_t p, std::size_t component, double wrap, double distance) {
    if (a.size() != b.size() || !p) return false;
    const std::size_t n = a.size() / p;
    for (std::size_t shift = 0; shift < p; ++shift) {
        bool same = true;
        for (std::size_t k = 0; k < p && same; ++k) same = within(&a[k * n], &b[(k + shift) % p * n], n, component, wrap, distance);
        if (same) return true;
    }
    return false;
}

bool sameCoordinates(const std::string& a, const std::string& b) {   // to 12 digits, as the store's keys round
    if (a == b) return true;
    const auto p = json::parse(a).array(), q = json::parse(b).array();
    if (p.size() != q.size()) return false;
    for (std::size_t i = 0; i < p.size(); ++i) {
        const double x = p[i].number(std::nan("")), y = q[i].number(std::nan(""));
        if (!(std::abs(x - y) <= 1e-12 * std::max(std::abs(x), std::abs(y)))) return false;
    }
    return true;
}

}  // namespace

std::vector<std::string> problemSettings(const core::SweepPointIndex& index, const std::string& settingsKey) {
    std::vector<std::string> keys{settingsKey};
    const auto groups = index.settingsDescriptions();
    const auto own = std::find_if(groups.begin(), groups.end(), [&](const auto& group) { return group.settingsKey == settingsKey; });
    if (own == groups.end()) return keys;
    const auto problem = core::sweepProblem(own->descriptionJson);
    for (const auto& group : groups)
        if (group.settingsKey != settingsKey && group.system == own->system && core::sweepProblem(group.descriptionJson) == problem)
            keys.push_back(group.settingsKey);
    return keys;
}

std::size_t markRepeats(core::SweepPointIndex& index, const std::vector<std::string>& problem, const std::vector<core::SweepPointRecord>& orbits,
                        const core::SweepChunkRecord& chunk, std::size_t component, double wrap) {
    static const double distance = core::settings::number("sweeps", "repeats.distance");
    const std::size_t n = chunk.dimension;
    if (!n || component >= n) return 0;
    std::vector<std::size_t> first;
    std::size_t total = 0;
    for (const double count : chunk.sampleCounts) { first.push_back(total); total += static_cast<std::size_t>(count); }
    std::vector<core::SweepCycle> cycles;
    std::vector<std::pair<std::string, std::string>> repeats;
    std::map<double, std::vector<core::SweepCycle>> columns;   // the cycles known at each parameter value of this chunk
    for (const auto& orbit : orbits) {
        if (orbit.orbitRow >= first.size() || orbit.branchKey == "solution_archive") continue;
        const auto count = static_cast<std::size_t>(chunk.sampleCounts[orbit.orbitRow]), tail = std::min<std::size_t>(count, 128);
        core::SweepCycle cycle{orbit.orbitKey, orbit.settingsKey, orbit.coordinatesJson, orbit.coordinate, 0, {}};
        const auto end = (first[orbit.orbitRow] + count) * n;
        if (count && end <= chunk.sampleStates.size()) {
            const auto* states = chunk.sampleStates.data() + end - tail * n;
            cycle.period = sectionCloud(states, tail, n, component, wrap).period;
            if (cycle.period) cycle.states.assign(states + (tail - cycle.period) * n, states + tail * n);
        }
        auto [column, fresh] = columns.try_emplace(orbit.coordinate);
        if (fresh) column->second = index.cyclesAt(problem, orbit.coordinate);
        const auto known = std::find_if(column->second.begin(), column->second.end(), [&](const auto& other) {
            return cycle.period && other.period == cycle.period && other.orbitKey != cycle.orbitKey && sameCoordinates(other.coordinatesJson, cycle.coordinatesJson)
                && sameCycle(cycle.states, other.states, cycle.period, component, wrap, distance);
        });
        if (known != column->second.end()) { repeats.emplace_back(orbit.orbitKey, known->orbitKey); continue; }
        cycles.push_back(cycle);
        column->second.push_back(std::move(cycle));
    }
    index.recordCycles(cycles, repeats);
    return repeats.size();
}

RepeatCount markAllRepeats(core::SweepPointIndex& index, const std::filesystem::path& root, const std::vector<std::string>& problem,
                           std::size_t component, double wrap, const std::function<void(std::size_t, std::size_t)>& progress,
                           const std::function<bool()>& cancelled) {
    std::map<std::string, std::vector<core::SweepPointRecord>> chunks;
    for (const auto& key : problem)
        for (auto& orbit : index.unexamined(key)) chunks[orbit.chunkPath].push_back(std::move(orbit));
    RepeatCount result;
    std::size_t done = 0;
    for (const auto& [path, orbits] : chunks) {
        if (cancelled && cancelled()) { result.cancelled = true; break; }
        try {
            result.repeats += markRepeats(index, problem, orbits, core::readSweepChunk(root / std::filesystem::u8path(path)), component, wrap);
            result.examined += orbits.size();
        } catch (const std::exception&) {}   // a chunk that cannot be read now is examined the next time
        if (progress) progress(++done, chunks.size());
    }
    return result;
}

}  // namespace dynsyslab::workflow::detail
