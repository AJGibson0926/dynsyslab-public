#include "SweepSeeds.hpp"
#include "SweepRepeats.hpp"

#include <dynsyslab/core/SweepPointIndex.hpp>
#include <dynsyslab/core/SweepResults.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <deque>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <mutex>

namespace dynsyslab::workflow::detail {
namespace {

namespace fs = std::filesystem;
constexpr std::size_t kTail = 128;        // section samples kept of each orbit
constexpr std::size_t kLongest = 32;      // the longest period looked for

double gapOf(const double* a, const double* b, std::size_t n, std::size_t angle, double wrap) {
    double sum = 0;
    for (std::size_t i = 0; i < n; ++i) {
        double d = a[i] - b[i];
        if (i == angle) d -= wrap * std::round(d / wrap);
        sum += d * d;
    }
    return std::sqrt(sum);
}

// The settings groups of the same problem: a diagram draws all its sweeps together (SweepProblem.hpp).
std::vector<std::string> problemGroups(const core::SweepPointIndex& index, const fs::path& root, const std::string& settingsKey) {
    // A drag asks many times a second: kept for ten seconds.
    using Clock = std::chrono::steady_clock;
    static std::mutex lock;
    static std::map<std::pair<fs::path, std::string>, std::pair<Clock::time_point, std::vector<std::string>>> kept;
    const std::lock_guard guard(lock);
    auto& [read, keys] = kept[{root, settingsKey}];
    if (!keys.empty() && Clock::now() - read < std::chrono::seconds(10)) return keys;
    read = Clock::now();
    keys = problemSettings(index, settingsKey);
    return keys;
}

// The last samples of a chunk's orbits. Chunks are immutable, and a drag or a movie stays in a few: those are kept.
struct ChunkTails {
    std::size_t dimension{};
    std::vector<std::size_t> first, count;   // of each orbit, in samples
    std::vector<double> states;
};
std::shared_ptr<const ChunkTails> chunkTails(const fs::path& path) {
    static std::mutex lock;
    static std::deque<std::pair<fs::path, std::shared_ptr<const ChunkTails>>> kept;
    {
        const std::lock_guard guard(lock);
        for (const auto& [name, chunk] : kept) if (name == path) return chunk;
    }
    const auto record = core::readSweepChunk(path);
    auto chunk = std::make_shared<ChunkTails>();
    chunk->dimension = record.dimension;
    std::size_t start = 0;
    for (const double value : record.sampleCounts) {
        const auto count = static_cast<std::size_t>(value), tail = std::min(count, kTail);
        const bool complete = (start + count) * record.dimension <= record.sampleStates.size();
        chunk->first.push_back(chunk->states.size() / std::max<std::size_t>(record.dimension, 1));
        chunk->count.push_back(complete ? tail : 0);
        if (complete) chunk->states.insert(chunk->states.end(), record.sampleStates.begin() + std::ptrdiff_t((start + count - tail) * record.dimension),
                                           record.sampleStates.begin() + std::ptrdiff_t((start + count) * record.dimension));
        start += count;
    }
    const std::lock_guard guard(lock);
    kept.emplace_back(path, chunk);
    if (kept.size() > 128) kept.pop_front();
    return chunk;
}

}  // namespace

SectionCloud sectionCloud(const double* states, std::size_t count, std::size_t dimension, std::size_t angle, double wrap) {
    SectionCloud cloud{dimension, count, 0, states, 0};
    if (!count) return cloud;
    const auto* last = states + (count - 1) * dimension;
    for (std::size_t k = 0; k < count; ++k) cloud.extent = std::max(cloud.extent, gapOf(states + k * dimension, last, dimension, angle, wrap));
    for (std::size_t p = 1; p <= kLongest && 2 * p <= count && !cloud.period; ++p) {
        bool repeats = true;
        for (std::size_t j = 0; j < p && repeats; ++j)
            repeats = gapOf(last - j * dimension, last - (j + p) * dimension, dimension, angle, wrap) < 1e-5;
        if (repeats) cloud.period = p;
    }
    return cloud;
}

bool sameCloud(const SectionCloud& a, const SectionCloud& b, std::size_t angle, double wrap, double drift) {
    if (!a.count || !b.count || a.dimension != b.dimension) return false;
    const auto nearby = [&](const double* p, const SectionCloud& cloud, double within) {
        for (std::size_t k = 0; k < cloud.count; ++k)
            if (gapOf(p, cloud.states + k * cloud.dimension, cloud.dimension, angle, wrap) < within) return true;
        return false;
    };
    if (a.period || b.period) {   // each point of one has a neighbour on the other, and there are as many
        if (a.period != b.period) return false;
        for (std::size_t k = a.count - a.period; k < a.count; ++k) if (!nearby(a.states + k * a.dimension, b, 1e-4 + drift)) return false;
        return true;
    }
    // Two samples of one irregular set lie over each other to within their spacing. Both ways: a band is not its neighbour's half.
    const double within = 1e-6 + drift + 0.05 * std::min(a.extent, b.extent);
    const auto covered = [&](const SectionCloud& p, const SectionCloud& q) {
        std::size_t hits = 0;
        for (std::size_t k = 0; k < p.count; ++k) hits += nearby(p.states + k * p.dimension, q, within);
        return hits * 10 >= p.count * 7;
    };
    return covered(a, b) && covered(b, a);
}

std::vector<SweepSeed> sweepSeeds(const fs::path& root, const SweepPointJob& point, double parameter, double picked,
                                  const json::Value& slice, std::size_t dimension) {
    const double neighborhood = std::max(1e-10, .02 * point.span);
    core::SweepPointIndex index(root / "job_manager" / "state.sqlite");
    const auto accept = [&](const core::SweepPointRecord& record) {
        if (record.branchKey == "solution_archive") return false;
        if (slice.isNull()) return true;
        const auto coordinates = json::parse(record.coordinatesJson).array();
        return coordinates.size() > 1 && coordinates[1].number() == slice.number();
    };
    std::vector<core::SweepPointRecord> lines;
    for (const auto& key : problemGroups(index, root, point.settingsKey)) {
        auto found = index.nearLines(key, parameter, neighborhood, accept);
        lines.insert(lines.end(), std::make_move_iterator(found.begin()), std::make_move_iterator(found.end()));
    }
    std::sort(lines.begin(), lines.end(), [&](const auto& a, const auto& b) {
        const double x = std::abs(a.coordinate - parameter), y = std::abs(b.coordinate - parameter);
        return x != y ? x < y : a.orbitKey < b.orbitKey;
    });
    struct Group { SweepSeed seed; std::vector<std::pair<double, SectionCloud>> members; };   // the first and the furthest member
    std::vector<Group> groups;
    std::vector<std::shared_ptr<const ChunkTails>> held;   // the clouds point into them
    // A branch moves by about a turn over the whole swept range; four times that is allowed for.
    const double slope = point.span > 0 ? 4 * point.wrap / point.span : 0;
    for (const auto& line : lines) {
        std::shared_ptr<const ChunkTails> chunk;
        try { chunk = chunkTails(root / fs::u8path(line.chunkPath)); }
        catch (const std::exception&) { continue; }
        if (chunk->dimension != dimension || line.orbitRow >= chunk->count.size() || !chunk->count[line.orbitRow]) continue;
        const auto* states = chunk->states.data() + chunk->first[line.orbitRow] * dimension;
        const auto count = chunk->count[line.orbitRow];
        held.push_back(chunk);
        const auto cloud = sectionCloud(states, count, dimension, point.component, point.wrap);
        double gap = std::numeric_limits<double>::infinity();
        for (std::size_t k = 0; k < count; ++k)
            gap = std::min(gap, std::abs(std::remainder(states[k * dimension + point.component] - picked, point.wrap)));
        const auto same = std::find_if(groups.begin(), groups.end(), [&](const Group& group) {
            return std::any_of(group.members.begin(), group.members.end(), [&](const auto& member) {
                return sameCloud(cloud, member.second, point.component, point.wrap, slope * std::abs(line.coordinate - member.first)); });
        });
        if (same != groups.end()) {
            ++same->seed.lines;
            same->seed.below |= line.coordinate <= parameter;
            same->seed.above |= line.coordinate >= parameter;
            same->seed.gap = std::min(same->seed.gap, gap);
            if (same->members.size() > 1) same->members.pop_back();
            same->members.emplace_back(line.coordinate, cloud);
            continue;
        }
        const auto* last = states + (count - 1) * dimension;
        bool recurring = cloud.period > 0;                  // or closing in on a period, slowly
        for (std::size_t p = 1; p <= kLongest && 2 * p < count && !recurring; ++p) recurring = gapOf(last, last - p * dimension, dimension, point.component, point.wrap) < 2e-3;
        groups.push_back({{{last, last + dimension}, line.orbitKey, std::abs(line.coordinate - parameter), gap, recurring, 1}, {{line.coordinate, cloud}}});
        auto& seed = groups.back().seed;
        seed.near = seed.distance <= .001 * point.span;
        seed.below = line.coordinate <= parameter;
        seed.above = line.coordinate >= parameter;
        seed.samples.assign(states, states + count * dimension);
    }
    std::vector<SweepSeed> seeds;
    // An irregular orbit from a column further away is a start only between two columns that show it (or when nothing is nearer):
    // on one side alone its attractor need not reach the parameter, and it would wander there for hundreds of periods.
    for (auto& group : groups)
        if (seeds.empty() || group.seed.near || group.seed.recurring || (group.seed.below && group.seed.above)) seeds.push_back(std::move(group.seed));
    return seeds;
}

}  // namespace dynsyslab::workflow::detail
