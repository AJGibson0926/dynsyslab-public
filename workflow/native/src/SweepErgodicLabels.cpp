// Ergodic-average sidecars of sweep chunks and runs (SweepErgodicLabels.hpp).
#include "SweepErgodicLabels.hpp"

#include <dynsyslab/core/ErgodicPartition.hpp>
#include <dynsyslab/core/SweepResults.hpp>

#include <algorithm>
#include <cmath>

namespace dynsyslab::workflow::detail {
namespace {
namespace fs = std::filesystem;
namespace c = dynsyslab::core;
constexpr double kPi = 3.141592653589793238462643383279502884;

struct Range {
    std::vector<double> lower, upper;
    void add(const double* states, std::size_t count, std::size_t dimension) {
        if (lower.empty()) { lower.assign(dimension, INFINITY); upper.assign(dimension, -INFINITY); }
        if (lower.size() != dimension) return;
        for (std::size_t n = 0; n < count; ++n)
            for (std::size_t j = 0; j < dimension; ++j) {
                const double x = states[n * dimension + j];
                if (!std::isfinite(x)) continue;
                lower[j] = std::min(lower[j], x);
                upper[j] = std::max(upper[j], x);
            }
    }
};

// The root's box: read, or fixed now from `range` (5 % margins; angles [-pi, pi)) and stored for every later chunk.
std::pair<c::ErgodicBox, std::size_t> rootBox(const fs::path& root, const Range& range, const std::vector<std::size_t>& angles) {
    if (auto stored = c::readErgodicBox(c::sweepErgodicBoxPath(root))) return *stored;
    c::ErgodicBox box{range.lower, range.upper};
    for (std::size_t j = 0; j < box.lower.size(); ++j) {
        if (!std::isfinite(box.lower[j]) || !std::isfinite(box.upper[j])) { box.lower[j] = -1; box.upper[j] = 1; }
        const double margin = 0.05 * std::max(box.upper[j] - box.lower[j], 1e-9);
        box.lower[j] -= margin; box.upper[j] += margin;
    }
    for (const auto a : angles) if (a < box.lower.size()) { box.lower[a] = -kPi; box.upper[a] = kPi; }
    const auto maxWave = c::defaultErgodicMaxWave(box.lower.size());
    c::writeErgodicBox(c::sweepErgodicBoxPath(root), box, maxWave);
    return {box, maxWave};
}
}  // namespace

void fixErgodicBox(const fs::path& root, const std::vector<fs::path>& chunks, const std::vector<std::size_t>& angles) {
    if (chunks.empty() || fs::exists(c::sweepErgodicBoxPath(root))) return;
    Range range;   // first use: the box spans every chunk listed
    for (const auto& path : chunks) {
        const auto record = c::readSweepChunk(path);
        range.add(record.sampleStates.data(), record.sampleOrbits.size(), record.dimension);
    }
    rootBox(root, range, angles);
}

std::size_t writeChunkErgodic(const fs::path& root, const std::vector<fs::path>& chunks, const std::vector<std::size_t>& angles) {
    std::vector<fs::path> missing;
    for (const auto& path : chunks)
        if (!fs::exists(c::sweepErgodicPath(root, fs::relative(path, root).generic_u8string()))) missing.push_back(path);
    if (missing.empty()) return 0;
    fixErgodicBox(root, chunks, angles);
    Range range;
    std::size_t written = 0;
    for (const auto& path : missing) {
        const auto record = c::readSweepChunk(path);
        if (range.lower.empty()) range.add(record.sampleStates.data(), record.sampleOrbits.size(), record.dimension);
        const auto [box, maxWave] = rootBox(root, range, angles);
        if (box.lower.size() != record.dimension) continue;   // another problem's box: no comparable averages
        const auto dictionary = c::ergodicDictionary(record.dimension, maxWave);
        c::SweepErgodic sidecar;
        sidecar.source = fs::relative(path, root).generic_u8string();
        sidecar.box = box; sidecar.maxWave = maxWave;
        const std::size_t width = std::max<std::size_t>(1, record.axisCount);
        std::size_t sample = 0;
        for (std::size_t row = 0; row < record.orbitCount(); ++row) {
            const auto count = static_cast<std::size_t>(record.sampleCounts[row]);
            while (sample < record.sampleOrbits.size() && static_cast<std::size_t>(record.sampleOrbits[sample]) < row) ++sample;
            c::SweepErgodicOrbit orbit;
            orbit.row = row;
            orbit.coordinate = record.orbitCoordinates[row * width];
            if (count && sample + count <= record.sampleOrbits.size())
                orbit.averages = c::ergodicAverages(record.sampleStates.data() + sample * record.dimension, count, box, dictionary);
            sidecar.orbits.push_back(std::move(orbit));
        }
        c::writeSweepErgodic(c::sweepErgodicPath(root, sidecar.source), sidecar);
        ++written;
    }
    return written;
}

bool writeRunErgodic(const fs::path& root, const std::string& key, const double* states, std::size_t count,
                     std::size_t dimension, double coordinate, const std::vector<std::size_t>& angles) {
    const auto path = c::sweepErgodicPath(root, key);
    if (fs::exists(path)) return false;
    Range range;
    range.add(states, count, dimension);
    const auto [box, maxWave] = rootBox(root, range, angles);
    if (box.lower.size() != dimension) return false;
    const auto dictionary = c::ergodicDictionary(dimension, maxWave);
    c::SweepErgodic sidecar{key, box, maxWave, {{0, coordinate, c::ergodicAverages(states, count, box, dictionary)}}};
    c::writeSweepErgodic(path, sidecar);
    return true;
}

}  // namespace dynsyslab::workflow::detail
