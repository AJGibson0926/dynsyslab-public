#pragma once
// The data contract between the sweep colouring pipeline and the Viewer's drawing (docs/BUILD_SPEED.md,
// docs/architecture/SWEEP_COLOURING.md). Contract version kSweepColourDataVersion.
//
// The Viewer only draws: it maps categories to palette colours and legends. Everything that reads sidecars, indexes them and
// stores the result between sessions lives here, in the core, so that a change to a toolbar, a drawing routine or a palette
// recompiles no numerical code and a change here is exercised by a core test with no window:
//   * SweepOrbitRef / SweepOrbitColour: one orbit of the diagram and the categories it was assigned;
//   * SweepColourMode: one colour mode's categories (name, label and colour strings, which categories the legend shows, the
//     compact key) - plain strings, no GDI;
//   * SweepLabelIndex and loadSweepLabelIndex: the label sidecars of every archive an orbit list touches, read with bounded
//     concurrency and indexed by orbit row;
//   * sweepColourSignature / readSweepColourCache / writeSweepColourCache: the display cache. Reading the label and ergodic
//     sidecars of a 470,000-orbit composite and partitioning it took 128 s warm and 197 s cold; the result is a pure function of
//     the orbit list and the sidecars, so it is stored once, under a signature of both. Never in the archive.
// The numerical steps (address alignment, attractor identity, ergodic components) are SweepOrbitLabels.hpp and
// ErgodicPartition.hpp.
#include "dynsyslab/core/ErgodicPartition.hpp"
#include "dynsyslab/core/SweepOrbitLabels.hpp"
#include "dynsyslab/core/SweepResults.hpp"

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace dynsyslab::core {

// Bump when the meaning of the stored categories changes; part of the cache signature.
inline constexpr std::uint64_t kSweepColourDataVersion = 2;

struct SweepOrbitRef {
    std::string key;          // sidecar key: the archive relative to the root, "|<samples>" for a run
    std::size_t row{};        // orbit row in the archive
    std::string chain;        // continuation chain (sweep and start), empty for a run
    double coordinate{};
};

struct SweepOrbitColour {
    std::size_t bands{1}, shift{};
    std::size_t addressBase{};   // first address category of the orbit's radix pattern; 0: trivial
    bool labelled{};
    std::uint16_t band{}, resonance{}, attractor{};   // categories of modes 2, 3 and 4
    std::uint16_t ergodic{};                           // category of mode 5 (set for every orbit, labelled or not)
    float lambda{std::numeric_limits<float>::quiet_NaN()};   // largest Lyapunov exponent per drive period; NaN: no label yet
};

// One colour mode: category i has label labels[i] and colour colors[i] ("#rrggbb"); legend lists the categories the legend
// shows; key is the compact swatch key drawn in place of a legend.
struct SweepColourMode {
    std::string name;
    std::vector<std::string> labels, colors;
    std::vector<std::size_t> legend;
    struct KeyItem { std::vector<std::string> colors; std::string text; };
    std::vector<KeyItem> key;
};

struct SweepColourSnapshot {
    std::vector<SweepOrbitColour> colours;
    std::vector<SweepColourMode> modes;   // address, bands, resonance, attractor, ergodic
};

// A label sidecar with its orbits findable by row (sidecars written by older tools list rows out of order).
struct IndexedSweepLabels {
    SweepOrbitLabels labels;
    std::vector<std::size_t> sparseRows;   // empty: rows are in order and `row` is the index

    explicit IndexedSweepLabels(SweepOrbitLabels data);
    [[nodiscard]] const SweepOrbitLabel* find(std::size_t row) const;
};
using SweepLabelPtr = std::shared_ptr<const IndexedSweepLabels>;
// Sidecar key -> its labels (null: no sidecar yet).
using SweepLabelIndex = std::map<std::string, SweepLabelPtr>;

// Reads the sidecar of every distinct key of `orbits` under `root`. Sidecars are immutable once written, so a read one is
// cached in the process; a missing one is looked for again on the next call. Many keys: the folder is listed once and the
// sidecars come from one packed file of the Viewer's cache, or from their own files on six threads (native/src/SidecarPack.hpp).
[[nodiscard]] SweepLabelIndex loadSweepLabelIndex(const std::filesystem::path& root, const std::vector<SweepOrbitRef>& orbits);
// The same for the ergodic averages (ErgodicPartition.hpp).
using SweepErgodicPtr = std::shared_ptr<const SweepErgodic>;
using SweepErgodicIndex = std::map<std::string, SweepErgodicPtr>;
[[nodiscard]] SweepErgodicIndex loadSweepErgodicIndex(const std::filesystem::path& root, const std::vector<SweepOrbitRef>& orbits);
// Forgets the sidecars read so far (about 1 kB per orbit): for a diagram whose colours are complete and stored.
void releaseSweepSidecars();

// FNV-1a over the data version, the orbit refs (key, row, chain, coordinate) and the modification times of the sidecar
// folders of `root`.
[[nodiscard]] std::uint64_t sweepColourSignature(const std::filesystem::path& root, const std::vector<SweepOrbitRef>& orbits);
// Where the snapshot of (root, signature) is stored: %LOCALAPPDATA%\DynSysLab\Viewer\sweep-colours-v1 (the temporary
// folder elsewhere).
[[nodiscard]] std::filesystem::path sweepColourCachePath(const std::filesystem::path& root, std::uint64_t signature);
[[nodiscard]] bool readSweepColourCache(const std::filesystem::path& root, std::uint64_t signature, SweepColourSnapshot& out) noexcept;
// Atomic: an interrupted write never reads back. The three newest snapshots of a root are kept.
void writeSweepColourCache(const std::filesystem::path& root, std::uint64_t signature, const SweepColourSnapshot&) noexcept;

// The colours last computed for a view (`view` names it, for example its overview key), with each orbit's identity: while a
// sweep runs, labels arrive every few seconds and the exact signature never repeats, but nearly every orbit keeps its colour.
// `sweeps` and `curveSweeps` are what else the first frame of the view shows before the archive is read.
struct SweepColourLatest {
    SweepColourSnapshot snapshot;
    std::vector<std::uint64_t> orbits;      // sweepOrbitId, one per colour
    std::vector<double> coordinates;        // one per colour
};
struct SweepFirstFrame {
    SweepColourMode sweeps;                 // the provenance mode: labels, colours and key of the sweeps
    std::vector<std::string> curveSweeps;   // sweeps whose stored curves the view shows besides its own
};
[[nodiscard]] std::uint64_t sweepOrbitId(const SweepOrbitRef& orbit);
[[nodiscard]] bool readSweepColourLatest(const std::string& view, SweepColourLatest& out) noexcept;
void writeSweepColourLatest(const std::string& view, const SweepColourLatest&) noexcept;
[[nodiscard]] bool readSweepFirstFrame(const std::string& view, SweepFirstFrame& out) noexcept;
void writeSweepFirstFrame(const std::string& view, const SweepFirstFrame&) noexcept;

// The headers of a diagram's chunk archives (orbits, coordinates, sample counts; never states or samples), so that a diagram made
// of thousands of files opens them once and not at every reload. `identity` names the file and its size and time: a header
// whose identity no longer matches is read from the archive again.
struct SweepChunkSummary { std::string identity; std::shared_ptr<const SweepChunkRecord> record; };
[[nodiscard]] bool readSweepChunkSummaries(const std::string& view, std::vector<SweepChunkSummary>& out) noexcept;
void writeSweepChunkSummaries(const std::string& view, const std::vector<SweepChunkSummary>&) noexcept;

}  // namespace dynsyslab::core
