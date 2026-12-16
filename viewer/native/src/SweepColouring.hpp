#pragma once
// Colour modes of the sweep bifurcation diagram beyond provenance (docs/architecture/SWEEP_COLOURING.md):
// mixed-radix address, band count, slowest resonance and attractor identity. Every number comes from the
// label sidecars the labelling job stored (core/SweepOrbitLabels.hpp); the address alignment and the
// attractor identity are the core's (alignAddresses, attractorIdentity); so are the ergodic components and quotient
// coordinates (ergodicSweepColours, from the ergodic sidecars; SweepErgodicColouring.cpp). This file only maps labels
// to colours and legends; an orbit without a sidecar yet is drawn grey ("not labelled yet").
#include "dynsyslab_viewer/Model.hpp"

#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>
#include <vector>

namespace dsl {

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
};

// The order of Figure::sweepModes: provenance first (built by the payload), then these five.
enum SweepModeIndex : std::size_t { kModeSweep = 0, kModeAddress, kModeBands, kModeResonance, kModeAttractor, kModeErgodic };

// Appends the modes address, bands, resonance, attractor and ergodic to `modes` and returns each orbit's colours.
[[nodiscard]] std::vector<SweepOrbitColour> colourSweepOrbits(const std::filesystem::path& root,
                                                              const std::vector<SweepOrbitRef>& orbits,
                                                              std::vector<Figure::SweepMode>& modes);
// The ergodic mode alone (SweepErgodicColouring.cpp): sets each orbit's `ergodic` category.
[[nodiscard]] Figure::SweepMode ergodicSweepMode(const std::filesystem::path& root, const std::vector<SweepOrbitRef>& orbits,
                                                 std::vector<SweepOrbitColour>& colours);
// Category of sample n (in time order within its orbit) in the address mode.
[[nodiscard]] std::uint16_t sweepAddressCategory(const SweepOrbitColour& orbit, std::size_t sample);

// The root's Psi-clock marks (sorted flips and merges) and accumulation point, when `sweep clock` wrote one.
struct SweepClock { std::vector<double> marks; std::optional<double> accumulation; std::optional<Figure::SweepCascade> cascade; };
[[nodiscard]] SweepClock readSweepClock(const std::filesystem::path& root);

}  // namespace dsl
