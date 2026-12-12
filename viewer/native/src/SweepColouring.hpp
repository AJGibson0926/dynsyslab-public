#pragma once
// Colour modes of the sweep bifurcation diagram beyond provenance (docs/architecture/SWEEP_COLOURING.md):
// mixed-radix address, band count, slowest resonance and attractor identity. Every number comes from the
// label sidecars the labelling job stored (core/SweepOrbitLabels.hpp); the address alignment and the
// attractor identity are the core's (alignAddresses, attractorIdentity). This file only maps labels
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
};

// The order of Figure::sweepModes: provenance first (built by the payload), then these four.
enum SweepModeIndex : std::size_t { kModeSweep = 0, kModeAddress, kModeBands, kModeResonance, kModeAttractor };

// Appends the modes address, bands, resonance and attractor to `modes` and returns each orbit's colours.
[[nodiscard]] std::vector<SweepOrbitColour> colourSweepOrbits(const std::filesystem::path& root,
                                                              const std::vector<SweepOrbitRef>& orbits,
                                                              std::vector<Figure::SweepMode>& modes);
// Category of sample n (in time order within its orbit) in the address mode.
[[nodiscard]] std::uint16_t sweepAddressCategory(const SweepOrbitColour& orbit, std::size_t sample);

// The root's Psi-clock marks (sorted flips and merges) and accumulation point, when `sweep clock` wrote one.
struct SweepClock { std::vector<double> marks; std::optional<double> accumulation; };
[[nodiscard]] SweepClock readSweepClock(const std::filesystem::path& root);

}  // namespace dsl
