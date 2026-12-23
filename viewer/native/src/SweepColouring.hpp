#pragma once
// Colour modes of the sweep bifurcation diagram beyond provenance (docs/architecture/SWEEP_COLOURING.md):
// mixed-radix address, band count, slowest resonance and attractor identity. Every number comes from the
// label sidecars the labelling job stored (core/SweepOrbitLabels.hpp); the address alignment and the
// attractor identity are the core's (alignAddresses, attractorIdentity); so are the ergodic components and quotient
// coordinates (ergodicSweepColours, from the ergodic sidecars; SweepErgodicColouring.cpp). This file only maps labels
// to colours and legends; an orbit without a sidecar yet is drawn grey ("not labelled yet").
#include "dynsyslab_viewer/SweepFigure.hpp"
#include "dynsyslab_viewer/Model.hpp"

#include <cstdint>
#include <limits>
#include <filesystem>
#include <optional>
#include <string>
#include <vector>

namespace dsl {

// The orbit list and the per-orbit categories are the core's data contract (dynsyslab/core/SweepColourData.hpp).
using SweepOrbitRef = dynsyslab::core::SweepOrbitRef;
using SweepOrbitColour = dynsyslab::core::SweepOrbitColour;

// The order of Figure::sweepModes: provenance first (built by the payload), then these five.
enum SweepModeIndex : std::size_t { kModeSweep = 0, kModeAddress, kModeBands, kModeResonance, kModeAttractor, kModeErgodic };

// Appends the modes address, bands, resonance, attractor and ergodic to `modes` and returns each orbit's colours. Without
// `ergodic` the last mode is a placeholder and nothing is cached: the partition takes ten times as long as all the others.
[[nodiscard]] std::vector<SweepOrbitColour> colourSweepOrbits(const std::filesystem::path& root,
                                                              const std::vector<SweepOrbitRef>& orbits,
                                                              std::vector<SweepFigure::SweepMode>& modes, bool ergodic = true);
// The ergodic mode alone (SweepErgodicColouring.cpp): sets each orbit's `ergodic` category.
[[nodiscard]] SweepFigure::SweepMode ergodicSweepMode(const std::filesystem::path& root, const std::vector<SweepOrbitRef>& orbits,
                                                 std::vector<SweepOrbitColour>& colours);
// Category of sample n (in time order within its orbit) in the address mode.
[[nodiscard]] std::uint16_t sweepAddressCategory(const SweepOrbitColour& orbit, std::size_t sample);

// The Psi-clock marks (sorted flips and merges) and accumulation point of the settings group's problem, when `sweep clock` wrote them.
struct SweepClock { std::vector<double> marks; std::optional<double> accumulation; std::optional<SweepFigure::SweepCascade> cascade; };
[[nodiscard]] SweepClock readSweepClock(const std::filesystem::path& root, const std::string& settingsKey);

}  // namespace dsl
