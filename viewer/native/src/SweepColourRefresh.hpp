#pragma once
// Colours of a large sweep diagram in a window (docs/architecture/SWEEP_COLOURING.md, "In a window"). Reading every label
// sidecar and partitioning 336,000 orbits takes two to three minutes, and while a sweep runs new labels arrive before that is
// done, so the exact answer is never the stored one. A window therefore draws with the colours it last computed, matched orbit by
// orbit, and brings them up to date in one background thread. Exports and the command line always wait for the exact colours.
#include "SweepColouring.hpp"

#include <cstdint>
#include <filesystem>
#include <string>
#include <vector>

namespace dsl {

enum class SweepColourState { exact, earlier, pending };   // pending: none stored yet; the orbits are drawn unlabelled

// Set by the programs with a window; process-wide.
void setSweepColoursInBackground(bool on);
// Rises when the background thread has stored newer colours: part of a shown sweep's change counter.
[[nodiscard]] std::uint64_t sweepColourRevision();
// As colourSweepOrbits, but never waits for a large recomputation in a program that called setSweepColoursInBackground(true).
// `view` names the stored colours. Nothing is appended to `modes` when pending.
[[nodiscard]] std::vector<SweepOrbitColour> windowSweepColours(const std::filesystem::path& root, const std::string& view,
    const std::vector<SweepOrbitRef>& orbits, std::vector<SweepFigure::SweepMode>& modes, SweepColourState& state);

// The exponent of every labelled orbit by parameter, for the Lyapunov strip.
[[nodiscard]] std::shared_ptr<const SweepFigure::SweepLyapunov> sweepLyapunovProfile(const std::vector<double>& coordinates,
    const std::vector<SweepOrbitColour>& colours);

}  // namespace dsl
