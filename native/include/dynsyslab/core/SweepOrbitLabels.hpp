#pragma once
// Stored labels of sweep orbits and the colourings derived from them (docs/architecture/SWEEP_COLOURING.md).
//
// Each chunk archive (or solution archive indexed as a one-orbit run) gets one label sidecar,
// <archive root>/sweep_labels/<key hash>.json (dynsyslab.sweep-orbit-labels/v1), written once by the
// labelling job (`sweep labels`, workflow SweepLabels.cpp) and never rewritten; chunks are not touched.
// A sidecar holds per orbit row the intrinsic labels of OrbitLabels.hpp: period, band count, band
// centroids, the slowest resonance (Floquet multiplier or Lyapunov exponent) and mirror/rotation data.
//
// The address radices (p1, ..., pk) of an orbit, its odometer's mixed radix, depend on the orbit's
// continuation history and are stored with it ("radices", added to version 1 sidecars; a sidecar written
// before them gets them once, the only change a sidecar ever sees).
// What else depends on neighbours is derived when drawn, from the stored labels alone:
//  - alignAddresses: the address n mod p is defined up to a cyclic shift. Along each
//    continuation chain the shift is chosen so that band j of an orbit sits where band j (mod p') of
//    the previous orbit was; after a period doubling the two halves of old band j get addresses j and
//    j + p'. The address is then the odometer coordinate of the cascade (research THEORY.md, sec. B;
//    Misiurewicz, Bull. Acad. Pol. Sci. 29, 1981, for the odometer at the accumulation point).
//  - attractorIdentity: orbits at one parameter value that are the same attractor (same rotation family,
//    mirror parity and position), joined along continuation chains, numbered; mirror twins paired.
#include <dynsyslab/core/Json.hpp>

#include <cstddef>
#include <filesystem>
#include <optional>
#include <string>
#include <vector>

namespace dynsyslab::core {

inline constexpr const char* kSweepOrbitLabelsSchema = "dynsyslab.sweep-orbit-labels/v1";

struct SweepOrbitLabel {
    std::size_t row{};
    double coordinate{};
    std::size_t period{}, bands{1};
    std::vector<double> centroids;     // bands x dimension
    double diameter{};
    std::string resonance;             // "floquet", "lyapunov", or empty when not computed
    double multiplierReal{}, multiplierImag{}, exponent{};
    double meanAngle{}, angleSpan{}, winding{}, mirrorDistance{-1};
    std::string error;                 // why the dynamics could not be computed
    // Odometer radices with product `bands` (addressRadices); empty for the trivial address (p = 1).
    std::vector<std::size_t> radices;
    bool hasRadices{};                 // false in a sidecar written before radices were stored
    long start{-1};                    // the sweep start (continuation chain) of the orbit; -1 for a run
};

struct SweepOrbitLabels {
    std::string source;                // the labelled archive, relative to the archive root
    std::size_t dimension{};
    std::vector<std::size_t> angles;
    double seconds{};                  // compute time of this sidecar
    std::vector<SweepOrbitLabel> orbits;
};

// The sidecar of an archive; `key` is its path relative to the archive root, plus "|<samples>" for a run.
[[nodiscard]] std::filesystem::path sweepLabelsPath(const std::filesystem::path& archiveRoot, const std::string& key);
// The Psi-clock marks of one problem (dynsyslab.sweep-clock/v1, `sweep clock`): {flips: [...], merges: [...], accumulation,
// problem, source}, in the first axis' coordinate. The Viewer stripes the intervals between successive marks and offers a log
// axis about the accumulation point, on diagrams of that problem only: at another damping the cascade lies elsewhere.
// The problem of a settings group's description: {system, parameters (the system's defaults filled in), frequency_hz}.
[[nodiscard]] json::Value sweepClockProblem(const json::Value& description);
[[nodiscard]] std::filesystem::path sweepClockPath(const std::filesystem::path& archiveRoot, const json::Value& problem);
// The one file a root had before clocks named their problem. It holds for a root whose sweeps are all of one problem.
[[nodiscard]] std::filesystem::path unnamedSweepClockPath(const std::filesystem::path& archiveRoot);
// Atomic; fails when the sidecar exists (labels are immutable like the chunks they describe).
void writeSweepLabels(const std::filesystem::path& path, const SweepOrbitLabels& labels);
[[nodiscard]] std::optional<SweepOrbitLabels> readSweepLabels(const std::filesystem::path& path);

// Rotation family and mirror parity. family: 0 oscillating, 1 rotating (parity = direction),
// 2 running (the angle wanders over whole turns without net rotation). parity: +1 / -1 for an
// attractor with a separate mirror twin (sign of the time-averaged angle), 0 for a symmetric one.
struct OrbitClass { int family{}; int parity{}; };
[[nodiscard]] OrbitClass classifyOrbit(const SweepOrbitLabel& label);

struct LabelledOrbit {
    std::string chain;                 // continuation chain (computing sweep and start); "" = none
    double coordinate{};
    std::size_t bands{1};
    const double* centroids{};         // bands x dimension
    double diameter{};
    OrbitClass kind;
    const std::vector<std::size_t>* radices{};   // stored radices, or null to derive them
};

// Address shift r per orbit: sample n of the orbit has address (n + r) mod bands.
[[nodiscard]] std::vector<std::size_t> alignAddresses(const std::vector<LabelledOrbit>& orbits, std::size_t dimension,
                                                      const std::vector<std::size_t>& angles);

// Mixed-radix (p-adic) address. An orbit of period (or band count) p is an odometer of radices
// (p1, ..., pk), p1 ... pk = p, one per renormalization: a period-doubling cascade is (2, 2, ...), the
// cascade of a period-3 window (3, 2, 2, ...), a period-3 window inside two-band chaos (2, 3). Its
// address n mod p has digits d1 = n mod p1, d2 = (n / p1) mod p2, ...: d1 is the piece of the first
// renormalization (Feigenbaum 1978; Collet & Eckmann 1980, for windows as renormalizations of other
// periods; Misiurewicz 1981 for the odometer at the accumulation point).
// Without history: the odd part of p first (the window's saddle-node period), then 2 for each doubling.
[[nodiscard]] std::vector<std::size_t> factorRadices(std::size_t p);
// From the previous orbit's radices to an orbit of period p: the same; a prefix (band merging, or a
// period halving); the previous radices extended by factorRadices(p / q) (a doubling appends 2, a window
// of period m inside q bands appends m); otherwise factorRadices(p).
[[nodiscard]] std::vector<std::size_t> continueRadices(const std::vector<std::size_t>& previous, std::size_t p);
// Radices of each orbit, along each chain in the order given (continuation order). A stored value is
// kept and continued from; an orbit whose rotation family differs from its predecessor's starts afresh.
[[nodiscard]] std::vector<std::vector<std::size_t>> addressRadices(const std::vector<LabelledOrbit>& orbits);
// The digits d1, d2, ... of an address (0 <= address < product of the radices).
[[nodiscard]] std::vector<std::size_t> addressDigits(std::size_t address, const std::vector<std::size_t>& radices);
// Adds radices and starts (one per orbit, in order) to a sidecar written without them, atomically. False
// when it already has them or does not exist; the other labels are kept as they are.
bool addSweepLabelRadices(const std::filesystem::path& path, const std::vector<std::vector<std::size_t>>& radices,
                          const std::vector<long>& starts);

struct AttractorIdentity {
    std::vector<std::size_t> component;   // per orbit, numbered in order of first parameter value
    std::vector<long> twin;               // per component: its mirror twin, -1 when none
    std::vector<std::size_t> size;        // orbits per component
};
// coordinateTolerance: orbits closer than this in the first axis count as one parameter value.
[[nodiscard]] AttractorIdentity attractorIdentity(const std::vector<LabelledOrbit>& orbits, std::size_t dimension,
                                                  const std::vector<std::size_t>& angles, double coordinateTolerance);

}  // namespace dynsyslab::core
