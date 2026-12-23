#pragma once
// The state only a sweep bifurcation figure carries (SweepPayload.hpp), kept out of Model.hpp so that adding a field here
// recompiles the sweep code and not every file that draws a plot (docs/BUILD_SPEED.md). A Figure owns one through
// Figure::sweep(); a figure that is not a sweep has none.
#include <dynsyslab/core/SweepColourData.hpp>

#include <cstddef>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace dsl {
struct SweepLodData;
struct SweepVolumeSource;

struct SweepFigure {
    // Sweep bifurcation figures (SweepPayload.hpp): the colour modes offered as radio buttons, each with
    // its category colours and legend (legend[i] = index of a category shown in the legend), the mode
    // shown first, and the Psi-clock marks (flips and merges) with their accumulation point for the
    // stripes and the log axis (both toggles start off unless set).
    // One colour mode (the core's contract, dynsyslab/core/SweepColourData.hpp): the Viewer only draws these.
    using SweepMode = dynsyslab::core::SweepColourMode;
    // Running chunk jobs of the shown sweeps (from their status files' workers[]): the parameter range
    // each computes (a green strip, red when `failed`), its worker and host (empty: this machine), and
    // a status such as "Publishing", "Attempt 2 of 3", or "remote stalled 3 min".
    // Per running sweep its progress and its whole planned range (a grey strip until it finishes).
    struct SweepJob {
        std::string sweepId, worker, host, status;
        double x0{}, x1{}, fraction{}, eta{-1};
        bool alive{}, failed{};
    };
    struct SweepEta {
        double seconds{};
        std::size_t active{}, estimated{};
    };
    SweepEta sweepPageEta, sweepSystemEta;
    struct SweepRun {
        std::string label, status;
        double fraction{}, eta{-1}, x0{}, x1{};
        std::size_t chunks{}, workers{};
        std::string sweepId;
        std::vector<std::pair<double, double>> published;
        int priority{};
    };
    std::vector<SweepJob> sweepJobs;
    std::vector<SweepRun> sweepRuns;
    std::string sweepQueueDatabase;
    bool sweepRunsOpen = false;   // the job board starts expanded
    std::vector<SweepMode> sweepModes;
    std::size_t sweepMode = 0;
    std::vector<double> sweepClock;
    std::optional<double> sweepAccumulation;
    bool sweepStripes = false, sweepLogAxis = false;
    // The located cascade behind the clock: flips ascend to the accumulation point and merges descend to it (both from level 1),
    // level 0 is the symmetric start (symmetry breaking and the crisis of the twins), and a fork is the opening between the two
    // branches nearest the fold where the orbit is superstable. Drawn when `sweepConstants` is on.
    struct SweepCascade {
        struct Fork { double parameter{}, from{}, to{}; };
        std::vector<double> flips, merges;
        std::optional<double> accumulation, zeroFlip, zeroMerge;
        std::vector<Fork> forks;
    };
    std::optional<SweepCascade> sweepCascade;
    // What theory says of the swept parameter (core/BifurcationMarks.hpp), in the diagram's coordinate; drawn with the constants.
    struct SweepMark { double parameter{}; std::string label, meaning; bool band{}, located{}; };
    std::vector<SweepMark> sweepMarks;
    // The parameter cannot be shown below this: the sign of a sinusoidal drive is a shift of time by half a period.
    std::optional<double> sweepParameterFloor;
    // The first frame of a sweep (stored overview, curves, constants) comes before its colour labels: the other colour modes
    // are shown, greyed, until the full load brings them (and the colour cache makes that a matter of seconds).
    bool sweepColoursPending = false;
    bool sweepConstants = false;
    std::string sweepRefinementSource;
    std::optional<double> sweepRefinementSlice;
    double sweepWrapPeriod{};
    struct SweepCurves {
        std::string label;
        struct Series {
            std::vector<double> x, y, spectralRadius;
            std::size_t period{};
            bool reflectedCritical = false;  // K-curves from the second critical point of the odd sine map
        };
        std::vector<Series> series;
    };
    std::shared_ptr<const SweepCurves> sweepCurves;
    // The largest Lyapunov exponent per drive period of every labelled orbit, sorted by parameter (the lower pane of the diagram;
    // docs/architecture/SWEEP_LYAPUNOV.md). `missing` orbits have no label yet and wait for the back-fill.
    struct SweepLyapunov {
        std::vector<double> x;
        std::vector<float> y;
        std::size_t missing = 0, total = 0;
    };
    std::shared_ptr<const SweepLyapunov> sweepLyapunov;
    bool showSweepCurves = false;
    // Immutable, disk-backed display hierarchy. Shared across live payloads; sample arrays in traces
    // remain available for small plots and explicit exports, never duplicated for large live sweeps.
    std::shared_ptr<const SweepLodData> sweepData;
    std::shared_ptr<const SweepVolumeSource> sweepVolumeSource;
};

}  // namespace dsl
