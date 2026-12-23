#pragma once
// The connected components of a bifurcation diagram, and the pieces of them that can be told apart at a zoom.
//
// The diagram holds, at each parameter value, the section ordinates of runs from several starts. Runs at one value that visit the
// same points are one attractor: a node. An attractor is joined to its nearest one at the next value that has a match, and at the
// value before, so a branch goes on through a flip, a fork or a crisis and across values where no run landed on it. Attractors
// that merely coexist stay apart even where their ordinates overlap: points are compared as pairs of consecutive ordinates, a
// delay reconstruction of the state (Takens 1981, Detecting strange attractors in turbulence, Lecture Notes in Mathematics 898,
// 366-381). The tolerances are resources/settings/attractor-graph.json.
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <vector>

namespace dynsyslab::core {

struct AttractorGraphOptions {
    double wrap{};             // period of the ordinate, 0: none
    double range{1};           // of the ordinate, when it has no period
    std::size_t samples{};     // consecutive ordinates of a run that are compared, its last ones
    std::size_t points{};      // of them, how many each node keeps
    double nearPeriodic{};     // as fractions of the range: how far the attractors of neighbouring values may be apart,
    double nearChaotic{};      // and with an irregular one among them, whose points lie less densely
    double samePeriodic{};     // and two runs of one attractor
    double gap{};              // fraction of the parameter range a branch may be missing
    std::size_t longestPeriod{};
    static AttractorGraphOptions defaults();
};

struct AttractorGraph {
    struct Node {
        double parameter{};
        std::uint32_t period{};          // 0: none up to the longest
        std::vector<float> points;       // section ordinates, one period or the last ones
    };
    std::vector<Node> nodes;             // by parameter
    std::vector<std::array<std::uint32_t, 2>> links;
    std::vector<std::uint32_t> component;   // of each node: the least node of it
    std::vector<std::uint32_t> runNode;     // of each run; kNone for one that was not usable
    static constexpr std::uint32_t kNone = 0xffffffffu;
};

// `parameters` rises. `read(run, count, out)` writes up to `count` last ordinates of a run in time order (fewer: too short; it may
// be called from several threads). Empty when `cancelled`.
[[nodiscard]] AttractorGraph attractorGraph(const std::vector<double>& parameters,
    const std::function<void(std::size_t run, std::size_t count, std::vector<double>& out)>& read, const AttractorGraphOptions& options,
    const std::function<bool()>& cancelled = {}, std::size_t threads = 1);

// A period-doubling cascade seen in the diagram, in either direction of the parameter. A family of maps can cross the stable manifold
// of the one doubling fixed point many times, once for each cascade: in every periodic window, and wherever doublings are undone again
// (Dawson, Grebogi, Yorke, Kan & Kocak 1992, Antimonotonicity, Phys. Lett. A 162, 249-254). Its accumulation point is extrapolated
// from the last two flips with Feigenbaum's ratio.
struct DiagramCascade {
    double accumulation{}, uncertainty{};
    std::uint32_t period{};              // before the first flip
    std::vector<double> flips;           // at least three
    std::uint32_t node{};                // of the attractor just past the last flip
    // The partial order: a cascade is below another when it lies in a window of the chaos that the other opens. Tier 1 is below none;
    // cascades of the same tier are not comparable.
    std::uint32_t tier{1};
    std::size_t parent{kNone};           // in the list returned
    static constexpr std::size_t kNone = std::size_t(-1);
    [[nodiscard]] double extent() const { return flips.front() < accumulation ? accumulation - flips.front() : flips.front() - accumulation; }
};
[[nodiscard]] std::vector<DiagramCascade> diagramCascades(const AttractorGraph& graph);   // the widest first

// How the diagram is drawn now.
struct PieceView {
    std::function<double(double parameter)> pixel;   // along the parameter's axis
    double pixelsPerOrdinate{};
    double leastExtent{};    // pixels along the axis below which a piece is part of what is beside it
    double strandGap{};      // pixels between two strands that can be told apart
    double strandWidth{};    // pixels up to which a strand is a line and not a region
    static PieceView defaults();
};

// The piece each node belongs to (its least node), as the diagram looks at this zoom: a stretch of one component over which the
// same number of lines is seen, or an unbroken region. Lines too close to be told apart are a region, and a window or a branch
// too short to be seen belongs to its surroundings; zoomed in, it is a piece of its own.
[[nodiscard]] std::vector<std::uint32_t> visiblePieces(const AttractorGraph& graph, const PieceView& view, double wrap);

}  // namespace dynsyslab::core
