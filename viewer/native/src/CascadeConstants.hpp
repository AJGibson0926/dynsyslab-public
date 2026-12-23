#pragma once
// The universal numbers of a period-doubling cascade read off its located flips and band merges, and where to draw them in a
// bifurcation diagram: which interval is compared with which, and the ratio. Pure geometry in the parameter; no drawing.
#include "dynsyslab_viewer/SweepFigure.hpp"
#include "dynsyslab_viewer/Model.hpp"

#include <string>
#include <vector>

namespace dsl {

// The limits of the three ratios (Feigenbaum 1978, J. Stat. Phys. 19:25; merges: the Misiurewicz points of the fixed point,
// docs/architecture/MAP_RENORMALIZATION.md).
inline constexpr double kFeigenbaumDelta = 4.669201609, kFeigenbaumAlpha = -2.502907875, kMergeRatio = 0.8769428;

struct CascadeBracket {
    enum class Kind { flipGap, mergeGap, mergeRatio };
    Kind kind{};
    double from{}, to{};       // the parameter interval
    double ratio{};            // flipGap, mergeGap: the neighbouring larger interval divided by this one; 0 without one
    std::wstring label;        // math text
};

struct CascadeMark {
    enum class Kind { flip, merge, accumulation };
    Kind kind{};
    double parameter{};
    std::wstring label;        // gamma_k, m_k, gamma_infinity in the diagram's parameter symbol
};

struct CascadeConstants {
    std::vector<CascadeMark> marks;          // ascending
    std::vector<CascadeBracket> brackets;    // row by row, coarse to fine
    std::vector<std::pair<SweepFigure::SweepCascade::Fork, std::wstring>> forks;   // with the ratio to the fork before
    std::vector<std::wstring> summary;       // one line per constant: the measured sequence and its limit
};

[[nodiscard]] CascadeConstants cascadeConstants(const SweepFigure::SweepCascade& cascade, const std::wstring& symbol);

}  // namespace dsl
