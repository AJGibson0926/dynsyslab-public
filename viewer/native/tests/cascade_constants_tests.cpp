// The ratios drawn over a bifurcation diagram, from an exactly geometric cascade and from the pendulum's.
#include "dynsyslab_viewer/SweepFigure.hpp"
#include "CascadeConstants.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace { void require(bool condition, const char* message) { if (!condition) throw std::runtime_error(message); } }

int main() {
    using Kind = dsl::CascadeBracket::Kind;
    try {
        dsl::SweepFigure::SweepCascade exact;
        exact.accumulation = 1.0;
        for (int k = 1; k <= 5; ++k) exact.flips.push_back(1.0 - std::pow(dsl::kFeigenbaumDelta, -k));
        for (int k = 1; k <= 4; ++k) exact.merges.push_back(1.0 + dsl::kMergeRatio * std::pow(dsl::kFeigenbaumDelta, -(k + 1)));
        for (int k = 0; k < 3; ++k) exact.forks.push_back({0.5, 0.0, std::pow(dsl::kFeigenbaumAlpha, -k)});
        const auto drawn = dsl::cascadeConstants(exact, L"\\gamma");
        int ratios = 0, merges = 0;
        for (const auto& b : drawn.brackets) {
            require(b.from < b.to, "an interval has a length");
            if (b.kind == Kind::mergeRatio) { ++merges; require(std::abs(b.ratio - dsl::kMergeRatio) < 1e-9, "the merge ratio"); }
            else if (b.ratio != 0) { ++ratios; require(std::abs(b.ratio - dsl::kFeigenbaumDelta) < 1e-8, "the ratio of the gaps"); }
        }
        require(ratios == 3 + 2 && merges == 4, "a ratio for each pair of gaps and each merge");
        require(drawn.summary.size() == 4 && drawn.forks[0].second.empty() && drawn.forks[2].second == L"\\div (-2.503)", "the forks shrink by alpha");
        require(drawn.marks.size() == 10 && drawn.marks[5].kind == dsl::CascadeMark::Kind::accumulation, "marks ascend through the limit");

        dsl::SweepFigure::SweepCascade pendulum;   // docs/reports/koopman-renormalization-2026-12
        pendulum.flips = {1.06637286245521, 1.07931390590372, 1.08208438429422, 1.08267835274040, 1.08280559115502};
        pendulum.merges = {1.0859472189742, 1.0835033054022};
        pendulum.accumulation = 1.08284027060011373;
        pendulum.zeroFlip = 1.0043194774;
        pendulum.zeroMerge = 1.0968535226;
        const auto measured = dsl::cascadeConstants(pendulum, L"\\gamma");
        for (const auto& b : measured.brackets)
            if (b.kind == Kind::mergeRatio) {
                if (b.label.find(L"_{0}") != std::wstring::npos) require(std::abs(b.ratio - 0.85097) < 1e-4, "level zero");
                if (b.label.find(L"_{1}") != std::wstring::npos) require(std::abs(b.ratio - 0.881063) < 1e-6, "level one");
            }
        require(dsl::cascadeConstants({}, L"a").marks.empty(), "nothing located, nothing drawn");
        std::cout << "Cascade constants verified\n";
        return 0;
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
}
