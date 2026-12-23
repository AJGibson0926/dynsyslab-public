#include "CascadeConstants.hpp"
#include "dynsyslab_viewer/SweepFigure.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace dsl {
namespace {
std::wstring number(double value, int digits) {
    wchar_t text[48];
    std::swprintf(text, 48, L"%.*f", digits, value);
    return text;
}
std::wstring indexed(const std::wstring& symbol, std::size_t k) { return symbol + L"_{" + std::to_wstring(k) + L"}"; }
// "4.50, 4.67, 4.664 -> limit", at most the last four.
std::wstring sequence(const std::wstring& name, const std::vector<double>& values, int digits, double limit, int limitDigits) {
    std::wstring line = name + L" = ";
    const std::size_t first = values.size() > 4 ? values.size() - 4 : 0;
    if (first) line += L"\\ldots, ";
    for (std::size_t i = first; i < values.size(); ++i) line += (i > first ? L", " : L"") + number(values[i], digits);
    return line + L" \\to " + number(limit, limitDigits);
}
}  // namespace

CascadeConstants cascadeConstants(const SweepFigure::SweepCascade& cascade, const std::wstring& symbol) {
    CascadeConstants out;
    // flips ascend towards the accumulation, merges descend to it; index 0 is the symmetric start of the cascade when known.
    std::vector<std::pair<std::size_t, double>> flips, merges;
    if (cascade.zeroFlip) flips.emplace_back(0, *cascade.zeroFlip);
    for (std::size_t k = 0; k < cascade.flips.size(); ++k) flips.emplace_back(k + 1, cascade.flips[k]);
    if (cascade.zeroMerge) merges.emplace_back(0, *cascade.zeroMerge);
    for (std::size_t k = 0; k < cascade.merges.size(); ++k) merges.emplace_back(k + 1, cascade.merges[k]);

    for (const auto& [k, value] : flips) out.marks.push_back({CascadeMark::Kind::flip, value, indexed(symbol, k)});
    for (const auto& [k, value] : merges) out.marks.push_back({CascadeMark::Kind::merge, value, indexed(L"m", k)});
    if (cascade.accumulation) out.marks.push_back({CascadeMark::Kind::accumulation, *cascade.accumulation, symbol + L"_{\\infty}"});
    std::sort(out.marks.begin(), out.marks.end(), [](const auto& a, const auto& b) { return a.parameter < b.parameter; });

    const auto gaps = [&](const auto& list, CascadeBracket::Kind kind) {
        std::vector<double> ratios;
        for (std::size_t i = 0; i + 1 < list.size(); ++i) {
            CascadeBracket b{kind, std::min(list[i].second, list[i + 1].second), std::max(list[i].second, list[i + 1].second), 0, {}};
            if (i > 0) {
                b.ratio = (list[i].second - list[i - 1].second) / (list[i + 1].second - list[i].second);
                b.label = L"\\div " + number(b.ratio, 3);
                ratios.push_back(b.ratio);
            }
            out.brackets.push_back(std::move(b));
        }
        return ratios;
    };
    const auto flipRatios = gaps(flips, CascadeBracket::Kind::flipGap);
    if (!flipRatios.empty()) out.summary.push_back(sequence(L"\\delta_{k}", flipRatios, 3, kFeigenbaumDelta, 4));
    const auto mergeRatios = gaps(merges, CascadeBracket::Kind::mergeGap);
    if (!mergeRatios.empty()) out.summary.push_back(sequence(L"\\delta_{k}(m)", mergeRatios, 3, kFeigenbaumDelta, 4));

    if (cascade.accumulation) {
        std::vector<double> rhos;
        for (const auto& [k, merge] : merges) {
            const auto next = std::find_if(flips.begin(), flips.end(), [k = k](const auto& f) { return f.first == k + 1; });
            if (next == flips.end()) continue;
            const double rho = (merge - *cascade.accumulation) / (*cascade.accumulation - next->second);
            rhos.push_back(rho);
            out.brackets.push_back({CascadeBracket::Kind::mergeRatio, next->second, merge, rho,
                                    L"\\rho_{" + std::to_wstring(k) + L"} = " + number(rho, 4)});
        }
        if (!rhos.empty()) out.summary.push_back(sequence(L"\\rho_{k}", rhos, 4, kMergeRatio, 4));
    }
    std::vector<double> alphas;
    for (std::size_t i = 0; i < cascade.forks.size(); ++i) {
        std::wstring label;
        if (i > 0 && cascade.forks[i].to != cascade.forks[i].from) {
            const double alpha = (cascade.forks[i - 1].to - cascade.forks[i - 1].from) / (cascade.forks[i].to - cascade.forks[i].from);
            alphas.push_back(alpha);
            label = L"\\div (" + number(alpha, 3) + L")";
        }
        out.forks.emplace_back(cascade.forks[i], std::move(label));
    }
    if (!alphas.empty()) out.summary.push_back(sequence(L"\\alpha_{k}", alphas, 3, kFeigenbaumAlpha, 4));
    return out;
}

}  // namespace dsl
