// The constants of a period-doubling cascade drawn over its bifurcation diagram: flips, band merges and the accumulation point
// as lines, and below them the intervals whose ratios tend to delta and to the merge ratio rho; the forks whose ratio tends to
// alpha. Only what has room is labelled, so the finer levels appear as one zooms in.
#include "dynsyslab_viewer/SweepFigure.hpp"
#include "CascadeConstants.hpp"
#include "SweepBoard.hpp"
#include "SweepPlot.hpp"
#include "dynsyslab_viewer/MathTextDrawing.hpp"
#include "dynsyslab_viewer/SweepLabels.hpp"

#include <algorithm>
#include <cwchar>
#include <utility>

namespace dsl {
namespace {
const Gdiplus::Color kFlip(230, 20, 92, 168), kMerge(230, 186, 84, 10), kLimit(240, 130, 20, 120), kFork(240, 16, 120, 90),
    kThreshold(230, 176, 24, 24), kBand(200, 96, 96, 104), kLocated(230, 90, 40, 150);
Gdiplus::Color colourOf(CascadeMark::Kind kind) {
    return kind == CascadeMark::Kind::flip ? kFlip : kind == CascadeMark::Kind::merge ? kMerge : kLimit;
}
}  // namespace

bool SweepPlot::hasConstants() const {
    return figure_ && (figure_->sweep().sweepCascade || !figure_->sweep().sweepMarks.empty());
}

void SweepPlot::drawConstants(Gdiplus::Graphics& g) const {
    if (!showConstants_ || !hasConstants() || !(view_.x1 > view_.x0)) return;
    const std::wstring symbol = sweepboard::utf16(sweepMathSymbol(xLabel_));
    const auto constants = cascadeConstants(figure_->sweep().sweepCascade.value_or(SweepFigure::SweepCascade{}), symbol);
    const float s = scale_, size = 12.5f * s;
    const auto px = [&](double parameter) { return plot_.X + float((shownX(parameter) - view_.x0) / (view_.x1 - view_.x0)) * plot_.Width; };
    const auto py = [&](double value) { return plot_.Y + float((view_.y1 - value) / (view_.y1 - view_.y0)) * plot_.Height; };
    const auto saved = g.Save();
    g.SetClip(plot_, Gdiplus::CombineModeIntersect);
    g.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
    const Gdiplus::SolidBrush paper(Gdiplus::Color(222, 255, 255, 255));
    const auto label = [&](const std::wstring& text, float x, float y, const Gdiplus::Color& colour, float room) {
        const auto measured = measureMathTextPixels(g, text, size);
        if (measured.Width + 4 * s > room) return false;
        const Gdiplus::RectF box(x - measured.Width / 2 - 3 * s, y - 9 * s, measured.Width + 6 * s, 18 * s);
        g.FillRectangle(&paper, box);
        drawMathTextPixels(g, text, box, size, RGB(colour.GetR(), colour.GetG(), colour.GetB()), Gdiplus::StringAlignmentCenter);
        return true;
    };
    const float bottom = plot_.GetBottom();
    // Rows from the bottom: the names of the marks, the gaps of flips and merges, then one row per merge ratio.
    const float nameRow = bottom - 13 * s, gapRow = bottom - 36 * s, firstRatioRow = bottom - 60 * s;

    for (const auto& mark : constants.marks) {
        const float x = px(mark.parameter);
        if (x < plot_.X || x > plot_.GetRight()) continue;
        const auto colour = colourOf(mark.kind);
        Gdiplus::Pen line(Gdiplus::Color(mark.kind == CascadeMark::Kind::accumulation ? 220 : 130, colour.GetR(), colour.GetG(), colour.GetB()),
                          (mark.kind == CascadeMark::Kind::accumulation ? 1.6f : 1.1f) * s);
        if (mark.kind == CascadeMark::Kind::merge) line.SetDashStyle(Gdiplus::DashStyleDash);
        g.DrawLine(&line, x, plot_.Y, x, bottom);
    }
    // Theory's marks, named along the top: dotted for the averaged bands, a full line for a threshold or a located value.
    float free = -1e9f;
    for (const auto& mark : figure_->sweep().sweepMarks) {
        const float x = px(mark.parameter);
        if (!(x >= plot_.X && x <= plot_.GetRight())) continue;
        const auto& colour = mark.located ? kLocated : mark.band ? kBand : kThreshold;
        Gdiplus::Pen line(colour, (mark.band ? 1.1f : 1.6f) * s);
        if (mark.band) line.SetDashStyle(Gdiplus::DashStyleDot);
        g.DrawLine(&line, x, plot_.Y, x, bottom);
        const auto name = mark.band ? sweepboard::utf16(mark.label) : symbol + L"_{" + sweepboard::utf16(mark.label) + L"}";
        const float half = measureMathTextPixels(g, name, size).Width / 2 + 4 * s;
        const float at = std::clamp(x, plot_.X + half, std::max(plot_.X + half, plot_.GetRight() - half));
        if (at - half < free) continue;
        free = at + half;
        label(name, at, plot_.Y + 12 * s, colour, 1e6f);
    }
    // Names: the accumulation point first, then from the coarsest mark inwards while there is room.
    std::vector<const CascadeMark*> order;
    for (const auto& mark : constants.marks) order.push_back(&mark);
    const double centre = figure_->sweep().sweepCascade ? figure_->sweep().sweepCascade->accumulation.value_or(0.0) : 0.0;
    std::sort(order.begin(), order.end(), [&](const auto* a, const auto* b) {
        const bool la = a->kind == CascadeMark::Kind::accumulation, lb = b->kind == CascadeMark::Kind::accumulation;
        return la != lb ? la : std::abs(a->parameter - centre) > std::abs(b->parameter - centre);
    });
    std::vector<std::pair<float, float>> taken;
    for (const auto* mark : order) {
        const float x = px(mark->parameter), half = measureMathTextPixels(g, mark->label, size).Width / 2 + 4 * s;
        if (x < plot_.X || x > plot_.GetRight()) continue;
        if (std::any_of(taken.begin(), taken.end(), [&](const auto& t) { return x - half < t.second && x + half > t.first; })) continue;
        taken.emplace_back(x - half, x + half);
        label(mark->label, x, nameRow, colourOf(mark->kind), 1e6f);
    }
    const auto bracket = [&](float a, float b, float y, const Gdiplus::Color& colour) {
        Gdiplus::Pen pen(colour, 1.4f * s);
        g.DrawLine(&pen, a, y, b, y);
        for (const float x : {a, b}) g.DrawLine(&pen, x, y - 4 * s, x, y + 4 * s);
    };
    int row = 0;
    for (const auto& b : constants.brackets) {
        const float a = px(b.from), z = px(b.to);
        if (z < plot_.X || a > plot_.GetRight() || z - a < 6 * s) continue;
        const float mid = (std::max(a, plot_.X) + std::min(z, plot_.GetRight())) / 2;
        if (b.kind == CascadeBracket::Kind::mergeRatio) {
            const float centreX = px(centre), y = firstRatioRow - 22 * s * float(row);
            if (z - a < 24 * s) continue;
            bracket(a, centreX, y, kFlip);
            bracket(centreX, z, y, kMerge);
            label(b.label, mid, y, kLimit, z - a);
            ++row;
        } else {
            bracket(a, z, gapRow, b.kind == CascadeBracket::Kind::flipGap ? kFlip : kMerge);
            if (!b.label.empty()) label(b.label, mid, gapRow, b.kind == CascadeBracket::Kind::flipGap ? kFlip : kMerge, z - a);
        }
    }
    if (!circleDomain())
        for (const auto& [fork, ratio] : constants.forks) {
            const float x = px(fork.parameter), a = py(fork.from), b = py(fork.to);
            if (x < plot_.X || x > plot_.GetRight() || std::abs(a - b) < 5 * s) continue;
            Gdiplus::Pen pen(kFork, 1.8f * s);
            g.DrawLine(&pen, x, a, x, b);
            for (const float y : {a, b}) g.DrawLine(&pen, x - 4 * s, y, x + 4 * s, y);
            if (!ratio.empty() && std::abs(a - b) > 20 * s)
                label(ratio, x - measureMathTextPixels(g, ratio, size).Width / 2 - 8 * s, (a + b) / 2, kFork, 1e6f);
        }
    g.Restore(saved);
}

// The measured sequences and their limits (delta_k, delta_k(m), rho_k, alpha_k), drawn in the bar above the plot rather than over the
// data: in columns of two lines when the room to the right allows it. Returns the bottom of what was drawn (y when nothing was).
float SweepPlot::drawConstantsSummary(Gdiplus::Graphics& g, float x, float y, float right) const {
    if (!showConstants_ || !hasConstants()) return y;
    const auto symbol = sweepboard::utf16(sweepMathSymbol(xLabel_));
    auto constants = cascadeConstants(figure_->sweep().sweepCascade.value_or(SweepFigure::SweepCascade{}), symbol);
    bool bands = false;
    for (const auto& mark : figure_->sweep().sweepMarks) {
        if (mark.band && std::exchange(bands, true)) continue;   // one line explains them all
        wchar_t value[32];
        std::swprintf(value, 32, L"%.5g", mark.parameter);
        constants.summary.push_back(mark.band ? L"j_{0,k}\\text{: " + sweepboard::utf16(mark.meaning) + L"}"
            : symbol + L"_{" + sweepboard::utf16(mark.label) + L"} = " + value + L"\\text{: " + sweepboard::utf16(mark.meaning) + L"}");
    }
    if (constants.summary.empty()) return y;
    const float s = scale_, size = 12.5f * s, line = 17 * s;
    float width = 0;
    for (const auto& text : constants.summary) width = std::max(width, measureMathTextPixels(g, text, size).Width);
    const std::size_t count = constants.summary.size();
    const std::size_t fit = static_cast<std::size_t>(std::max(1.0f, std::floor((right - x) / (width + 18 * s))));
    const std::size_t columns = std::min<std::size_t>(fit, (count + 1) / 2), rows = (count + columns - 1) / columns;
    for (std::size_t i = 0; i < count; ++i) {
        const float cx = x + float(i / rows) * (width + 18 * s), cy = y + float(i % rows) * line;
        drawMathTextPixels(g, constants.summary[i], {cx, cy, width + 2 * s, line}, size, RGB(34, 42, 54), Gdiplus::StringAlignmentNear);
    }
    return y + float(rows) * line;
}

}  // namespace dsl
