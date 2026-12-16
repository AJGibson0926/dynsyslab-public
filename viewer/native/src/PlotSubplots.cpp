#include "PlotSubplots.hpp"

#include "PlotFigureDrawing.hpp"
#include "PlotLegend.hpp"
#include "dynsyslab_viewer/MathText.hpp"
#include "dynsyslab_viewer/MathTextDrawing.hpp"
#include "dynsyslab_viewer/PanelWorkspace.hpp"

#include <algorithm>

namespace dsl {

std::vector<std::vector<std::size_t>> panelCells(const std::vector<std::pair<std::size_t, const Figure*>>& figures) {
    std::vector<std::vector<std::size_t>> cells;
    for (std::size_t k = 0; k < figures.size(); ++k) {
        const auto& own = figures[k].second->subplots;
        const auto same = [&](const auto& cell) {
            const auto& other = figures[cell.front()].second->subplots;
            return own && other && other->whole == own->whole;
        };
        if (const auto found = std::find_if(cells.begin(), cells.end(), same); found != cells.end()) found->push_back(k);
        else cells.push_back({k});
    }
    return cells;
}

std::vector<Gdiplus::RectF> drawSubplotCard(Gdiplus::Graphics& graphics, const std::vector<const Figure*>& subplots,
    const Gdiplus::RectF& card, const theme::Fonts& fonts) {
    // Every curve named once: what one subplot leaves out, another may show.
    Figure legend;
    legend.kind = "curves";
    legend.legendPlacement = "bottom";
    for (const auto* figure : subplots) for (const auto& trace : figure->traces) {
        if (trace.label.empty() || trace.x.empty()) continue;
        if (std::any_of(legend.traces.begin(), legend.traces.end(), [&](const Trace& t) { return t.label == trace.label; })) continue;
        Trace sample = trace;
        sample.x = {0};
        sample.y = {0};
        sample.colorValues.clear();
        legend.traces.push_back(std::move(sample));
    }
    const auto state = graphics.Save();
    Gdiplus::SolidBrush paper(theme::color(theme::plotBackground));
    Gdiplus::Pen edge(theme::color(theme::plotBorder), 1.0f);
    graphics.FillRectangle(&paper, card);
    graphics.DrawRectangle(&edge, card);
    float top = card.Y + 6, bottom = card.GetBottom() - 4;
    if (const auto& title = subplots.front()->subplots->title; !title.empty()) {
        const auto text = wide(scientificMathLabel(title));
        const float height = measureMathText(graphics, text, fonts.heading).Height;
        drawMathText(graphics, text, {card.X + 14, top, card.Width - 28, height + 4}, fonts.heading, theme::plotText, Gdiplus::StringAlignmentCenter);
        top += height + 4;
    }
    if (!legend.traces.empty()) {
        const float height = plotTopLegendHeight(graphics, legend, card.Width - 28, fonts);
        bottom -= height + 4;
        drawPlotTopLegend(graphics, legend, {card.X + 14, bottom, card.Width - 28, height}, fonts);
    }
    graphics.Restore(state);
    const float width = card.Width - 4, height = std::max(1.0f, bottom - top);
    const int count = int(subplots.size());
    const int columns = std::clamp(adaptivePanelColumns(subplots.size(), int(width), int(height)), 1, count), rows = (count + columns - 1) / columns;
    std::vector<Gdiplus::RectF> out;
    for (int k = 0; k < count; ++k) {
        const int row = k / columns, inRow = row == rows - 1 ? count - row * columns : columns;   // a short last row fills the width
        const float w = width / float(inRow);
        out.push_back({card.X + 2 + w * float(k % columns), top + height / float(rows) * float(row), w, height / float(rows)});
    }
    return out;
}

}  // namespace dsl
