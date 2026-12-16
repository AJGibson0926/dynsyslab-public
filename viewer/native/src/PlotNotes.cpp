#include "PlotNotes.hpp"
#include "dynsyslab_viewer/MathTextDrawing.hpp"
#include "dynsyslab_viewer/MathText.hpp"
#include <algorithm>
#include <vector>
namespace dsl {
void drawPlotNotes(Gdiplus::Graphics& graphics, const Figure& figure, const Gdiplus::RectF& plot, const theme::Fonts& fonts) {
    if (figure.notes.empty() || !figure.showNotes) return;
    const float scale = scientificTextScale(fonts.body), pad = 5 * scale, gap = 2 * scale;
    std::vector<std::wstring> lines;
    float width = 0, height = 0;
    for (const auto& note : figure.notes) {
        lines.push_back(wide(scientificMathLabel(note)));
        const auto size = measureMathText(graphics, lines.back(), fonts.caption);
        width = std::max(width, size.Width); height += size.Height + gap;
    }
    width = std::min(width + 2 * pad, plot.Width - 2 * pad);
    const bool below = spectrumPanel(figure);
    const float tall = height - gap + 2 * pad;
    const Gdiplus::RectF box(plot.X + pad, below ? plot.GetBottom() - pad - tall : plot.Y + pad, width, tall);
    Gdiplus::SolidBrush fill(Gdiplus::Color(218, 255, 255, 255));
    graphics.FillRectangle(&fill, box);
    if (below) { const Gdiplus::Pen edge(theme::color(theme::plotMuted), 0.8f); graphics.DrawRectangle(&edge, box); }
    float y = box.Y + pad;
    for (const auto& line : lines) {
        const auto size = measureMathText(graphics, line, fonts.caption);
        drawMathText(graphics, line, {box.X + pad, y, box.Width - 2 * pad, size.Height + 1}, fonts.caption, theme::plotText);
        y += size.Height + gap;
    }
}
}  // namespace dsl
