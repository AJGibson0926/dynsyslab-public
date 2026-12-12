#pragma once
// What the SVG and HTML exports share: axis limits, trace and heat-map colours, and colour bars.
#include "PlotSvg.hpp"

#include <dynsyslab/core/Json.hpp>

#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace dsl {

// Home view of a figure: the abscissa, and the ordinate on the figure's value scale. The options'
// ranges are exact; otherwise the ordinate is fitted to the samples inside the abscissa (or is the
// figure's shared one). Throws when a range cannot be shown.
struct ExportLimits { double x0 = 0, x1 = 1, y0 = 0, y1 = 1; };
[[nodiscard]] ExportLimits exportLimits(const Figure& figure, const PlotExportOptions& options = {});
// The options' single figure as a payload of its own (the payload itself when none is selected).
[[nodiscard]] Payload exportSelection(const Payload& payload, const PlotExportOptions& options,
    int width = 1600, int height = 1000);

// A trace's colour: its own, or the palette's by its place in the figure (curve and legend alike).
[[nodiscard]] std::string exportColor(const Trace& trace, std::size_t index);

// A heat map's cells: boundaries on both axes and one colour per cell, row by row (empty: no value).
struct ExportHeatmap { std::vector<double> xEdges, yEdges; std::vector<std::string> colors; };
[[nodiscard]] std::optional<ExportHeatmap> exportHeatmap(const Figure& figure, const Trace& trace);

// The colour bar of a figure's first heat map: colours and labelled fractions from bottom to top.
struct ExportColorbar {
    std::vector<std::string> colors;
    std::vector<std::pair<double, std::string>> ticks;
    std::string label;
};
[[nodiscard]] std::optional<ExportColorbar> exportColorbar(const Figure& figure);

}  // namespace dsl
