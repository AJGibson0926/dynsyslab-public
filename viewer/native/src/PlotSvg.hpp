#pragma once
// Vector (SVG) and self-contained interactive HTML export of Viewer payload pages.
#include "dynsyslab_viewer/Model.hpp"

#include <cstddef>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace dsl {

// A trace in the figure's drawing plane: (x, y), or (x, y, z) projected orthographically at the
// figure's camera (azimuth, elevation; default 42 and 24 degrees) for three-state views.
struct Projected { std::vector<double> x, y; };
[[nodiscard]] Projected projectedTrace(const Figure& figure, const Trace& trace);
// A math-text plot label (_{sub}, ^{sup}, \frac{a}{b}, Greek names) as plain Unicode text.
[[nodiscard]] std::string plainLabel(const std::string& text);
// Figures on a dashboard page (all figures when the payload has no pages; a krom's eigenvalue plot is
// on every page), and the page count.
[[nodiscard]] std::vector<std::size_t> pageFigures(const Payload& payload, int page);
[[nodiscard]] int pageCount(const Payload& payload);
// One figure of the payload, and fixed axis ranges for every panel (a missing one is fitted).
struct PlotExportOptions {
    std::optional<std::size_t> figure;
    std::optional<std::pair<double, double>> xRange, yRange;
};
// One figure drawn into the rectangle (SVG fragment, no <svg> root); textScale multiplies every font.
[[nodiscard]] std::string figureSvgBody(const Figure& figure, double left, double top, double width, double height,
                                        double textScale = 1.0, const PlotExportOptions& options = {});
// A page as a standalone SVG document, figures tiled payload.columns per row. Throws for a missing page.
[[nodiscard]] std::string payloadSvg(const Payload& payload, int page, int width, int height,
                                     const PlotExportOptions& options = {});
// Every page of the payload in one self-contained HTML file: the traces as JSON and a small
// script that draws them on a canvas with hover readout, wheel zoom, drag pan, double-click reset
// and page tabs (PlotHtml.cpp). Opens offline in any browser.
[[nodiscard]] std::string payloadHtml(const Payload& payload, const std::string& title,
                                      const PlotExportOptions& options = {});

}  // namespace dsl
