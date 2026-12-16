// Heat maps at their own coordinates with a colour bar (canvas, SVG, HTML), the krom eigenvalue panel
// and page/figure/range/text options of the exports, legend colours, unit switching, stored payload
// fields, the per-redraw analysis scope, and the generic array view.
#include "../src/ArchiveArraysPayload.hpp"
#include "../src/DocumentPayload.hpp"
#include "../src/PlotColorbar.hpp"
#include "../src/PlotExportData.hpp"
#include "../src/PlotHeatmap.hpp"
#include "dynsyslab_viewer/PlotPresentation.hpp"
#include "dynsyslab_viewer/ViewerSession.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace {
namespace core = dynsyslab::core;
void require(bool ok, const char* why) { if (!ok) throw std::runtime_error(why); }
bool has(const std::string& text, const std::string& part) { return text.find(part) != std::string::npos; }
std::size_t count(const std::string& text, const std::string& part) {
    std::size_t n = 0;
    for (auto at = text.find(part); at != std::string::npos; at = text.find(part, at + part.size())) ++n;
    return n;
}
bool close(double a, double b) { return std::abs(a - b) < 1e-9 * std::max({1.0, std::abs(a), std::abs(b)}); }
bool refused(const dsl::Payload& payload, const dsl::PlotExportOptions& options, int page = 0) {
    try { (void)dsl::payloadSvg(payload, page, 800, 600, options); } catch (const std::exception&) { return true; }
    return false;
}

// An eigenvalue plot: a 2 x 3 pseudospectrum lattice near mu = 1 under the unit circle and two modes.
dsl::Figure spectrum() {
    dsl::Figure figure{"krom_spectrum", "KROM eigenvalues", "Re(\\mu)", "Im(\\mu)", true};
    figure.dashboardPage = -2; figure.colorLabel = "log10 min residual";
    dsl::Trace heat; heat.heatmap = true; heat.encoding = "scalar"; heat.label = "pseudospectrum";
    heat.x = {0.8, 1.0, 1.2}; heat.y = {-0.1, 0.1}; heat.zShape = {2, 3}; heat.z = {-1, -2, -3, -4, -5, -6};
    dsl::Trace circle; circle.label = "unit circle"; circle.color = "#777777";
    for (int k = 0; k <= 90; ++k) { circle.x.push_back(std::cos(k * 0.0698)); circle.y.push_back(std::sin(k * 0.0698)); }
    dsl::Trace kept; kept.label = "\\psi_{0}"; kept.marker = kept.selected = true; kept.selectionId = 0; kept.x = {0.9}; kept.y = {0.1};
    dsl::Trace other = kept; other.label = "\\psi_{1}"; other.selected = false; other.selectionId = 1; other.y = {-0.1};
    figure.traces = {heat, circle, kept, other};
    return figure;
}

void heatmapCoordinates() {
    require(dsl::heatmapEdges({0.8, 1.0, 1.2}, 3) == std::vector<double>({0.8 - 0.5 * (1.0 - 0.8), 0.5 * (0.8 + 1.0), 0.5 * (1.0 + 1.2), 1.2 + 0.5 * (1.2 - 1.0)}),
            "cell boundaries lie midway between samples");
    require(dsl::heatmapEdges({}, 2) == std::vector<double>({-0.5, 0.5, 1.5}), "without coordinates cells are indices");
    const auto figure = spectrum();
    const auto limits = dsl::automaticAxisLimits(figure);
    require(limits.xMin < -1 && limits.xMax > 1.3 && limits.yMax > 1, "the axes hold the circle and the lattice");
    const auto bar = dsl::plotColorbar(figure);
    require(bar && bar->kind == dsl::PlotColorbar::Kind::scalar && bar->low == -6 && bar->high == -1
            && bar->label == "log10 min residual", "the canvas draws the pseudospectrum's colour bar");
    ULONG_PTR token{}; Gdiplus::GdiplusStartupInput input;
    Gdiplus::GdiplusStartup(&token, &input, nullptr);
    {
        Gdiplus::Bitmap bitmap(200, 200, PixelFormat32bppARGB); Gdiplus::Graphics graphics(&bitmap);
        graphics.Clear(Gdiplus::Color(255, 255, 255, 255));
        const dsl::PlotTransform view{0, 0, 200, 200, -2, 2, -2, 2};  // 50 px per unit
        dsl::drawHeatmapCells(graphics, figure.traces[0], view);
        const auto white = [&](int x, int y) { Gdiplus::Color c; bitmap.GetPixel(x, y, &c); return c.GetValue() == 0xFFFFFFFF; };
        require(!white(150, 96) && !white(142, 104) && white(50, 100) && white(150, 60) && white(150, 130),
                "the canvas draws the lattice at its own coordinates");
    }
    Gdiplus::GdiplusShutdown(token);
    const auto cells = dsl::exportHeatmap(figure, figure.traces[0]);
    require(cells && close(cells->xEdges.front(), 0.7) && close(cells->xEdges.back(), 1.3) && cells->colors.size() == 6,
            "exports use the same cells");
    // A 2 x 5 matrix: both axes cover every cell.
    dsl::Figure matrix{"pca_components", "components", "feature", "mode", false};
    dsl::Trace values; values.heatmap = true; values.zShape = {2, 5}; values.x = {0, 1, 2, 3, 4}; values.y = {0, 1};
    values.z = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9}; matrix.traces = {values};
    const auto home = dsl::exportLimits(matrix);
    require(home.x0 == -0.5 && home.x1 == 4.5 && home.y0 == -0.5 && home.y1 == 1.5, "a non-square matrix has both its axes");
    dsl::Payload payload{"m", "data_overview", "m", 1}; payload.figures = {matrix};
    const auto svg = dsl::payloadSvg(payload, 0, 800, 600);
    const auto html = dsl::payloadHtml(payload, "m");
    require(has(svg, "class=\"colorbar\"") && has(html, "\"bar\"") && has(html, "\"home\":[-0.5,4.5,-0.5,1.5]"),
            "both exports draw a colour bar on the matrix axes");
}

dsl::Payload krom() {
    dsl::Payload payload{"k", "krom_dashboard", "k", 2};
    payload.layout = "krom";
    dsl::Figure history{"krom_time", "Re", "t", "Re", false}; history.dashboardPage = 0;
    dsl::Trace curve; curve.x = {0, 1, 2}; curve.y = {0, 1, 0}; history.traces = {curve};
    payload.figures = {spectrum(), history};
    return payload;
}

void kromExports() {
    const auto payload = krom();
    const auto svg = dsl::payloadSvg(payload, 0, 1200, 600);
    const auto html = dsl::payloadHtml(payload, "k");
    require(has(svg, "KROM eigenvalues") && has(html, "KROM eigenvalues"), "the eigenvalue panel is on the page");
    auto spectrumFigure = payload.figures[0];
    require(dsl::legendTraces(spectrumFigure).empty(), "the window names modes beside their points");
    require(dsl::legendTraces(spectrumFigure, false) == std::vector<std::size_t>{2} && has(html, "\"named\":[2]"), "an exported page names the selected modes in its legend");
    spectrumFigure.traces[3].role = "parent";
    require(dsl::legendTraces(spectrumFigure) == std::vector<std::size_t>{3}, "a parent's eigenvalues can be named");
    require(has(svg, "class=\"colorbar\""), "with the pseudospectrum's colour bar");
}

void exportOptions() {
    dsl::Payload payload{"m", "time", "m", 1};
    dsl::Figure figure{"time", "first", "t", "y", false}; figure.valueScale = "linear";
    dsl::Trace unnamed, named;
    for (int i = 0; i <= 10; ++i) { unnamed.x.push_back(i); unnamed.y.push_back(i); named.x.push_back(i); named.y.push_back(10 - i); }
    named.label = "named"; figure.traces = {unnamed, named};
    auto second = figure; second.title = "second";
    payload.figures = {figure, second};
    dsl::PlotExportOptions options;
    options.xRange = std::make_pair(2.0, 4.0);
    auto limits = dsl::exportLimits(figure, options);
    require(limits.x0 == 2 && limits.x1 == 4 && limits.y0 < 2 && limits.y0 > 1.5 && limits.y1 > 8 && limits.y1 < 8.5,
            "the ordinate is fitted inside the abscissa range");
    options.yRange = std::make_pair(-1.0, 1.0);
    limits = dsl::exportLimits(figure, options);
    require(limits.y0 == -1 && limits.y1 == 1 && has(dsl::payloadHtml(payload, "m", options), "\"home\":[2,4,-1,1]"), "ranges are exact");
    options = {}; options.figure = 1;
    const auto one = dsl::payloadSvg(payload, 0, 800, 600, options);
    require(has(one, "second") && !has(one, "first") && !has(dsl::payloadHtml(payload, "m", options), "\"first\""), "--figure keeps one figure");
    options.figure = 7;
    require(refused(payload, options) && refused(payload, {}, 3), "a missing figure or page is refused");
    auto logarithmic = payload; dsl::setValueScale(logarithmic, "log");
    for (auto& f : logarithmic.figures) for (auto& trace : f.traces) for (auto& y : trace.y) y += 1;
    options = {}; options.yRange = std::make_pair(-1.0, 1.0);
    require(refused(logarithmic, options), "a logarithmic ordinate needs positive bounds");
    auto spatial = payload; spatial.figures[0].kind = "three_d"; options = {}; options.xRange = std::make_pair(0.0, 1.0);
    require(refused(spatial, options), "axis ranges do not apply to three-state views");
    payload.fontScale = dsl::defaultPlotFontScale / 2;
    require(has(dsl::payloadSvg(payload, 0, 800, 600), "font-size=\"5.5\"") && has(dsl::payloadHtml(payload, "m"), "\"text\":0.5"),
            "--font-scale scales the text of both exports");
    // The second curve's colour, not the first legend entry's.
    require(dsl::legendTraces(figure) == std::vector<std::size_t>{1}, "only labelled curves are listed");
    const auto color = dsl::exportColor(named, 1);
    require(count(dsl::payloadSvg(payload, 0, 800, 600), "stroke=\"" + color + "\"") == 4, "legend and curve share a colour");
}

void units() {
    dsl::Figure figure{"time", "x versus time", "tau", "x", false};
    figure.coordinates = "dimensionless";
    dsl::Figure::CoordinateAxes axes; axes.name = "dimensional"; axes.xLabel = "t"; axes.yLabel = "X";
    axes.xScale = 10; axes.yScale = 2; figure.alternateCoordinates = axes;
    dsl::Trace curve; curve.x = {0, 1}; curve.y = {1, 3}; figure.traces = {curve};
    figure.focusX = std::make_pair(0.25, 0.5); figure.ordinateLimits = std::make_pair(1.0, 3.0);
    figure.spans.push_back({0.1, 0.2, "s", "#000000"});
    figure.rightAxis = dsl::Figure::RightAxis{"r", 4.0, 1.0, std::make_pair(1.0, 2.0), std::make_pair(2.0, 3.0)};
    figure.inset = dsl::DetailInset{0, 1, 1, 3}; figure.inset->mainYMax = 3; figure.inset->linearThreshold = 0.5;
    const auto original = figure;
    dsl::changeDisplayCoordinates(figure, "dimensional");
    require(close(figure.focusX->first, 2.5) && close(figure.focusX->second, 5) && close(figure.ordinateLimits->second, 6)
            && close(figure.spans[0].start, 1) && close(figure.spans[0].stop, 2), "focus, limits and spans change units");
    require(close(figure.inset->mainYMax, 6) && close(figure.inset->linearThreshold, 1), "so does the inset's main range");
    const auto& axis = *figure.rightAxis;
    require(close((figure.traces[0].y[1] - axis.offset) / axis.scale, (3.0 - 1.0) / 4.0) && close(axis.leftBand->second, 4)
            && close(axis.rightBand->first, 4), "right-hand values and bands stay with their curves");
    dsl::changeDisplayCoordinates(figure, "dimensionless");
    require(close(figure.focusX->first, original.focusX->first) && close(figure.ordinateLimits->first, 1)
            && close(figure.spans[0].stop, 0.2) && close(figure.rightAxis->offset, 1), "and back");
}

void storedFields() {
    dsl::Payload payload{"m", "time", "m", 2};
    payload.animation = dsl::Payload::Animation{0.2, false, false};
    dsl::Figure figure{"time", "f", "t", "y", false};
    figure.legendPlacement = "top"; figure.integerXTicks = true; figure.table = {{"a", "1"}};
    figure.rightAxis = dsl::Figure::RightAxis{"r", 4.0, 1.0, std::make_pair(1.0, 2.0), std::nullopt};
    dsl::Trace trace; trace.x = {0, 1}; trace.y = {0, 1}; trace.markerShape = "open-circle"; trace.rightAxis = true;
    trace.colorLimits = std::make_pair(-1.0, 1.0); trace.complexValues = {{1, 2}}; trace.complexPart = 1; trace.complexName = "psi";
    figure.traces = {trace}; payload.figures = {figure};
    const auto path = std::filesystem::temp_directory_path() / "dynsyslab-stored-fields.viewer.json";
    { std::ofstream file(path, std::ios::binary); file << dsl::json::dump(dsl::inspectPlot(payload, true)); }
    const auto loaded = dsl::Payload::load(path.wstring());
    std::error_code ignored; std::filesystem::remove(path, ignored);
    const auto& f = loaded.figures.at(0); const auto& t = f.traces.at(0);
    require(loaded.animation && loaded.animation->frameSeconds == 0.2 && !loaded.animation->loop, "animation");
    require(f.legendPlacement == "top" && f.integerXTicks && f.table.size() == 1 && f.rightAxis && f.rightAxis->scale == 4
            && f.rightAxis->leftBand && !f.rightAxis->rightBand, "figure presentation fields");
    require(t.markerShape == "open-circle" && t.rightAxis && t.colorLimits && t.complexValues.size() == 1
            && t.complexValues[0].imag() == 2 && t.complexPart == 1 && t.complexName == "psi", "trace presentation fields");
}

void analysisScope() {
    dsl::Figure figure{"time", "control", "t", "u", false}; figure.valueScale = "linear";
    dsl::Trace trace;
    for (int i = 0; i < 2000; ++i) { trace.x.push_back(0.005 * i); trace.y.push_back(i < 8 ? 1000.0 : std::sin(0.03 * i)); }
    figure.traces = {trace};
    const auto plain = dsl::automaticAxisLimits(figure);
    const auto inset = dsl::plotDetailInset(figure);
    require(inset && inset->transientWindow && plain.yMax < 5, "a start-up burst moves to the inset");
    {
        const dsl::PlotAnalysisScope scope(figure);
        require(dsl::automaticAxisLimits(figure).yMax == plain.yMax && scope.limits && scope.inset
                && dsl::plotDetailInset(figure)->xMax == inset->xMax, "one analysis serves limits and inset");
        dsl::Figure other = figure; other.automaticInset = false;
        require(dsl::automaticAxisLimits(other).yMax >= 1000, "another figure is analysed on its own");
    }
    figure.automaticInset = false;
    require(dsl::automaticAxisLimits(figure).yMax >= 1000, "nothing is remembered after the redraw");
}

void arraysView() {
    core::NpzRecord record;
    record.arrays["time"] = core::NpyArray::fromDoubles({3}, {0, 0.5, 1});
    record.arrays["error"] = core::NpyArray::fromDoubles({3, 2}, {1, 2, 3, 4, 5, 6});
    record.arrays["frequency"] = core::NpyArray::fromDoubles({2}, {1, 2});
    record.arrays["table"] = core::NpyArray::fromDoubles({2, 9}, std::vector<double>(18, 1.0));
    record.arrays["multipliers"] = core::NpyArray::fromComplex({2}, {{1, 2}, {3, 4}});
    record.arrays["selected_index"] = core::NpyArray::fromInt64s({1}, {3});
    record.arrays["names"] = core::NpyArray::fromString("a b");
    record.arrays["metadata_json"] = core::NpyArray::fromString("{}");
    const auto metadata = dsl::json::parse(R"({"label":"score","metrics":{"rms":0.25,"ok":true},"delta":[1,2],
        "system_parameters":{"mass":7},"data_object":{"kind":"report","settings":{"rank":4}},"timing":{"stage_seconds":1}})");
    const auto payload = dsl::buildArchiveArraysPayload("report.npz", record, metadata);
    const auto& rows = payload.figures.at(0).table;
    const auto value = [&](const std::string& name) {
        const auto found = std::find_if(rows.begin(), rows.end(), [&](const auto& row) { return row.first == name; });
        return found == rows.end() ? std::string{} : found->second;
    };
    require(value("metrics.rms") == "0.25" && value("metrics.ok") == "yes" && value("delta[1]") == "2"
            && value("selected_index") == "3" && value("system_parameters.mass").empty() && value("timing.stage_seconds").empty(),
            "a table of the results, without provenance");
    const auto figure = [&](const std::string& name) -> const dsl::Figure& {
        return *std::find_if(payload.figures.begin(), payload.figures.end(), [&](const auto& f) { return f.title == name; });
    };
    require(payload.figures.size() == 5 && figure("error").traces.size() == 2 && figure("error").xLabel == "time"
            && figure("error").traces[1].x.back() == 1 && figure("frequency").xLabel == "index", "curves on the clock or the index");
    require(figure("table").traces[0].heatmap && figure("multipliers").traces.size() == 2 && payload.figures[4].dashboardPage == 1,
            "matrices as heat maps, complex vectors as two curves, four panels a page");
    const auto svg = dsl::payloadSvg(payload, 0, 1000, 800);
    require(has(svg, "metrics.rms") && has(dsl::payloadHtml(payload, "r"), "\"table\""), "the table is exported");
    ULONG_PTR token{}; Gdiplus::GdiplusStartupInput input; Gdiplus::GdiplusStartup(&token, &input, nullptr);
    const auto png = std::filesystem::temp_directory_path() / "dynsyslab-arrays-view.png";
    require(dsl::renderPlotPng(payload, png, {1000, 800}).at("page_count").number() == 2, "and drawn");
    std::error_code ignored; std::filesystem::remove(png, ignored);
    Gdiplus::GdiplusShutdown(token);
}

void jsonDocuments() {
    const auto path = std::filesystem::temp_directory_path() / "dynsyslab-document-item.json";
    { std::ofstream file(path); file << R"({"schema":"dynsyslab.research-figure/v1","figure":"error_comparison","x":[8,16],"curves":{"L2":[0.1,0.01]}})"; }
    dsl::Catalog catalog;
    const int index = dsl::addDocument(catalog, path);
    require(index == 0 && dsl::addDocument(catalog, path) == 0 && catalog.items.size() == 1
            && catalog.items[0].views == std::vector<std::string>{"document"}, "a result document becomes one catalog item");
    dsl::BackendConfig config;
    config.projectRoot = config.archiveRoot = std::filesystem::temp_directory_path();
    config.cache = std::filesystem::temp_directory_path() / "dynsyslab-document-cache";
    const dsl::Backend backend(config);
    require(!backend.loadPayload(catalog.items[0], "document").figures.empty(), "which the window's backend opens");
    const auto other = std::filesystem::temp_directory_path() / "dynsyslab-not-a-document.json";
    { std::ofstream file(other); file << R"({"status":"queued"})"; }
    require(dsl::addDocument(catalog, other) == -1 && catalog.items.size() == 1, "other JSON files are not added");
    std::error_code ignored;
    for (const auto& item : {path, other, config.cache}) std::filesystem::remove_all(item, ignored);
}
}  // namespace

int main() {
    try {
        heatmapCoordinates(); kromExports(); exportOptions(); units(); storedFields(); analysisScope(); arraysView(); jsonDocuments();
        std::cout << "dynsyslab_plot_export_data_tests: PASS\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "dynsyslab_plot_export_data_tests: FAIL: " << error.what() << '\n';
        return 1;
    }
}
