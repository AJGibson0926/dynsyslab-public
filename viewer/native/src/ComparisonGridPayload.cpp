// The "comparison_grid" view (ComparisonGridPayload.hpp). Cells are ordinary time-series overlays.
#include "ComparisonGridPayload.hpp"

#include "dynsyslab_viewer/TimeSeriesOverlay.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <set>
#include <stdexcept>

namespace dsl {
namespace {
namespace json = dynsyslab::core::json;

constexpr std::size_t horizontalBins = 8000;  // per cell: a zoomed panel keeps its shape

// A window names its own clock; spectra keep the overlay's abscissa, the scaled frequency.
TimeSeriesOverlay window(const json::Value& column) {
    TimeSeriesOverlay request;
    if (!column.at("start").isNull()) request.start = column.at("start").number();
    if (!column.at("stop").isNull()) request.stop = column.at("stop").number();
    request.spectrum = column.at("spectrum").boolean(false);
    request.frequencyScale = column.at("frequency_scale").number(1.0);
    return request;
}

Figure cell(const dynsyslab::core::NpzRecord& record, const json::Value& column, const json::Value& row, bool legend) {
    const auto one = [&](const std::string& name) { return column.at("arrays").at(name).string(name); };
    const auto mapped = [&](const std::string& name) {  // "xkey,ykey" is a phase curve
        const auto comma = name.find(',');
        return comma == std::string::npos ? one(name) : one(name.substr(0, comma)) + "," + one(name.substr(comma + 1));
    };
    const auto& curves = row.at("curves").array();
    if (curves.empty()) throw std::invalid_argument("comparison grid: a row needs at least one curve");
    Figure figure;
    for (const auto& curve : curves) {
        auto request = window(column);
        request.timeKey = mapped(curve.at("clock").string("time"));
        TimeSeriesCurve line;
        line.key = mapped(curve.at("series").string());
        line.label = legend && curves.size() > 1 ? curve.at("label").string(line.key) : "_";
        line.color = curve.at("color").string();
        line.lineStyle = curve.at("line_style").string("solid");
        line.lineWidthPoints = curve.at("line_width").number(0.0);
        request.curves = {line};
        auto overlay = timeSeriesOverlay(record, request, horizontalBins);
        if (overlay.figures.size() != 1)
            throw std::invalid_argument("comparison grid: " + line.key + " has several components; select one column");
        if (figure.traces.empty()) figure = std::move(overlay.figures.front());
        else figure.traces.insert(figure.traces.end(), std::make_move_iterator(overlay.figures.front().traces.begin()),
                                  std::make_move_iterator(overlay.figures.front().traces.end()));
    }
    return figure;
}

// One ordinate range for a row's time panels (spectra keep their own units).
void shareOrdinate(std::vector<Figure>& figures, std::size_t first, std::size_t count) {
    double low = std::numeric_limits<double>::infinity(), high = -low;
    for (std::size_t k = first; k < first + count; ++k) if (figures[k].kind == "time")
        for (const auto& trace : figures[k].traces)
            for (const double y : trace.y) if (std::isfinite(y)) { low = std::min(low, y); high = std::max(high, y); }
    if (!(high >= low)) return;
    for (std::size_t k = first; k < first + count; ++k) if (figures[k].kind == "time")
        figures[k].ordinateLimits = std::pair{low, high};
}

}  // namespace

Payload buildComparisonGridPayload(const std::filesystem::path& source, const dynsyslab::core::NpzRecord& record) {
    const auto grid = json::parse(record.at(comparisonGridKey).string());
    const auto& columns = grid.at("columns").array();
    const auto& rows = grid.at("rows").array();
    if (columns.empty() || rows.empty()) throw std::invalid_argument("comparison grid: needs rows and columns");
    const auto share = grid.at("share_y").string("none");
    if (share != "none" && share != "row") throw std::invalid_argument("comparison grid: share_y must be none or row");
    Payload result;
    result.source = source.u8string(); result.view = "comparison_grid"; result.layout = "grid";
    result.tileName = grid.at("title").string("Comparison");
    result.columns = static_cast<int>(columns.size());
    result.defaultFontScale = comparisonGridFontScale;
    std::set<std::string> names;
    for (std::size_t r = 0; r < rows.size(); ++r) {
        const auto label = rows[r].at("label").string();
        for (std::size_t c = 0; c < columns.size(); ++c) {
            const auto& column = columns[c];
            auto figure = cell(record, column, rows[r], c == 0);
            figure.automaticInset = false;  // the columns already show the windows side by side
            figure.dashboardPage = 0; figure.gridSpan = 1;
            figure.gridRow = static_cast<int>(r); figure.gridColumn = static_cast<int>(c);
            const auto name = [](const std::string& text, const char* fallback, std::size_t index) {
                return text.empty() ? fallback + std::to_string(index + 1) : text;
            };
            figure.identity = name(column.at("title").string(), "column ", c) + " / " + name(label, "row ", r);
            if (!names.insert(figure.identity).second)
                names.insert(figure.identity += " [" + std::to_string(r + 1) + "," + std::to_string(c + 1) + "]");
            if (!label.empty()) figure.yLabel = label;
            // Time and spectrum columns share one abscissa, so only the bottom row names it.
            if (figure.kind == "phase") figure.xLabel = rows[r].at("x_label").string(figure.xLabel);
            else figure.xLabel = r + 1 < rows.size() ? std::string{}
                : column.at("x_label").string(figure.kind == "fourier" ? "Frequency" : grid.at("x_label").string("Time"));
            // Column titles head the grid; the identity names the cells below them.
            figure.title = r == 0 ? column.at("title").string() : std::string{};
            if (figure.kind == "time") for (const auto& span : column.at("spans").array())
                figure.spans.push_back({span.at("start").number(), span.at("stop").number(),
                                        r == 0 ? span.at("label").string() : std::string{}, span.at("color").string("#2E8B57")});
            result.figures.push_back(std::move(figure));
        }
        if (share == "row") shareOrdinate(result.figures, r * columns.size(), columns.size());
    }
    return result;
}

}  // namespace dsl
