// Comparison grids: cell identity, panel lists, shared ordinates, catalogue precedence, canvas layout
// after a panel is closed, and the SVG, HTML and stored-payload forms.
#include "../src/ArchiveCatalog.hpp"
#include "../src/ComparisonGridPayload.hpp"
#include "../src/PlotSvg.hpp"
#include "dynsyslab_viewer/PanelCatalog.hpp"
#include "dynsyslab_viewer/PanelWorkspace.hpp"
#include "dynsyslab_viewer/PlotCanvas.hpp"
#include "dynsyslab_viewer/PlotPresentation.hpp"
#include "dynsyslab_viewer/ViewerSession.hpp"

#include <dynsyslab/core/Archive.hpp>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>

namespace {
namespace core = dynsyslab::core;
void require(bool ok, const char* why) { if (!ok) throw std::runtime_error(why); }
bool has(const std::string& text, const std::string& part) { return text.find(part) != std::string::npos; }

dsl::Payload grid(const std::string& scale = {}) {
    std::vector<double> time(400), u(400), v(400);
    for (std::size_t i = 0; i < time.size(); ++i) {
        time[i] = 0.05 * double(i);
        u[i] = 2.0 + std::sin(time[i]);       // positive: 1..3
        v[i] = 100.0 * std::cos(time[i]);     // changes sign
    }
    core::NpzRecord record;
    record.arrays["time"] = core::NpyArray::fromDoubles({400}, time);
    record.arrays["u"] = core::NpyArray::fromDoubles({400}, u);
    record.arrays["v"] = core::NpyArray::fromDoubles({400}, v);
    record.arrays[dsl::comparisonGridKey] = core::NpyArray::fromString(R"({"title":"G","x_label":"t","share_y":"row",
        "columns":[{"title":"whole","spans":[{"start":2,"stop":4,"label":"kept","color":"#2E8B57"}]},
                   {"title":"late","start":10,"stop":20},{"title":"late","start":15,"stop":20},
                   {"title":"spectrum","spectrum":true,"spans":[{"start":0,"stop":1,"label":"no"}]}],
        "rows":[{"label":"u","curves":[{"series":"u"}]},
                {"label":"u","curves":[{"series":"v"}]}]})");
    auto payload = dsl::buildComparisonGridPayload("grid.npz", record);
    if (!scale.empty()) dsl::setValueScale(payload, scale);
    return payload;
}

void identity() {
    const auto payload = grid();
    std::set<std::string> names;
    for (const auto& figure : payload.figures) names.insert(figure.identity);
    require(payload.figures.size() == 8 && names.size() == 8 && names.count("whole / u"), "every cell has its own name");
    const auto choices = dsl::composePanelChoices({{"comparison_grid", payload}});
    std::set<std::string> labels;
    for (const auto& choice : choices) {
        labels.insert(choice.label);
        require(choice.family == "Comparison grid" && !choice.figure.title.empty(), "a listed cell is titled on its own");
    }
    require(choices.size() == 8 && labels.size() == 8, "panels and + Panel list every cell");
    for (std::size_t k = 0; k < payload.figures.size(); ++k) {
        const auto& figure = payload.figures[k];
        require(figure.gridRow == int(k / 4) && figure.gridColumn == int(k % 4), "cells carry their place");
        require(figure.spans.empty() == (figure.kind != "time" || k % 4 != 0), "spans are drawn on time panels only");
        require(k < 4 || figure.title.empty(), "lower rows have no title");
    }
}

void exports() {
    auto payload = grid();
    const auto svg = dsl::payloadSvg(payload, 0, 1400, 800);
    const auto html = dsl::payloadHtml(payload, "G");
    require(!has(svg, "versus time") && !has(html, "versus time"), "no placeholder title is printed");
    require(has(svg, "kept") && has(html, "\"kept\"") && !has(svg, ">no<"), "spans reach both exports");
    require(has(svg, "font-size=\"11\"") && has(html, "\"text\":1"), "a grid's default text is the base size");
    payload.fontScale = 3.0;
    require(has(dsl::payloadSvg(payload, 0, 1400, 800), "font-size=\"22\"") && has(dsl::payloadHtml(payload, "G"), "\"text\":2"),
            "a font scale applies relative to the grid's own");
}

void sharedOrdinates() {
    for (const char* scale : {"linear", "log", "symlog", "auto"}) {
        const auto payload = grid(scale);
        for (std::size_t row = 0; row < 2; ++row) {
            const auto first = dsl::automaticAxisLimits(payload.figures[4 * row]);
            for (std::size_t column = 0; column < 3; ++column) {
                const auto limits = dsl::automaticAxisLimits(payload.figures[4 * row + column]);
                require(std::isfinite(limits.yMin) && std::isfinite(limits.yMax) && limits.yMax > limits.yMin,
                        "a shared ordinate is finite on every scale");
                require(std::abs(limits.yMin - first.yMin) < 1e-9 * std::abs(first.yMin) + 1e-12
                        && std::abs(limits.yMax - first.yMax) < 1e-9 * std::abs(first.yMax), "a row shares its ordinate");
            }
            require(!has(dsl::payloadSvg(payload, 0, 1400, 800), "nan"), "no NaN reaches the SVG");
        }
    }
    const auto logarithmic = grid("log");
    require(dsl::resolveValueScale(logarithmic.figures[0]).kind == dsl::ValueScaleKind::logarithmic, "a positive row is logarithmic");
    for (std::size_t column = 0; column < 3; ++column)
        require(dsl::resolveValueScale(logarithmic.figures[4 + column]).kind == dsl::ValueScaleKind::symmetric_log,
                "a row with nonpositive data is symmetric log in every panel");
}

void catalogue() {
    const auto classify = [](std::vector<std::string> arrays, const std::string& metadata) {
        dsl::CatalogItem item;
        item.kind = "krom"; item.views = {"koopman_spectrum"};  // a guess from the file name
        dsl::enrichArchiveCatalogItem(item, core::NpzIndex{std::move(arrays), metadata});
        return item;
    };
    const std::string figure = R"("system":"duffing","data_object":{"schema":"dynsyslab.data-object/v1","kind":"figure"}})";
    const auto item = classify({"time", "values", "states", "controls", "continuous_eigenvalues", "singular_values",
        "control_error_axis0", "candidate_selection_score", "observability_singular_values", "lattice_initial",
        "lattice_final", "measurement_values", "measurement_estimate", "estimator_time", dsl::comparisonGridKey},
        R"({"method":"figure-dataset",)" + figure);
    require(item.kind == "figure" && item.views == std::vector<std::string>{"comparison_grid"}, "array names cannot hide the grid");
    const auto spectra = classify({"discrete_eigenvalues", "continuous_eigenvalues", "spectrum_offsets"},
        R"({"method":"observable-spectrum-comparison",)" + figure);
    require(spectra.views == std::vector<std::string>{"observable_spectrum_comparison"}, "nor the observable-spectra view");
    const auto table = classify({"time", "x"}, R"({"method":"figure-dataset",)" + figure);
    require(table.kind == "figure" && table.views == std::vector<std::string>{"archive_arrays"}, "a plain figure table lists its arrays");
}

void reload() {
    const auto payload = grid("log");
    const auto path = std::filesystem::temp_directory_path() / "dynsyslab-comparison-grid.viewer.json";
    { std::ofstream file(path, std::ios::binary); file << dsl::json::dump(dsl::inspectPlot(payload, true)); }
    const auto loaded = dsl::Payload::load(path.wstring());
    std::error_code ignored; std::filesystem::remove(path, ignored);
    require(loaded.layout == "grid" && loaded.columns == 4 && loaded.defaultFontScale == dsl::comparisonGridFontScale
            && loaded.figures.size() == 8, "the stored grid keeps its layout and text size");
    for (std::size_t k = 0; k < 8; ++k) {
        const auto& a = payload.figures[k]; const auto& b = loaded.figures[k];
        require(a.identity == b.identity && a.gridRow == b.gridRow && a.gridColumn == b.gridColumn
                && a.ordinateLimits == b.ordinateLimits && a.spans.size() == b.spans.size()
                && a.automaticInset == b.automaticInset && b.title == a.title, "a stored cell keeps its place and range");
    }
}

void canvas() {
    const auto hole = dsl::packPanelGrid({{1, 1, 0, 0}, {1, 1, 0, 2}, {1, 1}, {1, 1, 1, 1}}, 3);
    require(hole[0].column == 0 && hole[1].column == 2 && hole[2].row == 0 && hole[2].column == 1
            && hole[3].row == 1 && hole[3].column == 1, "fixed cells stay, others fill the free ones");
    ULONG_PTR token{}; Gdiplus::GdiplusStartupInput input;
    Gdiplus::GdiplusStartup(&token, &input, nullptr);
    {
        const auto instance = GetModuleHandleW(nullptr);
        HWND parent = CreateWindowExW(WS_EX_NOACTIVATE, L"STATIC", L"", WS_POPUP, 0, 0, 1200, 800, nullptr, nullptr, instance, nullptr);
        dsl::theme::Fonts fonts(dsl::defaultPlotFontScale); dsl::PlotCanvas plots;
        require(dsl::PlotCanvas::registerClass(instance) && plots.create(parent, fonts), "hidden canvas");
        auto payload = std::make_shared<dsl::Payload>(grid());
        plots.setPayload(payload);
        MoveWindow(plots.handle(), 0, 0, 1200, 800, FALSE);
        Gdiplus::Bitmap bitmap(1200, 800, PixelFormat32bppARGB); Gdiplus::Graphics graphics(&bitmap);
        const auto paint = [&] {
            HDC dc = graphics.GetHDC();
            SendMessageW(plots.handle(), WM_PRINTCLIENT, reinterpret_cast<WPARAM>(dc), PRF_CLIENT);
            graphics.ReleaseHDC(dc);
        };
        paint();
        require(plots.visibleFigureIndices().size() == 8 && plots.pageCount() == 1, "one page of eight cells");
        // Close the second cell of the first row: four columns of 290 px, 8 px gaps and margins.
        SendMessageW(plots.handle(), WM_LBUTTONDOWN, 0, MAKELPARAM(586, 20));
        SendMessageW(plots.handle(), WM_LBUTTONUP, 0, MAKELPARAM(586, 20));
        paint();
        const auto state = plots.captureState();
        require(state.payload->figures.size() == 7 && state.payload->layout == "grid" && state.payload->columns == 4,
                "closing a panel keeps the grid");
        require(std::none_of(state.payload->figures.begin(), state.payload->figures.end(), [](const auto& f) {
                    return f.gridRow == 0 && f.gridColumn == 1; })
                && state.payload->figures[1].gridColumn == 2, "the other cells keep their places");
        const auto background = dsl::theme::background;
        Gdiplus::Color pixel; bitmap.GetPixel(450, 200, &pixel);
        require(pixel.GetR() == GetRValue(background) && pixel.GetG() == GetGValue(background), "the closed cell is left empty");
        DestroyWindow(parent);
    }
    Gdiplus::GdiplusShutdown(token);
}
}  // namespace

int main() {
    try {
        identity(); exports(); sharedOrdinates(); catalogue(); reload(); canvas();
        std::cout << "dynsyslab_comparison_grid_tests: PASS\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "dynsyslab_comparison_grid_tests: FAIL: " << error.what() << '\n';
        return 1;
    }
}
