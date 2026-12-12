#include "dynsyslab_viewer/PlotCanvas.hpp"
#include "dynsyslab_viewer/PlotDragToolbar.hpp"
#include "../src/SweepLod.hpp"
#include "../src/Sweep3D.hpp"
#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/SweepPointIndex.hpp>
#include <cmath>
#include "../src/SweepPlot.hpp"

#include <filesystem>
#include <iostream>
#include <stdexcept>

namespace {

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

void checkSweepVolume() {
    namespace fs = std::filesystem;
    namespace core = dynsyslab::core;
    const auto root = fs::temp_directory_path() / ("dsl-sweep-volume-" + std::to_string(GetTickCount64()));
    struct Cleanup {
        fs::path root;
        ~Cleanup() { std::error_code error; fs::remove_all(root, error); }
    } cleanup{root};
    fs::create_directories(root / "job_manager");
    core::SweepPointIndex index(root / "job_manager" / "state.sqlite");
    const auto add = [&](const std::string& id, double beta, bool frequency, double coordinate) {
        auto desc = dsl::json::parse(R"({"system":{"name":"nonlinear_pendulum","parameters":{},
                "driver":{}},"section":{"sampling":"stroboscopic"}})");
        desc.at("system").at("parameters").at("damping_n_m_s") = beta;
        desc.at("system").at("driver").at("phase_radians") = 0.0;
        desc.at("system").at("driver").at(frequency ? "amplitude" : "frequency_hz") =
            frequency ? 2.25 * 1.08 : 0.15915494309189535;
        desc.at("axes").array().emplace_back(dsl::json::Value::Array{
            frequency ? "system.driver.frequency_hz" : "system.driver.amplitude", frequency ? 1.0 : 2.25});
        index.recordSettings(id, "nonlinear_pendulum", dsl::json::dump(desc));
        const auto file = id + ".npz";
        core::NpzRecord chunk;
        chunk.arrays["value"] = core::NpyArray::fromDoubles({1}, std::vector<double>{-0.125});
        chunk.arrays["sample_count"] = core::NpyArray::fromInt64s({1}, {1});
        core::writeNpzAtomic(root / file, chunk);
        core::SweepPointRecord row;
        row.orbitKey = row.settingsKey = row.sweepId = id;
        row.coordinate = coordinate;
        row.coordinatesJson = dsl::json::dump(dsl::json::Value::Array{coordinate});
        row.chunkPath = file;
        row.sampleCount = 1;
        index.record({row});
    };
    add("anchor", 0.75, false, 1.07);
    add("parallel", 0.8, false, 1.07);
    add("cross", 0.75, true, 0.17);
    add("outside-fixed-damping", 0.8, true, 0.17);
    const dsl::SweepVolumeSource source{root, "anchor", "system.driver.amplitude", 2.25, {}, 6.283185307179586, 0};
    const auto damping = dsl::readSweepVolume(source, 0);
    if (damping.axes.size() != 2 || damping.samples.size() != 2 || damping.sheets.size() != 2)
        throw std::runtime_error("Unexpected damping volume: " + std::to_string(damping.axes.size())
            + " axes, " + std::to_string(damping.samples.size()) + " display samples, "
            + std::to_string(damping.sheets.size()) + " sheets, " + std::to_string(damping.sampleCount)
            + " archived samples, " + std::to_string(damping.unreadableChunks) + " unreadable files");
    const auto frequency = dsl::readSweepVolume(source, 1);
    const auto extraDamping = dsl::readSweepVolume(source, 0, {}, true);
    const auto extraFrequency = dsl::readSweepVolume(source, 1, {}, true);
    require(extraDamping.samples.size() == 1 && extraDamping.anchorDepth == 0.75
        && extraDamping.samples.front().point.y == 0.8 && extraFrequency.samples.size() == 1
        && extraFrequency.sheets.size() == 1 && extraFrequency.sheets.front().perpendicular,
        "shared 2D anchor leaves only additional parameter slices to fetch");
    require(frequency.samples.size() == 2 && frequency.sheets.size() == 2
            && frequency.sheets.back().perpendicular, "fixed amplitude frequency sweep intersects the amplitude sheet");
    const auto point = frequency.samples.back().point;
    require(std::abs(point.x - 1.08) < 1e-12 && std::abs(point.y - 0.17 * 6.283185307179586) < 1e-12
            && point.z == -0.125, "cross-sweep coordinates use the original horizontal units and angular frequency");
    const auto section = dsl::readSweepVolume(source, dsl::kSweepSection);
    require(section.samples.size() == 1 && section.sheets.size() == 1
        && section.selected == dsl::kSweepSection && damping.damping == 0.75,
        "the cylindrical section holds damping and frequency fixed");
    const auto low = dsl::sweepCylinderPoint(1.2, -section.wrapPeriod / 2, section.wrapPeriod, 1.0);
    const auto high = dsl::sweepCylinderPoint(1.2, section.wrapPeriod / 2, section.wrapPeriod, 1.0);
    require(low.x == high.x && low.y == high.y && std::abs(low.z - high.z) < 1e-12,
        "wrapped endpoints meet at the same cylinder seam");
    require(dsl::sweepCylinderRadius(0, 0.8) > 0 && dsl::sweepCylinderRadius(0.75, 0.8) < 1.0
        && dsl::sweepCylinderRadius(0.8, 0.8) == 1.0, "nested cylinder radii increase with damping");
    dsl::Figure figure{"sweep_bifurcation"};
    figure.sweepVolumeSource = std::make_shared<dsl::SweepVolumeSource>(source);
    figure.sweepWrapPeriod = section.wrapPeriod;
    figure.sweepAccumulation = 1.2;
    figure.sweepClock = {1.0, 1.1, 1.2};
    dsl::SweepPlot plot;
    plot.load(figure, {});
    require(plot.circleAvailable() && !plot.spatialSweepShown(), "wrapped plots open in their real domain");
    Gdiplus::Bitmap preview(800, 600, PixelFormat32bppARGB);
    Gdiplus::Graphics graphics(&preview);
    plot.paint(graphics, nullptr, 0, {0, 0, 800, 600}, true);
    const auto buttons = plot.toolbarTooltips();
    const std::wstring prefixes[]{L"Reset view", L"Back", L"Box zoom", L"Log distance",
        L"Psi-clock", L"Domain", L"2D / 3D"};
    require(buttons.size() >= std::size(prefixes), "all requested view controls are available");
    for (std::size_t i = 0; i < std::size(prefixes); ++i)
        require(buttons[i].second.rfind(prefixes[i], 0) == 0, "sweep view button order follows the toolbar");

    figure.sweepRefinementSource = "anchor";
    const auto plotTop = [&](std::optional<dsl::SweepView> viewport = {}) {
        plot.load(figure, {});
        if (viewport) plot.setView(*viewport);
        require(plot.togglePointSelection(), "point selection can locate the plot bounds");
        plot.paint(graphics, nullptr, 0, {0, 0, 800, 600}, true);
        for (LONG y = 0; y < 600; ++y)
            if (plot.cursor({400, y}) == IDC_CROSS) return y;
        throw std::runtime_error("sweep plot is missing below the coverage tracks");
    };
    const auto emptyTop = plotTop();
    const auto addTrack = [&](const char* label, double left, double right) {
        dsl::Figure::SweepRun run;
        run.label = run.sweepId = label;
        run.x0 = left;
        run.x1 = right;
        figure.sweepRuns.push_back(std::move(run));
    };
    addTrack("left", 0.15, 0.40);
    addTrack("right", 0.40, 0.80);
    const auto sharedTop = plotTop();
    require(sharedTop == emptyTop + 23, "sweep tracks share one row with a visible gap for their leaders");
    addTrack("overlap", 0.35, 0.75);
    require(plotTop() == sharedTop, "overlapping ranges share one row when their labels fit");
    figure.sweepRuns.clear();
    addTrack("full width", 0.05, 0.95);
    addTrack("left 1", 0.20, 0.40);
    addTrack("left 2", 0.20, 0.40);
    addTrack("right 1", 0.40, 0.80);
    addTrack("right 2", 0.40, 0.80);
    addTrack("right 3", 0.40, 0.80);
    require(plotTop() == sharedTop, "the six overlapping jobs in a full diagram fit one row");
    for (int repeat = 0; repeat < 6; ++repeat)
        addTrack("additional lengthy parameter sweep across the right cluster", 0.55, 0.80);
    require(plotTop() > sharedTop, "additional rows are reserved when the visible labels exceed the width");
    require(plotTop(dsl::SweepView{0.22, 0.38, -1, 1}) == sharedTop,
        "offscreen sweeps do not reserve track rows when zoomed into one cluster");
    plot.toggleCircleDomain();
    require(plot.spatialSweepShown() && plot.circleDomain() && !plot.volumeShown(), "circular sections keep the 2D mode");
}

void move(HWND window, POINT point) {
    SendMessageW(window, WM_MOUSEMOVE, 0, MAKELPARAM(point.x, point.y));
}

void drag(HWND window, POINT from, POINT to) {
    SendMessageW(window, WM_LBUTTONDOWN, MK_LBUTTON, MAKELPARAM(from.x, from.y));
    move(window, to);
    SendMessageW(window, WM_LBUTTONUP, 0, MAKELPARAM(to.x, to.y));
    SendMessageW(window, WM_PAINT, 0, 0);
}

void checkCursorSequence(HWND window, POINT point, LPCWSTR cursor);

void checkSweepCaptureDuringPan(dsl::PlotCanvas& canvas) {
    const auto visitedOnUi = std::make_shared<std::atomic<bool>>(false);
    const auto ui = GetCurrentThreadId();
    auto samples = std::make_shared<dsl::SweepLodData::Part::Samples>();
    samples->bounds = {1, 2, -1, 1};
    samples->count = 10000000;
    samples->visit = [visitedOnUi, ui](const dsl::SweepProjection&, const dsl::SweepPointSink& emit,
                                      const std::function<bool()>&) {
        if (GetCurrentThreadId() == ui) visitedOnUi->store(true);
        emit({1.5, 0}, 10000000);
        return true;
    };
    auto data = std::make_shared<dsl::SweepLodData>();
    data->add({{}, {}, 1, samples});
    auto payload = std::make_shared<dsl::Payload>();
    payload->source = "sweep capture regression";
    payload->view = "sweep_composite";
    dsl::Figure figure{"sweep_bifurcation"};
    figure.sweepData = data;
    figure.sweepRefinementSource = "registered-test-sweep";
    figure.sweepRefinementSlice = 0.75;
    figure.sweepWrapPeriod = 6.283185307179586;
    payload->figures.push_back(std::move(figure));
    canvas.setPayload(payload);
    const auto window = canvas.handle();
    SendMessageW(window, WM_PAINT, 0, 0);
    const auto beforeToolbarWheel = canvas.shownSweepPlot()->view();
    POINT toolbarPoint{45, 16};
    ClientToScreen(window, &toolbarPoint);
    SendMessageW(window, WM_MOUSEWHEEL, MAKEWPARAM(0, WHEEL_DELTA), MAKELPARAM(toolbarPoint.x, toolbarPoint.y));
    SendMessageW(window, WM_PAINT, 0, 0);
    const auto afterToolbarWheel = canvas.shownSweepPlot()->view();
    require(afterToolbarWheel.x0 == beforeToolbarWheel.x0 && afterToolbarWheel.x1 == beforeToolbarWheel.x1
        && afterToolbarWheel.y0 == beforeToolbarWheel.y0 && afterToolbarWheel.y1 == beforeToolbarWheel.y1,
        "wheeling over the toolbar must never fall through to generic panel zoom");
    SendMessageW(window, WM_LBUTTONDOWN, MK_LBUTTON, MAKELPARAM(400, 250));
    move(window, {470, 275});
    Gdiplus::Bitmap bitmap(800, 600, PixelFormat32bppARGB);
    Gdiplus::Graphics graphics(&bitmap);
    const auto target = graphics.GetHDC();
    SendMessageW(window, WM_PRINTCLIENT, reinterpret_cast<WPARAM>(target), PRF_CLIENT);
    graphics.ReleaseHDC(target);
    SendMessageW(window, WM_LBUTTONUP, 0, MAKELPARAM(470, 275));
    require(!visitedOnUi->load(), "capturing a panned sweep must never read points on the UI thread");
    const auto exportTarget = graphics.GetHDC();
    canvas.renderForExport(exportTarget);
    graphics.ReleaseHDC(exportTarget);
    require(visitedOnUi->load(), "explicit sweep export must still render the indexed samples");
    SendMessageW(window, WM_KEYDOWN, 'S', 0);
    SendMessageW(window, WM_LBUTTONDOWN, MK_LBUTTON, MAKELPARAM(520, 260));
    move(window, {310, 260});
    SendMessageW(window, WM_LBUTTONUP, 0, MAKELPARAM(310, 260));
    const auto range = canvas.takeSweepSelection();
    require(range && range->source == "registered-test-sweep" && range->slice == 0.75
        && range->first < range->last, "horizontal reverse drag selects ordered coordinates and the current slice");
    require(!canvas.takeSweepSelection(), "one gesture submits at most one range");
    require(canvas.shownSweepPlot()->togglePointSelection(), "a wrapped flat sweep accepts point selection");
    SendMessageW(window, WM_LBUTTONDOWN, MK_LBUTTON, MAKELPARAM(420, 260));
    const auto point = canvas.takePointSelection();
    require(point && point->source == "registered-test-sweep" && point->slice == 0.75
        && std::isfinite(point->parameter) && std::isfinite(point->ordinate),
        "a point click carries the selected parameter, ordinate and slice to the trajectory window");
    require(!canvas.takePointSelection(), "one point click opens one trajectory");
    canvas.shownSweepPlot()->clearPointMarker();
    require(canvas.shownSweepPlot()->togglePointSelection(), "point tool can be switched off");
    SendMessageW(window, WM_LBUTTONDOWN, MK_LBUTTON, MAKELPARAM(4, 6));
    SendMessageW(window, WM_LBUTTONUP, 0, MAKELPARAM(4, 6));
    require(canvas.shownSweepPlot() != nullptr, "clicking the sweep margin preserves the live controls");
    auto savedSweep = canvas.captureState();
    savedSweep.composed = true;
    canvas.restoreState(std::move(savedSweep));
    require(canvas.shownSweepPlot() != nullptr, "a composed workspace with one sweep restores its live controls");
    visitedOnUi->store(false);
    auto composed = std::make_shared<dsl::Payload>(*payload);
    composed->source = "composed sweep capture regression";
    composed->view = "workspace";
    composed->figures.push_back(payload->figures.front());
    canvas.setPayload(composed);
    SendMessageW(window, WM_PAINT, 0, 0);
    require(!visitedOnUi->load(), "a sweep card in a composed workspace must render off the UI thread");

    dsl::SweepPlot plot;
    dsl::Figure wrapped{"sweep_bifurcation"};
    constexpr double pi = 3.14159265358979323846;
    wrapped.sweepWrapPeriod = 2 * pi;
    plot.load(wrapped, {});
    require(plot.home().y0 == -pi && plot.home().y1 == pi, "wrapped home is exactly one physical period");
    plot.setView({0, 1, -50, 60});
    require(plot.view().y0 == -pi && plot.view().y1 == pi, "oversized wrapped manual limits clamp to the full period");
    plot.setView({0, 1, 3, 4});
    require(plot.view().y0 == 3 && plot.view().y1 == 4,
        "a narrow view can cross the wrapped seam without shrinking");

    Gdiplus::Bitmap wrappedBitmap(640, 480);
    Gdiplus::Graphics wrappedGraphics(&wrappedBitmap);
    plot.paint(wrappedGraphics, nullptr, 640, {0, 0, 640, 480}, true);
    const POINT center{300, 240};
    plot.setView({0, 1, -pi, pi});
    require(plot.wheel(center, -120, false, false) && plot.view().x0 == 0 && plot.view().x1 == 1,
        "unmodified wheel stops both axes at the wrap cap");
    require(plot.wheel(center, -120, true, false) && plot.view().x0 < 0 && plot.view().x1 > 1
        && plot.view().y0 == -pi && plot.view().y1 == pi, "Ctrl can still zoom the parameter axis at the cap");
    plot.setView({0, 1, -pi, pi});
    require(plot.wheel(center, 120, false, true) && plot.view().x0 == 0 && plot.view().x1 == 1
        && plot.view().y0 > -pi && plot.view().y1 < pi, "Alt zooms the value axis only");
    plot.setView({0, 1, -3, 3});
    require(plot.wheel(center, -120, false, false) && plot.view().y0 == -pi && plot.view().y1 == pi
        && std::abs((plot.view().x1 - plot.view().x0) - pi / 3) < 1e-12,
        "the last outward step scales both axes by the factor needed to reach the cap");
    plot.setView({0, 1, -pi, pi});
    require(plot.pointerDown(center, false) && plot.pointerMove({center.x, center.y + 64})
        && plot.pointerUp({center.x, center.y + 64}), "a full wrapped axis can be panned vertically");
    require(plot.view().y0 > -pi && plot.view().y1 > pi
        && std::abs(plot.view().y1 - plot.view().y0 - 2 * pi) < 1e-12,
        "vertical panning shifts the seam and keeps the full physical period");
    require(!plot.toolbarTooltips().empty() && plot.toolbarKey(VK_F6) && plot.toolbarKey(VK_RIGHT)
        && plot.toolbarKey(VK_ESCAPE), "the icon toolbar has descriptive tips and supports keyboard navigation");
}

void checkSweepBoardDrag(dsl::PlotCanvas& canvas, dsl::PlotDragToolbar& toolbar) {
    auto payload = std::make_shared<dsl::Payload>();
    payload->source = "board regression";
    payload->view = "sweep_composite";
    dsl::Figure sweep;
    sweep.kind = "sweep_bifurcation";
    sweep.sweepRunsOpen = true;
    for (int i = 0; i < 9; ++i) {
        const auto label = "Pendulum sweep " + std::to_string(i) + std::string(i * 3, 'W');
        sweep.sweepRuns.push_back({label, {}, 0.4, 92500, 1, 2, 2, 2, label});
        sweep.sweepJobs.push_back({label, "slot 1", "DESKTOP-LONG-COMPUTE-HOST", {}, 1, 2, 0.3, 620, true, false});
        sweep.sweepJobs.push_back({label, "slot 2", "DESKTOP-LONG-COMPUTE-HOST", "remote stalled 3 min",
                                  1, 2, 0.5, 1940, false, true});
    }
    payload->figures.push_back(std::move(sweep));
    canvas.setPayload(payload);
    const auto board = toolbar.handle();
    const int height = toolbar.preferredHeight(440);
    require(height > 65, "expanded board must reserve space for both assigned chunks and scrollbar");
    MoveWindow(board, 0, 0, 440, height, FALSE);
    toolbar.updateCoordinates();
    const auto scrollbar = FindWindowExW(board, nullptr, L"SCROLLBAR", nullptr);
    require(scrollbar && (GetWindowLongPtrW(scrollbar, GWL_STYLE) & WS_VISIBLE), "overflowing sweep cards expose a scrollbar");
    SCROLLINFO info{sizeof(info), SIF_RANGE | SIF_PAGE | SIF_POS};
    require(GetScrollInfo(scrollbar, SB_CTL, &info) && info.nMax > int(info.nPage), "all cards contribute to scrolling range");

    drag(board, {360, 32}, {70, 32});
    info.fMask = SIF_POS;
    require(GetScrollInfo(scrollbar, SB_CTL, &info) && info.nPos > 0, "dragging left must expose later jobs");
    drag(board, {70, 32}, {370, 32});
    require(GetScrollInfo(scrollbar, SB_CTL, &info) && info.nPos == 0, "dragging right must restore the first job");
    SendMessageW(board, WM_HSCROLL, SB_RIGHT, reinterpret_cast<LPARAM>(scrollbar));
    info.fMask = SIF_RANGE | SIF_PAGE | SIF_POS;
    require(GetScrollInfo(scrollbar, SB_CTL, &info) && info.nPos == info.nMax - int(info.nPage) + 1,
            "last job must be reachable without an overflow placeholder");
}


void checkDragModes(dsl::PlotCanvas& canvas, dsl::PlotDragToolbar& toolbar,
                    const dsl::Figure& figure) {
    const auto window = canvas.handle();
    const auto arrange = FindWindowExW(toolbar.handle(), nullptr, L"BUTTON", L"Move plots");
    const auto pan = FindWindowExW(toolbar.handle(), nullptr, L"BUTTON", L"Pan curves");
    require(arrange && pan, "plot drag toolbar buttons are missing");
    SendMessageW(arrange, BM_CLICK, 0, 0);
    require(SendMessageW(arrange, BM_GETCHECK, 0, 0) == BST_CHECKED
        && SendMessageW(pan, BM_GETCHECK, 0, 0) == BST_UNCHECKED,
        "Move plots must be the only selected tool");

    auto payload = std::make_shared<dsl::Payload>();
    payload->figures = {figure, figure};
    payload->figures[0].title = "First";
    payload->figures[1].title = "Second";
    canvas.setPayload(payload);
    canvas.setAxisLimits(0, dsl::AxisLimits{-3.0, 1.0, -1.0, 1.0});
    canvas.setAxisLimits(1, dsl::AxisLimits{-2.0, 2.0, -2.0, 2.0});
    SendMessageW(window, WM_PAINT, 0, 0);
    drag(window, {200, 150}, {600, 150});
    require(payload->figures[0].title == "Second" && payload->figures[1].title == "First",
            "Move plots did not rearrange panels from the background");
    auto axes = canvas.currentAxisPanels();
    require(axes[0].manual && axes[1].manual && axes[0].manual->xMin == -2.0
        && axes[1].manual->xMin == -3.0, "rearranging lost the panels' axis limits");

    SendMessageW(pan, BM_CLICK, 0, 0);
    require(canvas.backgroundDragMode() == dsl::PlotBackgroundDragMode::pan_curves
        && SendMessageW(pan, BM_GETCHECK, 0, 0) == BST_CHECKED
        && SendMessageW(arrange, BM_GETCHECK, 0, 0) == BST_UNCHECKED,
        "Pan curves did not exclusively activate its mode");
    SendMessageW(pan, BM_CLICK, 0, 0);
    require(SendMessageW(pan, BM_GETCHECK, 0, 0) == BST_CHECKED,
        "clicking the active tool must keep one mode selected");
    drag(window, {200, 150}, {600, 160});
    axes = canvas.currentAxisPanels();
    require(payload->figures[0].title == "Second" && axes[0].manual->xMin < -2.0
        && axes[1].manual->xMin == -3.0, "Pan curves moved a panel or the wrong axes");
    const auto pannedMinimum = axes[0].manual->xMin;

    // Borders retain their panel-reorder gesture even while Pan curves is active.
    drag(window, {10, 150}, {600, 150});
    axes = canvas.currentAxisPanels();
    require(payload->figures[0].title == "First" && axes[0].manual->xMin == -3.0
        && axes[1].manual->xMin == pannedMinimum,
        "border drag did not preserve panel order and panned limits");
    require(payload->figures[0].traces[0].x == figure.traces[0].x
        && payload->figures[1].traces[0].y == figure.traces[0].y,
        "display gestures mutated scientific samples");

    SendMessageW(window, WM_LBUTTONDOWN, MK_LBUTTON, MAKELPARAM(200, 150));
    SendMessageW(arrange, BM_CLICK, 0, 0);
    require(GetCapture() != window, "switching tools left a plot drag captured");
    require(canvas.backgroundDragMode() == dsl::PlotBackgroundDragMode::rearrange_panels,
        "toolbar did not restore Move plots");
    checkCursorSequence(window, {380, 20}, IDC_ARROW);
    SendMessageW(window, WM_LBUTTONDOWN, 0, MAKELPARAM(380, 20));
    SendMessageW(window, WM_LBUTTONUP, 0, MAKELPARAM(380, 20));
    require(payload->figures.size() == 1 && payload->figures[0].title == "Second"
        && canvas.currentAxisPanels()[0].manual->xMin == pannedMinimum,
        "close button did not remove just its panel and preserve remaining limits");
}

void renderToolbar(HWND toolbar, const std::filesystem::path& path, int width) {
    const int height = dsl::theme::metrics(toolbar).toolbarHeight
        + dsl::theme::metrics(toolbar).compactGap;
    MoveWindow(toolbar, 0, 0, width, height, FALSE);
    Gdiplus::Bitmap bitmap(width, height, PixelFormat32bppARGB);
    Gdiplus::Graphics graphics(&bitmap);
    const auto target = graphics.GetHDC();
    SendMessageW(toolbar, WM_PRINT, reinterpret_cast<WPARAM>(target), PRF_CLIENT | PRF_CHILDREN);
    graphics.ReleaseHDC(target);
    UINT count = 0, bytes = 0;
    Gdiplus::GetImageEncodersSize(&count, &bytes);
    std::vector<BYTE> storage(bytes);
    auto* encoders = reinterpret_cast<Gdiplus::ImageCodecInfo*>(storage.data());
    Gdiplus::GetImageEncoders(count, bytes, encoders);
    for (UINT index = 0; index < count; ++index) {
        if (wcscmp(encoders[index].MimeType, L"image/png") == 0) {
            require(bitmap.Save(path.c_str(), &encoders[index].Clsid) == Gdiplus::Ok,
                "toolbar preview could not be saved");
            return;
        }
    }
    throw std::runtime_error("PNG encoder is unavailable");
}

void checkCursorSequence(HWND window, POINT point, LPCWSTR cursor) {
    const auto expected = LoadCursorW(nullptr, cursor);
    move(window, point);
    require(GetCursor() == expected, "incorrect cursor after mouse movement");
    for (int step = 0; step < 16; ++step) {
        // Windows requests the cursor before delivering the next mouse move.
        // Check this intermediate state: checking only after the move hides flicker.
        const auto handled = SendMessageW(window, WM_SETCURSOR,
            reinterpret_cast<WPARAM>(window), MAKELPARAM(HTCLIENT, WM_MOUSEMOVE));
        require(GetCursor() == expected, "cursor changed between mouse moves");
        require(handled == TRUE, "canvas did not handle its client cursor");
        move(window, {point.x + step % 2, point.y});
        require(GetCursor() == expected, "cursor changed within the same region");
    }
}

}  // namespace

int wmain(int argc, wchar_t** argv) {
    ULONG_PTR token = 0;
    HWND parent = nullptr;
    const auto previousCursor = GetCursor();
    try {
        Gdiplus::GdiplusStartupInput input;
        require(Gdiplus::GdiplusStartup(&token, &input, nullptr) == Gdiplus::Ok,
                "GDI+ startup failed");
        const auto instance = GetModuleHandleW(nullptr);
        WNDCLASSW fixture{};
        fixture.lpfnWndProc = DefWindowProcW;
        fixture.hInstance = instance;
        fixture.hCursor = LoadCursorW(nullptr, IDC_ARROW);
        fixture.lpszClassName = L"DynSysLabPlotCursorTestFixture";
        require(RegisterClassW(&fixture) != 0, "fixture class registration failed");
        parent = CreateWindowExW(0, fixture.lpszClassName, L"", WS_OVERLAPPEDWINDOW,
            0, 0, 800, 600, nullptr, nullptr, instance, nullptr);
        require(parent != nullptr, "fixture window creation failed");
        dsl::theme::Fonts fonts;
        dsl::PlotCanvas canvas;
        require(dsl::PlotCanvas::registerClass(instance) && canvas.create(parent, fonts),
                "canvas creation failed");
        dsl::PlotDragToolbar toolbar;
        require(toolbar.create(parent, canvas, fonts), "plot drag toolbar creation failed");
        require(canvas.backgroundDragMode() == dsl::PlotBackgroundDragMode::rearrange_panels,
            "plot backgrounds must default to rearranging panels");
        const auto window = canvas.handle();
        MoveWindow(window, 0, 0, 800, 600, FALSE);
        auto payload = std::make_shared<dsl::Payload>();
        dsl::Figure figure;
        figure.kind = "time";
        figure.title = "Cursor regression";
        dsl::Trace trace;
        trace.x = {-1.0, 1.0};
        trace.y = {0.0, 0.0};
        figure.traces.push_back(trace);
        payload->figures.push_back(figure);
        canvas.setPayload(payload);
        canvas.setAxisLimits(0, dsl::AxisLimits{-1.0, 1.0, -1.0, 1.0});
        // Paint the real canvas into its hidden window to populate hit regions.
        SendMessageW(window, WM_PAINT, 0, 0);

        checkCursorSequence(window, {400, 150}, IDC_SIZEALL);
        checkCursorSequence(window, {2, 2}, IDC_ARROW);
        checkCursorSequence(window, {400, 20}, IDC_SIZEALL);
        checkCursorSequence(window, {780, 20}, IDC_ARROW);
        checkCursorSequence(window, {780, 580}, IDC_SIZENWSE);
        checkCursorSequence(window, {400, 150}, IDC_SIZEALL);

        // Find the rendered horizontal curve without coupling to axis margins.
        POINT curve{400, 200};
        for (; curve.y < 400; ++curve.y) {
            move(window, curve);
            if (GetCursor() == LoadCursorW(nullptr, IDC_ARROW)) break;
        }
        require(curve.y < 400, "curve hover did not select the pointer cursor");
        checkCursorSequence(window, curve, IDC_ARROW);
        checkCursorSequence(window, {400, 150}, IDC_SIZEALL);

        // Captured drags receive mouse moves without WM_SETCURSOR.
        toolbar.setMode(dsl::PlotBackgroundDragMode::pan_curves);
        checkCursorSequence(window, {780, 20}, IDC_ARROW);
        SendMessageW(window, WM_LBUTTONDOWN, MK_LBUTTON, MAKELPARAM(400, 150));
        move(window, {405, 155});
        require(GetCursor() == LoadCursorW(nullptr, IDC_SIZEALL),
                "pan drag lost the move cursor");
        require(canvas.currentAxisPanels().front().manual->xMin < -1.0,
                "background drag no longer pans the plot");
        SendMessageW(window, WM_LBUTTONUP, 0, MAKELPARAM(405, 155));
        checkCursorSequence(window, {2, 2}, IDC_ARROW);

        // Non-client cursor handling must still reach Windows.
        SetCursor(LoadCursorW(nullptr, IDC_SIZEALL));
        SendMessageW(window, WM_SETCURSOR, reinterpret_cast<WPARAM>(window),
                     MAKELPARAM(HTCAPTION, WM_MOUSEMOVE));
        require(GetCursor() == LoadCursorW(nullptr, IDC_ARROW),
                "non-client cursor handling was swallowed");

        checkDragModes(canvas, toolbar, figure);
        if (argc > 1) {
            const std::filesystem::path directory(argv[1]);
            std::filesystem::create_directories(directory);
            for (int width : {420, 760}) {
                toolbar.setMode(dsl::PlotBackgroundDragMode::rearrange_panels);
                renderToolbar(toolbar.handle(), directory /
                    ("move-plots-" + std::to_string(width) + ".png"), width);
                toolbar.setMode(dsl::PlotBackgroundDragMode::pan_curves);
                renderToolbar(toolbar.handle(), directory /
                    ("pan-curves-" + std::to_string(width) + ".png"), width);
            }
        }

        checkSweepCaptureDuringPan(canvas);
        checkSweepBoardDrag(canvas, toolbar);
        checkSweepVolume();
        DestroyWindow(parent); parent = nullptr;
        SetCursor(previousCursor);
        Gdiplus::GdiplusShutdown(token); token = 0;
        std::cout << "dynsyslab_plot_cursor_tests: PASS\n";
        return 0;
    } catch (const std::exception& error) {
        if (parent) DestroyWindow(parent);
        SetCursor(previousCursor);
        if (token) Gdiplus::GdiplusShutdown(token);
        std::cerr << "dynsyslab_plot_cursor_tests: FAIL: " << error.what() << '\n';
        return 1;
    }
}
