#include "dynsyslab_viewer/SweepFigure.hpp"
#include "dynsyslab_viewer/PlotCanvas.hpp"
#include "dynsyslab_viewer/PlotDragToolbar.hpp"
#include "../src/SweepLod.hpp"
#include "../src/Sweep3D.hpp"
#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/SweepPointIndex.hpp>
#include <cmath>
#include "../src/SweepPlot.hpp"
#include "../src/SweepBoard.hpp"

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <stdexcept>

namespace {

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

void checkSweepLegendDrag() {
    dsl::Figure figure{"sweep_bifurcation"};
    figure.sweep().sweepModes.resize(2);
    figure.sweep().sweepModes.front().name = "Sweep";
    figure.sweep().sweepModes.back().name = "Address";
    auto& provenance = figure.sweep().sweepModes.front();
    for (std::size_t index = 0; index < 30; ++index) {
        provenance.legend.push_back(index);
        provenance.labels.push_back("Sweep with a distinctive full label " + std::to_string(index + 1));
        provenance.colors.push_back("#357AA0");
    }
    dsl::SweepPlot plot;
    plot.load(figure, "legend");
    Gdiplus::Bitmap image(800, 600, PixelFormat32bppARGB);
    Gdiplus::Graphics graphics(&image);
    plot.paint(graphics, nullptr, 0, {0, 0, 800, 600}, true);
    POINT inside{400, 0};
    while (inside.y < 110 && plot.pointer(inside) != dsl::gesture::Pointer::width) ++inside.y;
    require(inside.y < 110, "overflow provenance legend offers a horizontal drag");
    const auto view = plot.view();
    require(plot.pointerDown(inside, false) && plot.dragging(), "legend drag captures the pointer");
    const POINT moved{inside.x - 170, inside.y};
    require(plot.pointerMove(moved) && plot.pointerUp(moved) && !plot.dragging(),
        "dragging changes the legend offset and releases the pointer");
    require(view.x0 == plot.view().x0 && view.x1 == plot.view().x1, "legend drag does not pan the plot");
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
    require(damping.axes.front().path == "system.parameters.damping_n_m_s"
        && frequency.axes.at(frequency.selected).path == "system.driver.frequency_hz",
        "pendulum starts on damping and can explicitly switch to drive frequency");
    const dsl::SweepVolumeSource frequencyHorizontal{root, "cross", "system.driver.frequency_hz",
        1.0, {}, source.wrapPeriod, 0};
    const auto amplitude = dsl::readSweepVolume(frequencyHorizontal, 1);
    require(amplitude.axes.size() == 2
        && amplitude.axes.at(amplitude.selected).path == "system.driver.amplitude"
        && amplitude.anchorDepth && amplitude.samples.size() == 2
        && amplitude.sheets.size() == 2 && amplitude.sheets.back().perpendicular,
        "a frequency sweep allows drive amplitude as depth and includes the crossing amplitude sheet");
    index.recordSettings("generic", "duffing", R"({"system":{"name":"duffing",
        "parameters":{"stiffness":1.2},"driver":{"frequency_hz":0.16}},
        "axes":[["system.driver.amplitude",1.0]],"section":{"sampling":"stroboscopic"}})");
    const auto generic = dsl::readSweepVolume({root, "generic", "system.driver.amplitude"}, 0);
    require(generic.axes.size() == 2 && generic.axes.front().path == "system.parameters.stiffness"
        && generic.axes.back().path == "system.driver.frequency_hz",
        "other systems prefer a physical parameter without removing the driver from the cycle");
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
        && section.selected == dsl::kSweepSection && damping.anchorDepth == 0.75,
        "the cylindrical section holds damping and frequency fixed");
    const auto low = dsl::sweepCylinderPoint(1.2, -section.wrapPeriod / 2, section.wrapPeriod, 1.0);
    const auto high = dsl::sweepCylinderPoint(1.2, section.wrapPeriod / 2, section.wrapPeriod, 1.0);
    require(low.x == high.x && low.y == high.y && std::abs(low.z - high.z) < 1e-12,
        "wrapped endpoints meet at the same cylinder seam");
    require(dsl::sweepCylinderRadius(0, 0, 0.8) > 0 && dsl::sweepCylinderRadius(0.75, 0, 0.8) < 1.0
        && dsl::sweepCylinderRadius(0.8, 0, 0.8) == 1.0, "nested cylinder radii increase with damping");
    dsl::Figure figure{"sweep_bifurcation"};
    auto volumeSource = std::make_shared<dsl::SweepVolumeSource>(source);
    volumeSource->initialAxes = {{damping.axes.at(0), 0.75, {{0.75, {}}, {0.8, {}}}},
        {damping.axes.at(1), 0.15915494309189535, {}}};
    figure.sweep().sweepVolumeSource = std::move(volumeSource);
    figure.sweep().sweepWrapPeriod = section.wrapPeriod;
    figure.sweep().sweepAccumulation = 1.2;
    figure.sweep().sweepClock = {1.0, 1.1, 1.2};
    dsl::SweepPlot plot;
    plot.load(figure, {});
    require(plot.circleAvailable() && !plot.spatialSweepShown(), "wrapped plots open in their real domain");
    Gdiplus::Bitmap preview(800, 600, PixelFormat32bppARGB);
    Gdiplus::Graphics graphics(&preview);
    plot.paint(graphics, nullptr, 0, {0, 0, 800, 600}, true);
    {
        auto makeRun = [](std::string id, int priority) {
            dsl::SweepFigure::SweepRun run;
            run.label = run.sweepId = std::move(id); run.priority = priority;
            return run;
        };
        const std::vector<dsl::SweepFigure::SweepRun> runs{makeRun("Low", -10), makeRun("High", 10), makeRun("Normal", 0)};
        std::vector<dsl::SweepFigure::SweepJob> jobs(11);
        for (auto& job : jobs) job.sweepId = "High";
        const auto compact = dsl::sweepboard::boardSize(graphics, runs, jobs, true, 1, true);
        const auto exportSize = dsl::sweepboard::boardSize(graphics, runs, jobs, true, 1);
        require(compact.height < exportSize.height, "individual chunk scroll keeps the board compact");
        const auto hit = dsl::sweepboard::boardCardAt(graphics, runs, jobs, {10, 22}, 1, true);
        require(hit && hit->index == 1 && hit->hiddenRows == 9 && hit->onTitle, "highest tier comes first and its chunk list scrolls");
        require(dsl::sweepboard::boardPriorityAt(graphics, runs, jobs, compact.width-1, 1, 0)
            == dsl::sweepboard::PriorityLevel::low, "rightmost drop area has low priority");
        // The passes of one refinement are one card; its "<" and ">" marks page through them.
        const std::vector<dsl::SweepFigure::SweepRun> passes{makeRun("fine refinement \xc2\xb7 Pass 1", 0),
            makeRun("fine refinement \xc2\xb7 Pass 2", 0), makeRun("fine refinement \xc2\xb7 Pass 3", 0)};
        const auto grouped = dsl::sweepboard::boardSize(graphics, passes, {}, true, 1, true);
        const auto single = dsl::sweepboard::boardSize(graphics, {passes.front()}, {}, true, 1, true);
        require(grouped.width < 2 * single.width, "the passes of a refinement share one card");
        float left = 0;   // the normal tier starts after the empty high tier's drop area
        while (left < 600 && !dsl::sweepboard::boardCardAt(graphics, passes, {}, {left, 22}, 1, true)) ++left;
        const auto first = dsl::sweepboard::boardCardAt(graphics, passes, {}, {left + 4, 22}, 1, true);
        require(first && first->index == 0 && first->members == 3 && first->pageDelta == 0, "the card starts on the first pass");
        float markX = 0;
        for (float x = left; x < 900; ++x) {
            const auto probe = dsl::sweepboard::boardCardAt(graphics, passes, {}, {x, 22}, 1, true);
            if (!probe) break;
            if (probe->pageDelta == 1) markX = x;
        }
        require(markX > 0, "the card has a '>' mark");
        const auto next = dsl::sweepboard::boardCardAt(graphics, passes, {}, {markX, 22}, 1, true);
        dsl::sweepboard::flipCardPage(next->group, next->members, next->pageDelta);
        const auto second = dsl::sweepboard::boardCardAt(graphics, passes, {}, {left + 4, 22}, 1, true);
        require(second && second->index == 1, "'>' shows the next pass");
        dsl::sweepboard::flipCardPage(next->group, next->members, -1);
        dsl::sweepboard::flipCardPage(next->group, next->members, -1);
        const auto wrapped = dsl::sweepboard::boardCardAt(graphics, passes, {}, {left + 4, 22}, 1, true);
        require(wrapped && wrapped->index == 2, "'<' wraps to the last pass");
    }
    const auto buttons = plot.toolbarTooltips();
    const std::wstring prefixes[]{L"Reset view", L"Back", L"Box zoom", L"Log distance",
        L"Psi-clock", L"Domain", L"2D / 3D"};
    require(buttons.size() >= std::size(prefixes), "all requested view controls are available");
    for (std::size_t i = 0; i < std::size(prefixes); ++i)
        require(buttons[i].second.rfind(prefixes[i], 0) == 0, "sweep view button order follows the toolbar");

    figure.sweep().sweepRefinementSource = "anchor";
    const auto plotTop = [&](std::optional<dsl::SweepView> viewport = {}) {
        plot.load(figure, {});
        if (viewport) plot.setView(*viewport);
        require(plot.togglePointSelection(), "point selection can locate the plot bounds");
        plot.paint(graphics, nullptr, 0, {0, 0, 800, 600}, true);
        for (LONG y = 0; y < 600; ++y)
            if (plot.pointer({400, y}) == dsl::gesture::Pointer::box) return y;
        throw std::runtime_error("sweep plot is missing below the coverage tracks");
    };
    const auto emptyTop = plotTop();
    const auto addTrack = [&](const char* label, double left, double right) {
        dsl::SweepFigure::SweepRun run;
        run.label = run.sweepId = label;
        run.x0 = left;
        run.x1 = right;
        figure.sweep().sweepRuns.push_back(std::move(run));
    };
    addTrack("left", 0.15, 0.40);
    addTrack("right", 0.40, 0.80);
    const auto sharedTop = plotTop();
    require(sharedTop == emptyTop, "the live plot stays in place when job tracks appear");
    addTrack("overlap", 0.35, 0.75);
    require(plotTop() == sharedTop, "overlapping ranges share one row when their labels fit");
    figure.sweep().sweepRuns.clear();
    addTrack("full width", 0.05, 0.95);
    addTrack("left 1", 0.20, 0.40);
    addTrack("left 2", 0.20, 0.40);
    addTrack("right 1", 0.40, 0.80);
    addTrack("right 2", 0.40, 0.80);
    addTrack("right 3", 0.40, 0.80);
    require(plotTop() == sharedTop, "the six overlapping jobs in a full diagram fit one row");
    for (int repeat = 0; repeat < 6; ++repeat)
        addTrack("additional lengthy parameter sweep across the right cluster", 0.55, 0.80);
    require(plotTop() == sharedTop, "additional job tracks fit above the fixed plot bounds");
    require(plotTop(dsl::SweepView{0.22, 0.38, -1, 1}) == sharedTop,
        "zooming does not reposition the live plot bounds");
    plot.toggleCircleDomain();
    require(plot.spatialSweepShown() && plot.circleDomain() && !plot.volumeShown(), "circular sections keep the 2D mode");
    const auto tool = [&](const std::wstring& prefix) -> std::optional<RECT> {
        for (const auto& [rect, name] : plot.toolbarTooltips())
            if (name.find(prefix) != std::wstring::npos) return rect;
        return {};
    };
    const auto clickTool = [&](const std::wstring& prefix) {
        const auto rect = tool(prefix);
        if (!rect) throw std::runtime_error("Missing sweep toolbar action " + std::string(prefix.begin(), prefix.end()));
        require(plot.pointerDown({(rect->left+rect->right)/2, (rect->top+rect->bottom)/2}, false),
            "the sweep toolbar action is clickable");
    };
    plot.paint(graphics, nullptr, 0, {0, 0, 800, 600}, true);
    clickTool(L"2D / 3D");
    require(plot.circleDomain() && plot.circleAvailable() && plot.volumeShown(),
        "turning on depth keeps the circular domain while additional sheets load");
    plot.paint(graphics, nullptr, 0, {0, 0, 800, 600}, true);
    require(tool(L"Damping").has_value(), "damping is labeled before any 3D index load finishes");
    clickTool(L"Damping");
    plot.paint(graphics, nullptr, 0, {0, 0, 800, 600}, true);
    require(plot.circleDomain() && tool(L"Driving angular frequency"),
        "switching to frequency keeps the circular domain");
    clickTool(L"Align along Z");
    clickTool(L"Restore the default");
    require(dsl::sweepCylinderRadius(-1, -1, 1) < dsl::sweepCylinderRadius(0, -1, 1)
        && dsl::sweepCylinderRadius(0, -1, 1) < dsl::sweepCylinderRadius(1, -1, 1),
        "distinct signed values remain distinct radii");

    figure.sweep().sweepVolumeSource.reset();
    figure.sweep().sweepRuns.resize(1);
    auto curves = std::make_shared<dsl::SweepFigure::SweepCurves>();
    curves->series.push_back({{0.2, 0.8}, {0.25, 0.5}, {}, 2});
    figure.sweep().sweepCurves = curves;
    figure.sweep().showSweepCurves = true;
    dsl::SweepPlot flat;
    flat.load(figure, "periodic layout");
    flat.toggleRuns();
    flat.load(figure, "another sheet");
    require(flat.runsOpen(), "the user's expanded job board stays open across sheet loads");
    require(flat.setCurveSearchBusy(true), "the active sheet gets a busy clock");
    flat.paint(graphics, nullptr, 0, {0, 0, 800, 600}, true);
    const auto clock = flat.curveSearchClockBounds();
    require(clock && clock->right - clock->left <= 20 && clock->bottom - clock->top <= 20,
        "clock animation stays within the Find curves icon");
    flat.pointerDown({(clock->left + clock->right) / 2, (clock->top + clock->bottom) / 2}, false);
    require(!flat.takeCurveSearchRequest(), "a busy button cannot submit another search");
    require(flat.setCurveSearchBusy(false) && !flat.curveSearchClockBounds(),
        "completion clears the clock");
    require(flat.togglePointSelection(), "point selection can locate the flat plot bounds");
    const auto verticalBounds = [&](float width) {
        flat.paint(graphics, nullptr, 0, {0, 0, width, 600}, true);
        LONG top = 600, bottom = 0;
        for (LONG y = 0; y < 600; ++y) {
            if (flat.pointer({LONG(width / 2), y}) != dsl::gesture::Pointer::box) continue;
            top = std::min(top, y);
            bottom = y;
        }
        require(top < bottom, "the flat plot is visible");
        return std::pair{top, bottom};
    };
    for (float width : {800.f, 390.f}) {
        const auto visible = verticalBounds(width);
        const auto toolbar = flat.toolbarTooltips();
        const auto button = std::find_if(toolbar.begin(), toolbar.end(), [](const auto& item) {
            return item.second.rfind(L"P-curves", 0) == 0;
        });
        require(button != toolbar.end(), "the P-curve toggle is available");
        const auto rect = button->first;
        const POINT position{(rect.left + rect.right) / 2, (rect.top + rect.bottom) / 2};
        require(flat.pointerDown(position, false), "the P-curve toggle is clickable");
        require(verticalBounds(width) == visible, "hiding P-curves preserves both plot edges");
        require(flat.pointerDown(position, false), "P-curves can be shown again");
        require(verticalBounds(width) == visible, "showing P-curves preserves both plot edges");
    }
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
    // Three orbits whose chunk reports when the UI thread reads it.
    const auto sweepData = [&](const char* identity) {
        auto data = std::make_shared<dsl::SweepLodData>();
        data->add({dsl::SweepSamples::open({identity, {{1.0, 0, 4, 0, 0}, {1.5, 4, 4, 1, 0}, {2.0, 8, 4, 2, 0}}, 6.283185307179586,
            [visitedOnUi, ui] {
                if (GetCurrentThreadId() == ui) visitedOnUi->store(true);
                return std::vector<double>(12, 0.25);
            }, false}), {}});
        return data;
    };
    auto payload = std::make_shared<dsl::Payload>();
    payload->source = "sweep capture regression";
    payload->view = "sweep_composite";
    dsl::Figure figure{"sweep_bifurcation"};
    figure.sweep().sweepData = sweepData("capture-regression");
    figure.sweep().sweepRefinementSource = "registered-test-sweep";
    figure.sweep().sweepRefinementSlice = 0.75;
    figure.sweep().sweepWrapPeriod = 6.283185307179586;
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
    SendMessageW(window, WM_KEYDOWN, 'S', 0);
    SendMessageW(window, WM_LBUTTONDOWN, MK_LBUTTON, MAKELPARAM(520, 260));
    SendMessageW(window, WM_LBUTTONUP, 0, MAKELPARAM(523, 260));
    require(!canvas.takeSweepSelection() &&
        canvas.shownSweepPlot()->statusContext().find(L"too narrow") != std::wstring::npos,
        "a narrow sweep drag reports why it could not open the submission form");
    SendMessageW(window, WM_LBUTTONDOWN, MK_LBUTTON, MAKELPARAM(520, 260));
    move(window, {310, 260});
    SendMessageW(window, WM_RBUTTONDOWN, MK_RBUTTON | MK_LBUTTON, MAKELPARAM(310, 260));
    SendMessageW(window, WM_LBUTTONUP, 0, MAKELPARAM(310, 260));
    require(!canvas.takeSweepSelection() && !canvas.shownSweepPlot()->dragging() &&
        canvas.shownSweepPlot()->statusContext().find(L"canceled") != std::wstring::npos,
        "right mouse down cancels a captured sweep drag and its later left release");
    SendMessageW(window, WM_LBUTTONDOWN, MK_LBUTTON, MAKELPARAM(520, 260));
    move(window, {310, 260});
    SendMessageW(window, WM_LBUTTONUP, 0, MAKELPARAM(310, 260));
    const auto range = canvas.takeSweepSelection();
    require(range && range->source == "registered-test-sweep" && range->slice == 0.75
        && range->first < range->last, "horizontal reverse drag selects ordered coordinates and the current slice");
    require(!canvas.takeSweepSelection(), "one gesture submits at most one range");
    require(canvas.shownSweepPlot()->togglePointSelection(), "a wrapped flat sweep accepts point selection");
    SendMessageW(window, WM_LBUTTONDOWN, MK_LBUTTON, MAKELPARAM(420, 260));
    require(!canvas.takePointSelection(), "mouse down waits to distinguish a click from a drag");
    SendMessageW(window, WM_LBUTTONUP, 0, MAKELPARAM(420, 260));
    const auto point = canvas.takePointSelection();
    require(point && point->source == "registered-test-sweep" && point->slice == 0.75
        && std::isfinite(point->parameter) && std::isfinite(point->ordinate),
        "a point click carries the selected parameter, ordinate and slice to the trajectory window");
    require(!canvas.takePointSelection(), "one point click opens one trajectory");
    SendMessageW(window, WM_LBUTTONDOWN, MK_LBUTTON, MAKELPARAM(420, 240));
    move(window, {470, 275});
    const auto live = canvas.takePointSelection();
    require(live && !live->rangeStart && live->parameter > point->parameter && live->ordinate == point->ordinate,
        "a plain drag of the line moves the trajectory with it, on the same attractor");
    SendMessageW(window, WM_LBUTTONUP, 0, MAKELPARAM(420, 240));
    const auto back = canvas.takePointSelection();
    require(back && !back->rangeStart && back->parameter == point->parameter, "and selects one parameter, never a range");
    SendMessageW(window, WM_LBUTTONDOWN, MK_LBUTTON | MK_SHIFT, MAKELPARAM(420, 260));
    move(window, {550, 275});
    require(!canvas.takePointSelection(), "a Shift drag only draws a range and does not start a solve");
    SendMessageW(window, WM_LBUTTONUP, 0, MAKELPARAM(575, 275));
    const auto movie = canvas.takePointSelection();
    require(movie && movie->rangeStart && *movie->rangeStart < movie->parameter
        && movie->ordinate == point->ordinate, "completed drag keeps its endpoints and initial ordinate");
    auto* shown = canvas.shownSweepPlot();
    require(!shown->restorePointSelection(*movie), "unchanged selection needs no repaint");
    shown->clearPointMarker();
    auto otherSheet = *movie;
    otherSheet.slice = 0.6;
    require(!shown->restorePointSelection(otherSheet), "a trajectory marker never crosses sheets");
    require(shown->restorePointSelection(*movie), "a live refresh can restore the displayed movie range");
    shown->clearPointMarker();
    require(shown->togglePointSelection(), "point tool can be switched off");
    SendMessageW(window, WM_LBUTTONDOWN, MK_LBUTTON, MAKELPARAM(4, 6));
    SendMessageW(window, WM_LBUTTONUP, 0, MAKELPARAM(4, 6));
    require(canvas.shownSweepPlot() != nullptr, "clicking the sweep margin preserves the live controls");
    auto savedSweep = canvas.captureState();
    savedSweep.composed = true;
    canvas.restoreState(std::move(savedSweep));
    require(canvas.shownSweepPlot() != nullptr, "a composed workspace with one sweep restores its live controls");
    auto composed = std::make_shared<dsl::Payload>(*payload);
    composed->source = "composed sweep capture regression";
    composed->view = "workspace";
    composed->figures.push_back(payload->figures.front());
    composed->figures.back().sweep().sweepData = sweepData("composed-regression");
    canvas.setPayload(composed);
    SendMessageW(window, WM_PAINT, 0, 0);
    require(!visitedOnUi->load(), "a sweep card in a composed workspace must render off the UI thread");

    dsl::SweepPlot plot;
    dsl::Figure wrapped{"sweep_bifurcation"};
    constexpr double pi = 3.14159265358979323846;
    wrapped.sweep().sweepWrapPeriod = 2 * pi;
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
    sweep.sweep().sweepRunsOpen = true;
    for (int i = 0; i < 9; ++i) {
        const auto label = "Pendulum sweep " + std::to_string(i) + std::string(i * 3, 'W');
        sweep.sweep().sweepRuns.push_back({label, {}, 0.4, 92500, 1, 2, 2, 2, label});
        sweep.sweep().sweepJobs.push_back({label, "slot 1", "DESKTOP-LONG-COMPUTE-HOST", {}, 1, 2, 0.3, 620, true, false});
        sweep.sweep().sweepJobs.push_back({label, "slot 2", "DESKTOP-LONG-COMPUTE-HOST", "remote stalled 3 min",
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


// Dragging inside a plot moves its curves; dragging its border or title moves the panel.
void checkPanelDrags(dsl::PlotCanvas& canvas, const dsl::Figure& figure) {
    const auto window = canvas.handle();
    auto payload = std::make_shared<dsl::Payload>();
    payload->figures = {figure, figure};
    payload->figures[0].title = "First";
    payload->figures[1].title = "Second";
    canvas.setPayload(payload);
    canvas.setAxisLimits(0, dsl::AxisLimits{-2.0, 2.0, -2.0, 2.0});
    canvas.setAxisLimits(1, dsl::AxisLimits{-3.0, 1.0, -1.0, 1.0});
    SendMessageW(window, WM_PAINT, 0, 0);
    drag(window, {200, 150}, {600, 160});
    auto axes = canvas.currentAxisPanels();
    require(payload->figures[0].title == "First" && axes[0].manual->xMin < -2.0
        && axes[1].manual->xMin == -3.0, "a background drag moved a panel or the wrong axes");
    const auto pannedMinimum = axes[0].manual->xMin;
    drag(window, {10, 150}, {600, 150});
    axes = canvas.currentAxisPanels();
    require(payload->figures[0].title == "Second" && axes[0].manual->xMin == -3.0
        && axes[1].manual->xMin == pannedMinimum,
        "border drag did not preserve panel order and panned limits");
    require(payload->figures[0].traces[0].x == figure.traces[0].x
        && payload->figures[1].traces[0].y == figure.traces[0].y,
        "display gestures mutated scientific samples");
    checkCursorSequence(window, {380, 20}, IDC_ARROW);
    SendMessageW(window, WM_LBUTTONDOWN, 0, MAKELPARAM(380, 20));
    SendMessageW(window, WM_LBUTTONUP, 0, MAKELPARAM(380, 20));
    require(payload->figures.size() == 1 && payload->figures[0].title == "First"
        && canvas.currentAxisPanels()[0].manual->xMin == pannedMinimum,
        "close button did not remove just its panel and preserve remaining limits");
}

// The mouse marks the eigenvalue it would select, and nothing once it leaves.
void checkEigenvalueHover(dsl::PlotCanvas& canvas) {
    auto payload = std::make_shared<dsl::Payload>();
    payload->layout = "eigenpairs";
    dsl::Figure spectrum;
    spectrum.kind = "spectrum";
    dsl::Trace points;
    points.marker = true; points.lineStyle = "none";
    points.x = {-1, 1}; points.y = {0, 0};
    points.selectionIds = {0, 1}; points.selectedPoints = {false, false};
    spectrum.traces.push_back(points);
    payload->figures.push_back(spectrum);
    canvas.setPayload(payload);
    canvas.setAxisLimits(0, dsl::AxisLimits{-2, 2, -2, 2});
    const auto window = canvas.handle();
    SendMessageW(window, WM_PAINT, 0, 0);
    std::vector<int> found;
    for (int y = 40; y < 560; y += 6) for (int x = 40; x < 760; x += 6) {
        move(window, {x, y});
        const int id = canvas.hoveredEigenvalue();
        if (id >= 0 && std::find(found.begin(), found.end(), id) == found.end()) found.push_back(id);
    }
    std::sort(found.begin(), found.end());
    require(found == std::vector<int>({0, 1}), "the mouse did not mark both eigenvalues");
    SendMessageW(window, WM_MOUSELEAVE, 0, 0);
    require(canvas.hoveredEigenvalue() < 0, "a mark was left behind");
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


// Ctrl is auto-adhere: Select point while held, the line snapping to a mark with hysteresis; Select point off clears the line.
void checkSweepAdhere() {
    dsl::Figure figure{"sweep_bifurcation"};
    figure.sweep().sweepModes.resize(1);
    figure.sweep().sweepModes.front().name = "Sweep";
    figure.sweep().sweepRefinementSource = "adhere-sweep";
    figure.sweep().sweepWrapPeriod = 6.283185307179586;
    dsl::SweepFigure::SweepCascade cascade;
    cascade.flips = {1.0, 1.5};
    figure.sweep().sweepCascade = cascade;
    dsl::Trace trace;
    trace.x = {0.5, 2.0};
    trace.y = {0.0, 1.0};
    figure.traces.push_back(trace);
    dsl::SweepPlot plot;
    plot.load(figure, "adhere");
    Gdiplus::Bitmap image(800, 600, PixelFormat32bppARGB);
    Gdiplus::Graphics graphics(&image);
    plot.paint(graphics, nullptr, 0, {0, 0, 800, 600}, true);
    require(!plot.setAdhere(true), "without Select point, Ctrl is the selection of components");
    require(plot.togglePointSelection() && plot.setAdhere(true) && plot.adhering(), "Ctrl starts auto-adhere");
    const auto view = plot.view();
    // Pixel of parameter 1.0 from the plot's own view: find it by scanning for the snap.
    POINT at{0, 300};
    std::optional<double> hit;
    for (at.x = 60; at.x < 780 && !hit; ++at.x) { plot.pointerMove(at); hit = plot.snapped(); }
    require(hit && *hit == 1.0, "the line snaps to the nearest mark");
    const LONG snappedAt = at.x - 1;
    plot.pointerMove({snappedAt + 12, 300});
    require(plot.snapped() && *plot.snapped() == 1.0, "the snap holds within the release distance");
    plot.pointerMove({snappedAt + 40, 300});
    require(!plot.snapped(), "the snap lets go far from the mark");
    require(view.x0 == plot.view().x0, "auto-adhere never moves the view");
    plot.pointerMove({snappedAt, 300});
    require(plot.pointerDown({snappedAt, 300}, false) && plot.pointerUp({snappedAt, 300}), "Ctrl click selects");
    auto selected = plot.takePointSelection();
    require(selected && selected->parameter == 1.0, "the click selects the snapped parameter");
    require(plot.setAdhere(false) && !plot.adhering(), "releasing Ctrl ends auto-adhere");

    // The line itself: an open hand over it, a closed one while held. Ctrl snaps it before the drag and during it.
    const auto parameterAt = [&](LONG x) { plot.pointerMove({x, 300}); (void)plot.takePointSelection(); return plot.marker(); };
    LONG onLine = snappedAt;   // the snap holds a few pixels before the line itself
    while (onLine < snappedAt + 30 && plot.pointer({onLine, 300}) != dsl::gesture::Pointer::openHand) ++onLine;
    require(plot.pointer({onLine, 300}) == dsl::gesture::Pointer::openHand, "the hand is open over the line");
    require(plot.pointerDown({onLine, 300}, false), "the line is taken");
    require(plot.pointer({onLine, 300}) == dsl::gesture::Pointer::closedHand, "and closes when it is held");
    const auto away = parameterAt(snappedAt + 60);
    const auto close = parameterAt(snappedAt + 5);
    require(away && close && *away != 1.0 && *close != 1.0, "without Ctrl the line follows the mouse");
    require(plot.setAdhere(true) && plot.marker() == 1.0, "Ctrl during a drag snaps the line at once");
    require(plot.takePointSelection()->parameter == 1.0, "and takes the trajectory with it");
    require(plot.setAdhere(false) && plot.marker() == close, "without Ctrl it is under the mouse again");
    plot.setAdhere(true);
    require(plot.pointerUp({snappedAt + 5, 300}) && plot.takePointSelection()->parameter == 1.0, "the end of the drag is snapped too");
    require(plot.pointerDown({snappedAt, 300}, true), "Ctrl held before the drag takes the line");
    require(*parameterAt(snappedAt + 60) != 1.0 && parameterAt(snappedAt + 5) == 1.0, "and snaps it on the way");
    plot.pointerUp({snappedAt + 5, 300});
    (void)plot.takePointSelection();
    plot.setAdhere(false);
    require(plot.togglePointSelection(), "Select point can be switched off");
    require(plot.takePointSelectionClosed(), "switching Select point off closes the trajectory pane");
    require(!plot.takePointSelection(), "switching Select point off leaves no selection");
}

// The Λ strip shares the parameter axis: a wheel step in it zooms x only, a drag pans x only, and the missing-exponent
// note asks for the back-fill.
void checkSweepLyapunov() {
    dsl::Figure figure{"sweep_bifurcation"};
    figure.sweep().sweepModes.resize(1);
    figure.sweep().sweepModes.front().name = "Sweep";
    figure.sweep().sweepRefinementSource = "lyapunov-sweep";
    dsl::Trace trace;
    trace.x = {0.5, 2.0};
    trace.y = {0.0, 1.0};
    figure.traces.push_back(trace);
    auto data = std::make_shared<dsl::SweepFigure::SweepLyapunov>();
    for (int i = 0; i < 400; ++i) { data->x.push_back(0.5 + 1.5 * i / 399.0); data->y.push_back(float(std::sin(i * 0.05) - 0.3)); }
    data->missing = 7; data->total = 407;
    figure.sweep().sweepLyapunov = data;
    dsl::SweepPlot plot;
    plot.load(figure, "lyapunov");
    Gdiplus::Bitmap image(800, 600, PixelFormat32bppARGB);
    Gdiplus::Graphics graphics(&image);
    plot.paint(graphics, nullptr, 0, {0, 0, 800, 600}, true);
    require(!plot.lyapunovShown(), "the strip is off until asked for");
    plot.setLyapunovShown(true);
    plot.paint(graphics, nullptr, 0, {0, 0, 800, 600}, true);
    const auto before = plot.view();
    require(plot.wheel({400, 560}, 120, false, false), "a wheel step in the strip is taken");
    const auto zoomed = plot.view();
    require(zoomed.x1 - zoomed.x0 < before.x1 - before.x0, "the wheel in the strip zooms the shared parameter axis");
    require(zoomed.y0 == before.y0 && zoomed.y1 == before.y1, "the strip never changes the value axis");
    require(plot.pointerDown({400, 560}, false) && plot.pointerMove({300, 580}) && plot.pointerUp({300, 580}), "a drag in the strip pans");
    require(plot.view().y0 == before.y0 && plot.view().x0 != zoomed.x0, "the drag moved x only");
    plot.paint(graphics, nullptr, 0, {0, 0, 800, 600}, true);
    // The note sits above the strip at its left; clicking it requests the back-fill once.
    require(plot.pointerDown({110, 410}, false), "the note takes the click");
    plot.pointerUp({110, 410});
    require(plot.takeLyapunovBackfill() && !plot.takeLyapunovBackfill(), "clicking the note requests the back-fill once");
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

        checkPanelDrags(canvas, figure);
        checkEigenvalueHover(canvas);
        canvas.setPayload(payload);
        if (argc > 1) {
            const std::filesystem::path directory(argv[1]);
            std::filesystem::create_directories(directory);
            for (int width : {420, 760}) {
                toolbar.updateCoordinates();
                renderToolbar(toolbar.handle(), directory / ("toolbar-" + std::to_string(width) + ".png"), width);
            }
        }

        checkSweepCaptureDuringPan(canvas);
        checkSweepBoardDrag(canvas, toolbar);
        checkSweepLegendDrag();
        checkSweepAdhere();
        checkSweepLyapunov();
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
