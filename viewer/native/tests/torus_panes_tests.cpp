// The panes of a picked sweep point: what the legend's options show, the section plane's pointer, equal framing.
//   dynsyslab_torus_panes_tests                                           the checks
//   dynsyslab_torus_panes_tests ROOT SOURCE PARAMETER ORDINATE FOLDER     times a real point (base, stored, with every option)
//                                                                         and writes the three panes as PNG
#include "../src/SectionPlot.hpp"
#include "../src/TorusLegend.hpp"
#include "../src/TorusOrbitStyle.hpp"
#include "../src/TrajectoryTorusSection.hpp"
#include "dynsyslab_viewer/Plot3D.hpp"
#include "dynsyslab_viewer/Theme.hpp"
#include "../src/Plot3DDrawing.hpp"

#include <dynsyslab/workflow/Sweep.hpp>

#include <windows.h>
#include <gdiplus.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
namespace json = dynsyslab::core::json;

void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }

json::Value grid(double centre, double rate) {
    json::Value::Array states;
    for (int i = 0; i <= 128; ++i) {
        const double t = 6.283185307179586 * i / 128;
        states.emplace_back(centre + 0.4 * std::cos(t));
        states.emplace_back(rate + 0.3 * std::sin(t));
    }
    return json::Value::Object{{"phases", 128.0}, {"dimension", 2.0}, {"periods", 1.0}, {"states", std::move(states)}};
}

json::Value orbit(double centre, double rate, const char* stability, bool selected, double multiplier) {
    return json::Value::Object{{"period", 1.0}, {"stability", stability}, {"critical", ""}, {"instability", ""},
        {"attractor", std::string(stability) == "sink"}, {"selected", selected},
        {"multipliers", json::Value::Array{json::Value::Array{multiplier, 0.0}, json::Value::Array{0.01, 0.0}}}, {"loop", grid(centre, rate)},
        {"directions", json::Value::Array{json::Value::Object{{"multiplier", multiplier}, {"field", grid(1.0, 0.0)}}}}};
}

json::Value sample() {
    return json::Value::Object{{"contract", "dynsyslab.torus-sections/1"}, {"parameter", 1.07}, {"wrap", 6.283185307179586}, {"drive_phase", 0.0},
        {"major_radius", 2.4}, {"minor_radius", 0.75}, {"component", 0.0}, {"dimension", 2.0}, {"coexisting", true}, {"search", true},
        {"attractors", json::Value::Array{json::Value::Object{{"selected", true}, {"period", 1.0}, {"grid", grid(-1.0, 0.0)}},
                                          json::Value::Object{{"selected", false}, {"period", 1.0}, {"grid", grid(1.0, 5.0)}}}},
        {"orbits", json::Value::Array{orbit(-1.0, 0.0, "sink", true, -0.6), orbit(1.0, 5.0, "sink", false, -0.6),
                                      orbit(0.0, -9.0, "saddle", false, 2.5)}}};
}

void save(HWND window, const std::wstring& path) {
    RECT r{};
    GetClientRect(window, &r);
    HDC screen = GetDC(window), memory = CreateCompatibleDC(screen);
    HBITMAP bitmap = CreateCompatibleBitmap(screen, r.right, r.bottom);
    const auto old = SelectObject(memory, bitmap);
    SendMessageW(window, WM_PRINTCLIENT, reinterpret_cast<WPARAM>(memory), PRF_CLIENT);
    SelectObject(memory, old);
    CLSID png;
    CLSIDFromString(L"{557CF406-1A04-11D3-9A73-0000F81EF32E}", &png);
    Gdiplus::Bitmap(bitmap, nullptr).Save(path.c_str(), &png);
    DeleteObject(bitmap);
    DeleteDC(memory);
    ReleaseDC(window, screen);
}

struct Panes {
    std::shared_ptr<dsl::TorusDisplay> display = std::make_shared<dsl::TorusDisplay>();
    HWND parent{};
    dsl::SectionPlot section;
    dsl::TorusLegend legend;
    int changes{};
    bool asked{};
    double went{};
    Panes() {
        parent = CreateWindowExW(WS_EX_NOACTIVATE | WS_EX_TOOLWINDOW, L"STATIC", L"", WS_POPUP, 0, 0, 620, 700, nullptr, nullptr, GetModuleHandleW(nullptr), nullptr);
        require(section.create(parent) && legend.create(parent, display, [this](bool data) { ++changes; asked = data; }, [this](double at, double) { went = at; }), "the panes are created");
        SetWindowPos(section.handle(), nullptr, 0, 0, 620, 330, SWP_NOZORDER);
        place();
    }
    ~Panes() { DestroyWindow(parent); }
    void place() { legend.setLines(legend.lines()); SetWindowPos(legend.handle(), nullptr, 0, 340, 620, legend.preferredHeight(), SWP_NOZORDER); }
    void show(std::shared_ptr<dsl::TorusSectionData> data) {
        data->display = display;
        section.setData(data);
        section.setAngle(data->drivePhase);
        legend.setData(data);
    }
};

dsl::Figure torusFigure(const std::shared_ptr<dsl::TorusSectionData>& data) {
    dsl::Figure figure{"three_d"};
    figure.cameraAzimuthDegrees = 40;
    figure.cameraElevationDegrees = 25;
    figure.cameraZoom = 1.3;   // the torus fills a rectangle wider than high
    auto& torus = figure.trajectoryTorus.emplace();
    torus.majorRadius = data->majorRadius;
    torus.minorRadius = data->minorRadius;
    torus.sectionPhase = data->drivePhase;
    torus.sweepParameter = data->parameter;
    torus.sweepAxis = "gamma";
    torus.sections = data;
    return figure;
}

void checks() {
    Panes panes;
    const auto data = dsl::parseTorusSections(sample());
    require(panes.display->all && !panes.display->unstable && !panes.display->directions, "all attractors are shown at first");
    panes.display->all = false;
    panes.show(data);
    require(data->drawn(data->attractors[0]) && !data->drawn(data->attractors[1]), "without the option only the selected trajectory is drawn");
    require(!data->drawn(data->orbits[0]) && !data->drawn(data->orbits[1]) && !data->drawn(data->orbits[2]), "and no other orbit");
    const auto base = data->rateRange();
    require(std::abs(base.first + 0.3) < 1e-6 && std::abs(base.second - 0.3) < 1e-6, "the axis fits what is drawn");
    save(panes.legend.handle(), (std::filesystem::temp_directory_path() / L"dynsyslab-torus-legend.png").wstring());   // paints: the boxes exist
    const int height = panes.legend.preferredHeight();
    for (int x = 0; x < 620; ++x) {   // each option on, by a click anywhere on it
        const bool before[]{panes.display->all, panes.display->unstable, panes.display->bifurcations, panes.display->basins, panes.display->directions, panes.display->phases};
        const int changes = panes.changes;
        SendMessageW(panes.legend.handle(), WM_LBUTTONDOWN, MK_LBUTTON, MAKELPARAM(x, 12));
        if (panes.changes == changes) continue;
        const bool after[]{panes.display->all, panes.display->unstable, panes.display->bifurcations, panes.display->basins, panes.display->directions, panes.display->phases};
        const auto option = std::size_t(std::mismatch(std::begin(before), std::end(before), std::begin(after)).first - std::begin(before));
        require(panes.asked == (after[option] && option < 4), "only other orbits, bifurcations and basins need the solver");
        if (!after[option]) SendMessageW(panes.legend.handle(), WM_LBUTTONDOWN, MK_LBUTTON, MAKELPARAM(x, 12));
    }
    require(panes.display->all && panes.display->unstable && panes.display->directions && panes.display->phases, "the four options are switched on by a click");
    require(data->drawn(data->attractors[1]) && data->drawn(data->orbits[1]) && data->drawn(data->orbits[2]), "and show the other orbits");
    {   // the section's view: one turn from -pi to pi, zoomed about the pointer, one axis with Ctrl or Shift, across the seam
        auto& section = panes.section;
        const double pi = data->wrap / 2;
        const auto close = [](double a, double b) { return std::abs(a - b) < 1e-9; };
        const auto home = section.home();
        require(close(home.x0, -pi) && close(home.x1, pi) && close(section.view().x0, -pi), "the angle runs from -pi to pi");
        const POINT middle{330, 160};
        require(section.wheel(middle, 120, dsl::gesture::kShift), "the wheel is taken over the plot");
        require(section.view().x1 - section.view().x0 < 2 * pi - 0.1 && close(section.view().y0, home.y0) && close(section.view().y1, home.y1), "Shift zooms the angle only");
        const auto wide = section.view();
        (void)section.wheel(middle, 120, dsl::gesture::kControl);
        require(close(section.view().x0, wide.x0) && close(section.view().x1, wide.x1) && section.view().y1 - section.view().y0 < home.y1 - home.y0, "Ctrl zooms the rate only");
        for (int i = 0; i < 40; ++i) (void)section.wheel(middle, -120, 0);
        require(close(section.view().x0, -pi) && close(section.view().x1, pi), "zooming out ends at one turn");
        section.resetView();
        require(close(section.view().y0, home.y0) && close(section.view().y1, home.y1), "reset shows everything");
        for (int i = 0; i < 6; ++i) (void)section.wheel(middle, 120, 0);
        const double span = section.view().x1 - section.view().x0;
        SendMessageW(section.handle(), WM_LBUTTONDOWN, MK_LBUTTON, MAKELPARAM(150, 100));
        SendMessageW(section.handle(), WM_MOUSEMOVE, MK_LBUTTON, MAKELPARAM(580, 100));
        SendMessageW(section.handle(), WM_LBUTTONUP, 0, MAKELPARAM(580, 100));
        SendMessageW(section.handle(), WM_LBUTTONDOWN, MK_LBUTTON, MAKELPARAM(150, 100));
        SendMessageW(section.handle(), WM_MOUSEMOVE, MK_LBUTTON, MAKELPARAM(580, 100));
        SendMessageW(section.handle(), WM_LBUTTONUP, 0, MAKELPARAM(580, 100));
        const auto moved = section.view();
        require(close(moved.x1 - moved.x0, span) && moved.x0 >= -pi && moved.x0 < pi, "a pan keeps the span, and its start within the turn");
        section.resetView();
    }
    require(!data->drawn(data->orbits[0]), "the selected orbit is never drawn twice");
    panes.place();
    require(panes.legend.preferredHeight() > height, "the legend makes room for them");
    auto bare = sample();
    bare.at("orbits") = json::Value::Array{orbit(-1.0, 0.0, "sink", true, -0.6)};
    for (auto& each : bare.at("orbits").array()) each.at("directions") = json::Value::Array{};
    const auto nothing = dsl::parseTorusSections(bare);
    nothing->display = panes.display;
    bare.at("attractors").array().pop_back();
    require(panes.legend.lines(dsl::parseTorusSections(bare).get()) == 1 && panes.legend.lines(nothing.get()) == 1, "options that find nothing take no room");

    // The attractors have the diagram's colours, period by period; an unstable orbit has none there.
    auto colours = std::make_shared<dsl::TorusSectionData::Colours>();
    colours->attractors = {{0x112233}, {0x445566}};
    colours->orbits = {{}, {0x445566}, {}};
    data->setColours(colours);
    const auto held = data->colours();
    require(dsl::attractorColor(*data, held.get(), 0, 7).GetValue() == 0xFF112233u, "a trajectory has the diagram's colour");
    require(dsl::orbitColor(*data, held.get(), 1, 0).GetValue() == 0xFF445566u, "and so has another attractor's orbit");
    require(dsl::orbitColor(*data, held.get(), 2, 0).GetValue() == dsl::orbitColor(data->orbits[2]).GetValue(), "an unstable orbit is coloured by stability");
    require(data->rateRange().first < -9 && data->rateRange().second > 5, "the axis follows");

    const auto figure = torusFigure(data);
    const auto& torus = *figure.trajectoryTorus;
    const auto bounds = dsl::plot3DBounds(figure);
    const dsl::Plot3DCamera camera(dsl::Plot3DCameraState::initialFor(figure));
    const dsl::Plot3DViewport view{0, 0, 620, 330};
    require(bounds.maximum.z >= dsl::trajectoryTorusAxisTop(torus) && dsl::trajectoryTorusWindingLevel(torus) > 2 * torus.minorRadius,
            "omega winds well above the torus, inside the frame");
    const auto centre = camera.project(dsl::trajectoryTorusSection(torus)->point(0, 0), bounds, view);
    require(dsl::torusPlaneHit(figure, camera, view, centre.x, centre.y) && !dsl::torusPlaneHit(figure, camera, view, 2, 2),
            "the section plane is found under the pointer");
}

void realPoint(int argc, wchar_t** argv) {
    require(argc == 6, "ROOT SOURCE PARAMETER ORDINATE FOLDER");
    const std::filesystem::path root(argv[1]), folder(argv[5]);
    json::Value request = json::Value::Object{{"source", std::filesystem::path(argv[2]).u8string()}, {"parameter", std::stod(argv[3])},
        {"ordinate", std::stod(argv[4])}, {"contract", "dynsyslab.torus-sections/1"}, {"coexisting", false}, {"search", false}};
    const auto solve = [&](const char* name) {
        const auto start = std::chrono::steady_clock::now();
        auto reply = dynsyslab::workflow::sweepTorusSections(root, request);
        const auto solved = std::chrono::steady_clock::now();
        auto data = dsl::parseTorusSections(json::parse(json::dump(reply)));
        std::cout << name << ": " << std::chrono::duration<double>(solved - start).count() << " s, to the plots "
                  << std::chrono::duration<double>(std::chrono::steady_clock::now() - solved).count() << " s, reused "
                  << reply.at("reused").boolean() << ", attractors " << data->attractors.size() << ", orbits " << data->orbits.size()
                  << ", first period " << (data->orbits.empty() ? 0 : data->orbits.front().period) << '\n';
        return data;
    };
    Panes panes;
    const auto pictures = [&](const std::shared_ptr<dsl::TorusSectionData>& data, const std::wstring& name) {
        panes.show(data);
        panes.place();
        save(panes.section.handle(), folder / (name + L"-section.png"));
        save(panes.legend.handle(), folder / (name + L"-legend.png"));
        Gdiplus::Bitmap bitmap(620, 330, PixelFormat32bppRGB);
        Gdiplus::Graphics g(&bitmap);
        const auto figure = torusFigure(data);
        dsl::drawTrajectoryTorus(g, figure, {0, 0, 620, 330}, dsl::Plot3DCamera(dsl::Plot3DCameraState::initialFor(figure)), dsl::Plot3DControl::none);
        CLSID png;
        CLSIDFromString(L"{557CF406-1A04-11D3-9A73-0000F81EF32E}", &png);
        bitmap.Save((folder / (name + L"-torus.png")).c_str(), &png);
    };
    pictures(solve("picked"), L"base");
    solve("again");
    for (const double step : {1e-4, 2e-4, 3e-4}) {
        request.at("parameter") = std::stod(argv[3]) + step;
        solve("next while dragging");
    }
    request.at("parameter") = std::stod(argv[3]);
    request.at("coexisting") = request.at("search") = true;
    panes.display->all = panes.display->unstable = panes.display->directions = true;
    pictures(solve("with every option"), L"all");
}
}  // namespace

int wmain(int argc, wchar_t** argv) {
    ULONG_PTR token{};
    Gdiplus::GdiplusStartupInput input;
    Gdiplus::GdiplusStartup(&token, &input, nullptr);
    int code = 0;
    try {
        if (argc > 1) realPoint(argc, argv); else { checks(); std::cout << "torus panes tests passed\n"; }
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; code = 1; }
    Gdiplus::GdiplusShutdown(token);
    return code;
}
