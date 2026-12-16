// Drawing a cluster on a point board with the mouse (ClusterDrawing.hpp): what each click and movement gives, and leaving it.
#include "dynsyslab_viewer/ClusterDrawing.hpp"
#include "dynsyslab_viewer/PointBoard.hpp"

#include <gdiplus.h>

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace core = dynsyslab::core;
namespace {
void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }
bool close(double a, double b, double by) { return std::abs(a - b) < by; }

void run() {
    const HWND parent = CreateWindowExW(0, L"STATIC", L"", WS_OVERLAPPED, 0, 0, 900, 700, nullptr, nullptr, GetModuleHandleW(nullptr), nullptr);
    const dsl::theme::Fonts fonts(1.0);
    int commits = 0, moves = 0;
    dsl::CurveMotion last;
    const HWND board = dsl::createPointBoard(parent, fonts, [&](const auto&) { ++commits; }, 7, {}, [&](const dsl::CurveMotion& motion) {
        ++moves;
        last = motion;
    });
    require(board, "no board");
    MoveWindow(board, 0, 0, 500, 500, FALSE);
    dsl::setPointBoard(board, {{"x", "y"}, {0, 0}, {{-1, -2}, {1, 2}}, {}, {0, 1}});
    const auto at = [&](double x, double y) { const auto p = dsl::pointBoardPosition(board, 0, {x, y}); require(p.has_value(), "a state off the plot"); return *p; };
    const auto send = [&](UINT message, POINT p, WPARAM keys = 0) { SendMessageW(board, message, keys, MAKELPARAM(p.x, p.y)); };
    const auto click = [&](POINT p) { send(WM_MOUSEMOVE, p); send(WM_LBUTTONDOWN, p, MK_LBUTTON); send(WM_LBUTTONUP, p); };

    int finished = 0, cancelled = 0;
    core::CurveSpecification drawn;
    const auto begin = [&](core::CurveShape shape, core::CurveLaw law) {
        return dsl::beginClusterDrawing(board, {shape, law}, {
            [&](const core::CurveSpecification& curve, std::size_t x, std::size_t y) { ++finished; drawn = curve; require(x == 0 && y == 1, "the plane drawn in"); },
            [&] { ++cancelled; }, {}});
    };
    const auto paint = [&] { InvalidateRect(board, nullptr, FALSE); const HDC dc = GetDC(board); SendMessageW(board, WM_PRINTCLIENT, reinterpret_cast<WPARAM>(dc), PRF_CLIENT); ReleaseDC(board, dc); };

    // Uniform on a circle: centre, size, and the click that ends it.
    require(begin(core::CurveShape::circle, core::CurveLaw::uniform) && dsl::clusterDrawingStage(board) == dsl::ClusterStage::centre, "it does not begin");
    const POINT centre = at(0.2, 0.3), edge = at(0.7, 0.3);
    click(centre);
    require(dsl::clusterDrawingStage(board) == dsl::ClusterStage::shape, "the first click sets the centre");
    click(centre);
    require(dsl::clusterDrawingStage(board) == dsl::ClusterStage::shape, "a click on the centre has no size yet");
    paint();
    click(edge);
    require(dsl::clusterDrawingStage(board) == dsl::ClusterStage::place && finished == 0, "the second click fixes the shape");
    paint();
    click(centre);
    require(finished == 1 && dsl::clusterDrawingStage(board) == dsl::ClusterStage::none && commits == 0, "a uniform law ends with the third click");
    const double pixelX = 0.5 / (edge.x - centre.x);   // states in a pixel
    require(close(drawn.center[0], 0.2, pixelX) && close(drawn.size * drawn.unit[0], 0.5, 2 * pixelX) && close(drawn.angle, 0, 0.02), "where and how large it was drawn");
    const auto onCurve = core::CurveDistribution(drawn).point(0);
    require(close(onCurve[0], 0.7, 2 * pixelX) && close(onCurve[1], 0.3, 0.05), "the pointer is on the curve, at its start");

    // Gaussian: the mean follows the pointer, then the distance from it along the curve is the standard deviation.
    begin(core::CurveShape::line, core::CurveLaw::gaussian);
    click(at(0, 0));
    click(at(0.8, 0));
    for (int frame = 0; frame < 40; ++frame) SendMessageW(board, WM_TIMER, 2, 0);   // the plot tilts
    RECT area{};
    GetClientRect(board, &area);
    const auto sweep = [&](double part) { const POINT p{LONG(area.right * part), area.bottom * 2 / 3}; send(WM_MOUSEMOVE, p); paint(); return p; };
    click(sweep(0.5));
    require(dsl::clusterDrawingStage(board) == dsl::ClusterStage::spread && finished == 1, "the mean is fixed");
    click(sweep(0.62));
    require(finished == 2 && drawn.law == core::CurveLaw::gaussian, "the spread ends it");
    require(drawn.mean > 0.3 && drawn.mean < 0.7 && drawn.spread > 0.05 && drawn.spread < 0.9, "mean " + std::to_string(drawn.mean) + " and spread " + std::to_string(drawn.spread));

    // An exponential points the way the pointer went; another law on the way starts again at its first stage.
    begin(core::CurveShape::line, core::CurveLaw::gaussian);
    click(at(0, 0)); click(at(0.8, 0));
    for (int frame = 0; frame < 40; ++frame) SendMessageW(board, WM_TIMER, 2, 0);
    click(sweep(0.5));
    dsl::setClusterTool(board, {core::CurveShape::line, core::CurveLaw::exponential});
    require(dsl::clusterDrawingStage(board) == dsl::ClusterStage::place, "a new law starts at its first stage");
    click(sweep(0.6)); click(sweep(0.4));
    require(finished == 3 && drawn.law == core::CurveLaw::exponential && drawn.spread < 0, "an exponential towards the start of the line");

    // Escape leaves from every stage.
    for (int clicks = 0; clicks < 4; ++clicks) {
        begin(core::CurveShape::ellipse, core::CurveLaw::triangular);
        if (clicks > 0) click(at(0, 0));
        if (clicks > 1) { SendMessageW(board, WM_MOUSEWHEEL, MAKEWPARAM(0, -WHEEL_DELTA), 0); click(at(0.5, 0.5)); }
        if (clicks > 2) click(sweep(0.5));
        SendMessageW(board, WM_KEYDOWN, VK_ESCAPE, 0);
        require(cancelled == clicks + 1 && finished == 3 && dsl::clusterDrawingStage(board) == dsl::ClusterStage::none, "Escape after " + std::to_string(clicks) + " clicks");
    }
    require(commits == 0, "a drawing changes none of the points");

    // A movable curve reports a drag to whoever made the board.
    dsl::PointBoardContent content{{"x", "y"}, {0, 0}, {{-1, -2}, {1, 2}}, {}, {0, 1}};
    for (int k = 0; k <= 60; ++k) content.curve.path.push_back({0.5 * std::cos(0.10471975511965977 * k), std::sin(0.10471975511965977 * k)});
    content.curve.centre = {0, 0};
    content.curve.movable = true;
    dsl::setPointBoard(board, content);
    const POINT from = at(0.5, 0), to{from.x + 60, from.y + 25};
    send(WM_LBUTTONDOWN, from, MK_LBUTTON); send(WM_MOUSEMOVE, to, MK_LBUTTON); send(WM_LBUTTONUP, to);
    require(moves == 1 && std::abs(last.shift[0]) > 0, "dragging the curve was not reported");
    // With Shift the wheel and a drag anywhere size it, with Ctrl a drag widens it.
    dsl::setPointBoard(board, content);
    const POINT in = at(0.4, 0.4), out = at(0.8, 0.8);
    send(WM_LBUTTONDOWN, in, MK_LBUTTON | MK_SHIFT); SendMessageW(board, WM_CANCELMODE, 0, 0); send(WM_LBUTTONUP, in);
    POINT screen = in; ClientToScreen(board, &screen);
    SendMessageW(board, WM_MOUSEWHEEL, MAKEWPARAM(MK_SHIFT, WHEEL_DELTA), MAKELPARAM(screen.x, screen.y));
    send(WM_LBUTTONDOWN, out, MK_LBUTTON); send(WM_LBUTTONUP, out);   // any press reports what the wheel did
    require(moves == 2 && close(last.scale, 1.08, 1e-12) && close(last.matrix[0], 1.08, 1e-12), "Shift and the wheel size the curve");
    DestroyWindow(parent);
}
}  // namespace

int main() {
    Gdiplus::GdiplusStartupInput input;
    ULONG_PTR token{};
    Gdiplus::GdiplusStartup(&token, &input, nullptr);
    int status = 0;
    try { run(); std::cout << "cluster drawing tests passed\n"; }
    catch (const std::exception& error) { std::cerr << "cluster drawing tests failed: " << error.what() << "\n"; status = 1; }
    Gdiplus::GdiplusShutdown(token);
    return status;
}
