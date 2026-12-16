#include "dynsyslab_viewer/Plot3D.hpp"
#include "../src/TrajectoryTorusSection.hpp"
#include "../src/TrajectoryGif.hpp"

#include <gdiplus.h>
#include <wrl/client.h>

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

bool almostEqual(double first, double second, double tolerance = 1.0e-8) {
    return std::abs(first - second) <= tolerance;
}

}  // namespace

int main() {
    try {
        const dsl::Plot3DViewport viewport{0, 0, 800, 600};
        const dsl::Plot3DBounds bounds{{-1, -2, -3}, {1, 2, 3}};
        dsl::Plot3DCamera camera;
        const auto initial = camera.state();
        dsl::Plot3DCamera grabCamera;
        auto gripView = grabCamera.state();
        gripView.azimuthDegrees = 0;
        gripView.elevationDegrees = 0;
        gripView.projection = dsl::Plot3DProjection::orthographic;
        grabCamera.setState(gripView);
        const dsl::Plot3DBounds symmetric{{-1, -1, -1}, {1, 1, 1}};
        const auto grip = grabCamera.project({1, 0, 0}, symmetric, viewport);
        grabCamera.orbit(20, 15);
        const auto dragged = grabCamera.project({1, 0, 0}, symmetric, viewport);
        require(dragged.x > grip.x && dragged.y > grip.y, "the near face follows a right and down drag");
        grabCamera.setState(gripView);
        grabCamera.apply(dsl::Plot3DControl::orbit_left);
        require(grabCamera.project({1, 0, 0}, symmetric, viewport).x < grip.x,
            "the left arrow rotates the near face left");
        const auto first = camera.project({1, 0, 0}, bounds, viewport);
        require(first.visible && std::isfinite(first.x) && std::isfinite(first.y),
                "default camera did not produce a finite projection");

        camera.orbit(60, -30);
        const auto rotated = camera.project({1, 0, 0}, bounds, viewport);
        require(!almostEqual(first.x, rotated.x) || !almostEqual(first.y, rotated.y),
                "orbit did not rotate the projected point");
        camera.pan(40, -20, viewport);
        require(camera.state().panX > 0 && camera.state().panY > 0,
                "pan did not move the camera frame");
        camera.zoomBy(2.0);
        require(camera.state().zoom > initial.zoom,
                "zoom did not change camera magnification");
        camera.toggleProjection();
        for (int i=0;i<2;++i) {
            const auto anchor=camera.project({0.3,-0.2,0.1},bounds,viewport);
            camera.zoomAt(1.12, anchor.x, anchor.y, viewport);
            const auto after=camera.project({0.3,-0.2,0.1},bounds,viewport);
            require(almostEqual(after.x,anchor.x) && almostEqual(after.y,anchor.y),"wheel shifted the 3D point under the cursor");
            camera.toggleProjection();
        }
        require(camera.state().projection == dsl::Plot3DProjection::orthographic,
                "projection toggle did not select orthographic mode");
        camera.orbit(0, -10000);
        camera.zoomBy(1.0e10);
        require(std::abs(camera.state().elevationDegrees) <= 89.0
            && camera.state().zoom <= 16.0,
            "camera limits did not clamp unstable input");
        camera.reset();
        require(camera.state() == initial, "camera reset was not deterministic");

        dsl::Figure figure;
        figure.kind = "three_d";
        dsl::Trace trace;
        trace.x = {-1, 0, 1}; trace.y = {-1, 0, 1}; trace.z = {-1, 0, 1};
        figure.traces.push_back(trace);
        const auto dataBounds = dsl::plot3DBounds(figure);
        require(dataBounds.minimum.x < -1 && dataBounds.maximum.z > 1,
                "three-dimensional bounds omitted their display margin");
        const auto midpoint = camera.project({0, 0, 0}, dataBounds, viewport);
        const auto probe = dsl::nearestPlot3DProbe(figure, camera, viewport,
            midpoint.x, midpoint.y, 2.0);
        require(probe && almostEqual(probe->value.x, 0.0, 1.0e-6)
            && almostEqual(probe->value.z, 0.0, 1.0e-6),
            "3D curve probe did not preserve the source coordinates");
        const auto restored = dsl::resolvePlot3DProbe(figure, camera, viewport,
            probe->traceIndex, probe->segmentIndex, probe->segmentFraction);
        require(restored && almostEqual(restored->projected.x, probe->projected.x, 1.0e-6),
                "3D curve probe could not be restored in the camera frame");

        auto& torus = figure.trajectoryTorus.emplace();
        torus.majorRadius = 2.4;
        torus.minorRadius = 1.0;
        require(!dsl::trajectoryTorusSection(torus), "no phase section was recorded for this trajectory");
        const auto movieBounds = dsl::plot3DBounds(figure);
        torus.sectionPhase = .47;
        const auto section = dsl::trajectoryTorusSection(torus);
        require(section && section->halfSide > torus.minorRadius, "the section square clears the tube");
        const auto inner = section->point(-section->halfSide, -section->halfSide);
        const auto outer = section->point(section->halfSide, -section->halfSide);
        const auto upper = section->point(section->halfSide, section->halfSide);
        const double radial = inner.x * std::cos(*torus.sectionPhase) + inner.y * std::sin(*torus.sectionPhase);
        require(radial > 0.0 && almostEqual(inner.x * std::sin(*torus.sectionPhase) - inner.y * std::cos(*torus.sectionPhase), 0),
                "the section stays on the phase meridian rather than crossing the opposite tube");
        require(almostEqual(std::hypot(outer.x-inner.x, outer.y-inner.y), upper.z-outer.z),
                "section has square geometry in model coordinates");
        const auto sectionBounds = dsl::plot3DBounds(figure);
        require(movieBounds.minimum.x == sectionBounds.minimum.x && movieBounds.maximum.z == sectionBounds.maximum.z,
            "the animation camera framing remains constant as a section appears");
        require(upper.x <= sectionBounds.maximum.x && upper.y <= sectionBounds.maximum.y
            && upper.z <= sectionBounds.maximum.z && inner.z >= sectionBounds.minimum.z,
                "the plot bounds include the section corners");

        // One axis scaled: points off it stay, and the other two directions are as they were.
        dsl::Plot3DCameraState level; level.projection = dsl::Plot3DProjection::orthographic;
        dsl::Plot3DCamera plain(level), tall(level);
        tall.scaleAxes(1, 1, 2);
        const dsl::Plot3DBounds cube{{-1, -1, -1}, {1, 1, 1}};
        const auto base = plain.project({1, 1, 0}, cube, viewport), kept = tall.project({1, 1, 0}, cube, viewport);
        const auto low = plain.project({0, 0, 0}, cube, viewport), top = plain.project({0, 0, 1}, cube, viewport), higher = tall.project({0, 0, 1}, cube, viewport);
        require(almostEqual(base.x, kept.x) && almostEqual(base.y, kept.y) && almostEqual(higher.y - low.y, 2 * (top.y - low.y)),
            "the z axis scales by itself");

        auto firstFrame = std::make_shared<dsl::Payload>();
        firstFrame->figures = {figure};
        auto secondFrame = std::make_shared<dsl::Payload>(*firstFrame);
        secondFrame->figures.front().traces.front().z = {1, 0, -1};
        const auto gif = dsl::renderTrajectoryGif({firstFrame, secondFrame}, {});
        require(gif.size() > 1000 && std::string(gif.begin(), gif.begin() + 6) == "GIF89a",
            "the native renderer should produce an animated GIF");
        {
            ULONG_PTR token{};
            Gdiplus::GdiplusStartupInput input;
            require(Gdiplus::GdiplusStartup(&token, &input, nullptr) == Gdiplus::Ok, "start the GIF decoder");
            struct Runtime {
                ULONG_PTR token{};
                ~Runtime() { Gdiplus::GdiplusShutdown(token); }
            } runtime{token};
            Microsoft::WRL::ComPtr<IStream> stream;
            require(SUCCEEDED(CreateStreamOnHGlobal(nullptr, TRUE, &stream)), "allocate a GIF decoding stream");
            require(SUCCEEDED(stream->Write(gif.data(), static_cast<ULONG>(gif.size()), nullptr))
                && SUCCEEDED(stream->Seek({}, STREAM_SEEK_SET, nullptr)), "read the GIF into the decoding stream");
            Gdiplus::Bitmap animated(stream.Get());
            require(animated.GetLastStatus() == Gdiplus::Ok && animated.GetWidth() == animated.GetHeight()
                && animated.GetFrameCount(&Gdiplus::FrameDimensionTime) == 2, "decode both square GIF frames");
            unsigned changed = 0;
            std::vector<Gdiplus::ARGB> pixels;
            for (int y = 4; y < 476; y += 4) for (int x = 4; x < 476; x += 4) {
                Gdiplus::Color pixel;
                animated.GetPixel(x, y, &pixel);
                pixels.push_back(pixel.GetValue());
            }
            require(animated.SelectActiveFrame(&Gdiplus::FrameDimensionTime, 1) == Gdiplus::Ok,
                "seek to the next trajectory");
            auto at = pixels.begin();
            for (int y = 4; y < 476; y += 4) for (int x = 4; x < 476; x += 4) {
                Gdiplus::Color pixel;
                animated.GetPixel(x, y, &pixel);
                changed += pixel.GetValue() != *at++;
            }
            require(changed > 10, "the animation shows different trajectories");
        }
        std::cout << "dynsyslab_plot_3d_tests: PASS\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "dynsyslab_plot_3d_tests: FAIL: " << error.what() << '\n';
        return 1;
    }
}
