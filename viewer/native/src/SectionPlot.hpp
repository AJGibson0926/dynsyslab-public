#pragma once
// The Poincare section plot below the torus (docs/architecture/TORUS_SECTIONS.md): the section of every attractor at the
// torus' current section angle and, when TorusLegend.hpp switches them on, the other periodic orbits as markers (sink: filled
// circle, saddle: open diamond, source: open circle) and the eigen-directions as arrows (converging: stable, diverging:
// unstable). It draws the same TorusSectionData as the torus, so it follows the plane live.
// It zooms and pans as the bifurcation diagram does (PlotGestures.hpp), with the angle's axis from -pi to pi and across the seam.
#include "SweepSamples.hpp"
#include "TorusSectionData.hpp"
#include "dynsyslab_viewer/PlotGestures.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <windows.h>

#include <memory>
#include <optional>
#include <string>

namespace dsl {

class SectionPlot {
public:
    static bool registerClass(HINSTANCE instance);
    bool create(HWND parent);
    [[nodiscard]] HWND handle() const { return window_; }
    // New data (a movie frame, another point), drawn at the current angle; `driveAngle` is the section plane's angle.
    void setData(std::shared_ptr<const TorusSectionData> data);
    void setAngle(double driveAngle);
    void setMessage(std::wstring message);
    // The ordinate range to keep while a movie plays; none: what is drawn sets it.
    void setRange(std::optional<std::pair<double, double>> range);
    [[nodiscard]] double angle() const { return angle_; }
    // The view: x is the angle, y the rate. Without a zoom it is home, all of the data over one turn.
    [[nodiscard]] SweepView home() const;
    [[nodiscard]] SweepView view() const { return view_ ? *view_ : home(); }
    void resetView();
    bool back();
    bool wheel(POINT point, int delta, unsigned keys);

private:
    void paint(HDC target);
    void draw(Gdiplus::Graphics& g, int width, int height);
    [[nodiscard]] Gdiplus::RectF plotArea(int width, int height) const;
    [[nodiscard]] Gdiplus::RectF plotArea() const;
    bool input(UINT message, WPARAM wparam, LPARAM lparam);
    void remember();
    void show(SweepView view);
    [[nodiscard]] gesture::Pointer pointer(POINT point) const;
    static LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam);
    HWND window_{};
    std::shared_ptr<const TorusSectionData> data_;
    double angle_{};
    std::optional<std::pair<double, double>> range_;
    std::optional<SweepView> view_;                    // none: home, which follows the data
    std::vector<std::optional<SweepView>> history_;
    struct Drag { POINT start{}, now{}; SweepView view; bool box{}, moved{}; };
    std::optional<Drag> drag_;
    ULONGLONG lastWheel_{};
    gesture::KeyWatch keys_;
    std::wstring message_ = L"Select a point of the bifurcation diagram";
};

}  // namespace dsl
