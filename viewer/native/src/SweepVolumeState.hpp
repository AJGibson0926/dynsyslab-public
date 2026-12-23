#pragma once
// The spatial (3-D) state of a sweep plot, shared by its sheets (SweepPlot3D.cpp) and its cylinder (SweepPlotCylinder.cpp).
#include "dynsyslab_viewer/SweepFigure.hpp"
#include "SweepPlot.hpp"
#include "Sweep3D.hpp"
#include "dynsyslab_viewer/SweepLabels.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <future>
#include <map>
#include <memory>

namespace dsl {

struct CachedVolumePreview {
    SweepSheetCatalog::Axis axis;
    std::vector<std::pair<double, std::shared_ptr<const SweepRaster>>> sheets;
};

inline Plot3DCameraState initialCamera(bool circular) {
    if (!circular) return {-125.0, 15.0, 1.04, 0.0, 0.0, Plot3DProjection::orthographic, true};
    return {-135.0, 35.0, 0.86, 0.0, 0.0, Plot3DProjection::orthographic, true};
}

template<class Project>
void drawProjectedCurves(Gdiplus::Graphics& g, const SweepFigure::SweepCurves& overlay, bool showP, bool showQ, bool showK,
                         float scale, double first, double last, double seam, Project project) {
    const auto& curves = overlay;
    for (std::size_t i = 0; i < curves.series.size(); ++i) {
        const auto& series = curves.series[i];
        const bool visible = series.reflectedCritical ? showK : (series.period ? showP : showQ);
        if (!visible) continue;
        Gdiplus::Pen stable(Gdiplus::Color(255,0,0,0), scale);
        Gdiplus::Pen dashed(Gdiplus::Color(255,0,0,0), scale);
        styleSweepCurvePen(stable, series.period, i, false, series.reflectedCritical);
        styleSweepCurvePen(dashed, series.period, i, true, series.reflectedCritical);
        const auto& y = series.y;
        const auto& radius = series.spectralRadius;
        std::vector<Gdiplus::PointF> stroke;
        bool unstable = false;
        const auto flush = [&] {
            if (stroke.size() > 1)
                g.DrawLines(unstable ? &dashed : &stable, stroke.data(), static_cast<INT>(stroke.size()));
            stroke.clear();
        };
        for (std::size_t j = 1; j < y.size(); ++j) {
            const double x0 = series.x[j-1], x1 = series.x[j];
            if (!std::isfinite(x0) || !std::isfinite(x1) || !std::isfinite(y[j-1]) || !std::isfinite(y[j])
                || std::max(x0,x1) < first || std::min(x0,x1) > last
                || (seam > 0.0 && std::abs(y[j] - y[j-1]) > seam / 2)) { flush(); continue; }
            const bool nextUnstable = j < radius.size() && radius[j] > 1.0;
            if (unstable != nextUnstable) flush();
            unstable = nextUnstable;
            if (stroke.empty()) stroke.push_back(project(x0, y[j-1]));
            stroke.push_back(project(x1, y[j]));
        }
        flush();
    }
}

struct SweepPlot::VolumeState {
    Plot3DCamera camera{initialCamera(false)};
    Plot3DCamera circleCamera{initialCamera(true)};
    bool circle{};
    std::array<std::vector<Plot3DCameraState>, 2> history;
    std::shared_ptr<const SweepRaster> previewFrame;
    std::shared_ptr<const SweepVolume> preview;
    std::size_t previewMode{}, previewEpoch{};
    std::shared_ptr<const SweepVolume> combined, combinedPreview, combinedSource;
    std::shared_ptr<const SweepVolumeSource> combinedHints;
    std::shared_ptr<std::shared_ptr<const CachedVolumePreview>> previewMailbox;
    std::shared_ptr<const CachedVolumePreview> combinedCachedSheets;
    std::size_t combinedMode{};
    std::size_t combinedDepth{};
    struct Layer {
        const SweepVolume* source{};
        Plot3DCameraState camera;
        int width{}, height{};
        std::size_t mode{};
        std::array<double, 4> projection{};
        std::vector<std::uint32_t> pixels;
        bool update(const SweepVolume& data, const Plot3DCamera& view, int w, int h, std::size_t colorMode,
                    std::array<double, 4> layout = {}) {
            if (source == &data && camera == view.state() && width == w && height == h && mode == colorMode
                && projection == layout)
                return false;
            source = &data;
            camera = view.state();
            width = w;
            height = h;
            mode = colorMode;
            projection = layout;
            pixels.assign(std::size_t(w) * h, 0);
            return true;
        }
    };
    Layer planarLayer, cylindricalLayer;
    std::vector<Plot3DPoint> cylinderPoints;
    const SweepVolume* cylinderSource{};
    bool cylinderNested{};
    std::shared_ptr<const SweepVolume> data;
    std::map<std::size_t, std::pair<std::size_t, std::shared_ptr<const SweepVolume>>> cache;
    std::shared_ptr<std::atomic<bool>> cancellation;
    std::future<SweepVolume> pending;
    std::size_t depth{}, requestedDepth{}, requestedEpoch{};
    bool shown{}, chromeDirty{};
    std::string error;
    ~VolumeState() { if (cancellation) *cancellation = true; }
};
}  // namespace dsl
