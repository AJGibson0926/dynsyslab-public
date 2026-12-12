#include "SweepPlot.hpp"
#include "Sweep3D.hpp"

#include "MathTextDrawing.hpp"
#include "SweepBoard.hpp"
#include "dynsyslab_viewer/SweepLabels.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <future>
#include <map>
#include <thread>
#include <tuple>

namespace dsl {
namespace {

Plot3DCameraState initialCamera(bool circular) {
    if (!circular) return {-125.0, 15.0, 1.04, 0.0, 0.0, Plot3DProjection::orthographic, true};
    return {-135.0, 35.0, 0.86, 0.0, 0.0, Plot3DProjection::orthographic, true};
}

Plot3DBounds boundsOf(const SweepVolume& volume) {
    auto low = volume.samples.front().point;
    auto high = low;
    for (const auto& sample : volume.samples) {
        const auto& p = sample.point;
        low = {std::min(low.x,p.x),std::min(low.y,p.y),std::min(low.z,p.z)};
        high = {std::max(high.x,p.x),std::max(high.y,p.y),std::max(high.z,p.z)};
    }
    const auto expand = [](double& a, double& b) {
        const auto margin = a < b ? (b - a) * 0.05 : std::max(1e-6, std::abs(a) * 0.025);
        a -= margin;
        b += margin;
    };
    expand(low.x, high.x);
    if (low.y == high.y) high.y += std::max(1e-6, std::abs(low.y) * 0.025);
    if (volume.wrapPeriod > 0.0) {
        low.z = -volume.wrapPeriod / 2;
        high.z = volume.wrapPeriod / 2;
    } else expand(low.z, high.z);
    return {low, high};
}

void drawRunLabel(Gdiplus::Graphics& g, Gdiplus::PointF first, Gdiplus::PointF last,
    const Figure::SweepRun& run, float scale, const Gdiplus::Color& colour) {
    const auto dx = last.X - first.X, dy = last.Y - first.Y;
    if (std::hypot(dx, dy) < 8 * scale) return;
    const auto saved = g.Save();
    g.TranslateTransform((first.X + last.X) * 0.5f, (first.Y + last.Y) * 0.5f);
    g.RotateTransform(float(std::atan2(dx >= 0 ? dy : -dy, std::abs(dx)) * 180 / 3.141592653589793));
    const auto label = sweepboard::utf16(run.label);
    const float width = sweepboard::measurePlain(g, label, 11 * scale) + 8 * scale;
    Gdiplus::SolidBrush face(Gdiplus::Color(231, 255, 255, 255));
    g.FillRectangle(&face, -width * 0.5f, -14 * scale, width, 13 * scale);
    sweepboard::plainText(g, label, 0, -7 * scale, 11 * scale, colour,
        Gdiplus::StringAlignmentCenter, Gdiplus::StringAlignmentCenter);
    g.Restore(saved);
}

template<class Project>
void drawProjectedCurves(Gdiplus::Graphics& g, const Figure::SweepCurves& overlay, bool showP, bool showQ,
                         float scale, double first, double last, double seam, Project project) {
    const auto& curves = overlay;
    for (std::size_t i = 0; i < curves.series.size(); ++i) {
        const auto& series = curves.series[i];
        if (series.period ? !showP : !showQ) continue;
        Gdiplus::Pen stable(Gdiplus::Color(255,0,0,0), scale);
        Gdiplus::Pen dashed(Gdiplus::Color(255,0,0,0), scale);
        styleSweepCurvePen(stable, series.period, i, false);
        styleSweepCurvePen(dashed, series.period, i, true);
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

}  // namespace

struct SweepPlot::VolumeState {
    Plot3DCamera camera{initialCamera(false)};
    Plot3DCamera circleCamera{initialCamera(true)};
    bool circle{};
    std::array<std::vector<Plot3DCameraState>, 2> history;
    std::shared_ptr<const SweepRaster> previewFrame;
    std::shared_ptr<const SweepVolume> preview;
    std::size_t previewMode{}, previewEpoch{};
    std::shared_ptr<const SweepVolume> combined, combinedPreview, combinedSource;
    std::size_t combinedDepth{};
    struct Layer {
        const SweepVolume* source{};
        Plot3DCameraState camera;
        int width{}, height{};
        std::size_t mode{};
        std::vector<std::uint32_t> pixels;
        bool update(const SweepVolume& data, const Plot3DCamera& view, int w, int h, std::size_t colorMode) {
            if (source == &data && camera == view.state() && width == w && height == h && mode == colorMode)
                return false;
            source = &data;
            camera = view.state();
            width = w;
            height = h;
            mode = colorMode;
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

void SweepPlot::toggleVolume() {
    if (!figure_ || !figure_->sweepVolumeSource) return;
    if (!volume_) volume_ = std::make_shared<VolumeState>();
    volume_->shown = !volume_->shown;
    if (volume_->shown && volume_->data && !circleAvailable()) volume_->circle = false;
    selectVolumeData();
}

bool SweepPlot::volumeShown() const { return volume_ && volume_->shown; }
bool SweepPlot::circleDomain() const { return volume_ && volume_->circle; }
bool SweepPlot::spatialSweepShown() const { return volumeShown() || circleDomain(); }

bool SweepPlot::circleAvailable() const {
    if (!figure_ || !figure_->sweepVolumeSource || !(figure_->sweepWrapPeriod > 0)) return false;
    if (!volumeShown()) return true;
    if (!volume_->data) return false;
    const auto& axes = volume_->data->axes;
    return volume_->depth < axes.size() && axes[volume_->depth].path == "system.parameters.damping_n_m_s";
}

std::size_t SweepPlot::volumeRequestDepth() const { return volumeShown() ? volume_->depth : kSweepSection; }

void SweepPlot::selectVolumeData() {
    auto& scene = *volume_;
    scene.error.clear();
    if (volumeShown()) {
        const auto cached = scene.cache.find(volumeRequestDepth());
        if (cached != scene.cache.end()) scene.data = cached->second.second;
    }
    barImage_.reset();
}

void SweepPlot::toggleCircleDomain() {
    if (!circleDomain() && !circleAvailable()) return;
    if (!volume_) volume_ = std::make_shared<VolumeState>();
    volume_->circle = !volume_->circle;
    drag_.reset();
    box_.reset();
    cancelSweepSelection();
    selectVolumeData();
}

void SweepPlot::cycleVolumeAxis() {
    if (!volumeShown() || !volume_->data || volume_->data->axes.size() < 2) return;
    volume_->depth = (volume_->depth + 1) % volume_->data->axes.size();
    if (!circleAvailable()) volume_->circle = false;
    selectVolumeData();
}

std::wstring SweepPlot::volumeAxisLabel() const {
    if (!volumeShown() || !volume_->data || volume_->data->axes.empty()) return L"Depth";
    return sweepboard::utf16(volume_->data->axes[volume_->depth].label);
}

bool SweepPlot::detailPending() const {
    return (rasterWorker_ && rasterWorker_->pending()) ||
        (spatialSweepShown() && (volume_->pending.valid() || volume_->chromeDirty));
}

bool SweepPlot::volumeChanged() const {
    return spatialSweepShown() && (volume_->chromeDirty || (volume_->pending.valid()
        && volume_->pending.wait_for(std::chrono::seconds(0)) == std::future_status::ready));
}

void SweepPlot::rememberVolume() {
    const auto& camera = circleDomain() ? volume_->circleCamera : volume_->camera;
    auto& history = volume_->history[circleDomain() ? 1 : 0];
    if (!history.empty() && history.back() == camera.state()) return;
    if (history.size() == 64) history.erase(history.begin());
    history.push_back(camera.state());
}

bool SweepPlot::backVolume() {
    auto& camera = circleDomain() ? volume_->circleCamera : volume_->camera;
    auto& history = volume_->history[circleDomain() ? 1 : 0];
    while (!history.empty() && history.back() == camera.state()) history.pop_back();
    if (history.empty()) return false;
    camera.setState(history.back());
    history.pop_back();
    return true;
}

void SweepPlot::resetVolume() {
    rememberVolume();
    const bool circular = circleDomain();
    (circular ? volume_->circleCamera : volume_->camera).setState(initialCamera(circular));
}

void SweepPlot::boxZoomVolume(POINT first, POINT last) {
    const auto width = std::abs(first.x - last.x), height = std::abs(first.y - last.y);
    if (width <= 6 || height <= 6) return;
    rememberVolume();
    auto& camera = circleDomain() ? volume_->circleCamera : volume_->camera;
    const Plot3DViewport viewport{plot_.X, plot_.Y, plot_.Width, plot_.Height};
    const double middleX = (double(first.x) + last.x) / 2, middleY = (double(first.y) + last.y) / 2;
    camera.pan(plot_.X + plot_.Width / 2 - middleX, plot_.Y + plot_.Height / 2 - middleY, viewport);
    camera.zoomBy(std::min(plot_.Width / width, plot_.Height / height));
}
void SweepPlot::zoomVolume(double multiplier) {
    if (spatialSweepShown()) (circleDomain() ? volume_->circleCamera : volume_->camera).zoomBy(multiplier);
}
void SweepPlot::orbitVolume(double dx, double dy) {
    if (spatialSweepShown()) (circleDomain() ? volume_->circleCamera : volume_->camera).orbit(dx, dy);
}

double SweepPlot::spatialParameter(POINT point) const {
    if (!spatialParameterAxis_) return std::numeric_limits<double>::quiet_NaN();
    const auto& axis = *spatialParameterAxis_;
    const double dx = axis.right.X - axis.left.X, dy = axis.right.Y - axis.left.Y;
    const double lengthSquared = dx * dx + dy * dy;
    if (lengthSquared < 64) return std::numeric_limits<double>::quiet_NaN();
    const double t = std::clamp(((point.x - axis.left.X) * dx + (point.y - axis.left.Y) * dy) /
        lengthSquared, 0.0, 1.0);
    return axis.first + t * (axis.last - axis.first);
}

void SweepPlot::drawSpatialSelection(Gdiplus::Graphics& g) const {
    if (!selectSweep_ || !spatialParameterAxis_) return;
    const auto& a = *spatialParameterAxis_;
    Gdiplus::Pen axis(Gdiplus::Color(190, 37, 125, 224), 2 * scale_);
    g.DrawLine(&axis, a.left, a.right);
    if (!box_ || !(a.last > a.first)) return;
    const auto project = [&](POINT point) {
        const double t = (spatialParameter(point) - a.first) / (a.last - a.first);
        return Gdiplus::PointF(float(a.left.X + t * (a.right.X - a.left.X)),
            float(a.left.Y + t * (a.right.Y - a.left.Y)));
    };
    const auto first = project(box_->start), last = project(box_->end);
    Gdiplus::Pen selection(Gdiplus::Color(240, 11, 95, 194), 5 * scale_);
    if (std::isfinite(first.X) && std::isfinite(last.X)) g.DrawLine(&selection, first, last);
}

void SweepPlot::drawVolume(Gdiplus::Graphics& g) {
    spatialParameterAxis_.reset();
    auto& scene = *volume_;
    scene.chromeDirty = false;
    if (sweepData_) drawLodPoints(g, nullptr, 0, true);
    auto frame = overviewRaster_;
    if (raster_ && !raster_->request.projection.logarithmic
        && raster_->request.projection.view.x0 == home_.x0
        && raster_->request.projection.view.x1 == home_.x1
        && (!frame || (sweepData_ && raster_->sourceRevision == sweepData_->revision && frame->sourceRevision != sweepData_->revision))) frame = raster_;
    if (frame && !frame->request.projection.logarithmic
        && (scene.previewFrame != frame || scene.previewMode != mode_)) {
        scene.previewFrame = frame;
        scene.previewMode = mode_;
        auto preview = std::make_shared<SweepVolume>();
        preview->wrapPeriod = figure_->sweepWrapPeriod;
        preview->sampleCount = frame->visible;
        const auto& projection = frame->request.projection;
        const auto& pixels = frame->pixelsFor(mode_).empty() ? frame->pixelsFor(0) : frame->pixelsFor(mode_);
        if (!pixels.empty()) {
            const auto& view = projection.view;
            const double dx = (view.x1 - view.x0) / projection.width;
            const double dy = (view.y1 - view.y0) / projection.height;
            for (int row = 0; row < projection.height; ++row)
                for (int col = 0; col < projection.width; ++col) {
                    const auto rgba = pixels[static_cast<std::size_t>(row) * projection.width + col];
                    if (rgba >> 24)
                        preview->samples.push_back({{view.x0 + (col + 0.5) * dx, 0,
                            view.y1 - (row + 0.5) * dy}, 0, rgba});
                }
        }
        scene.preview = std::move(preview);
        scene.cylindricalLayer.source = nullptr;
        scene.cylinderSource = nullptr;
    } else if (!sweepData_ && (!scene.preview || scene.previewEpoch != volumeEpoch_ || scene.previewMode != mode_)) {
        scene.previewEpoch = volumeEpoch_;
        scene.previewMode = mode_;
        auto preview = std::make_shared<SweepVolume>();
        preview->wrapPeriod = figure_->sweepWrapPeriod;
        preview->sampleCount = rawX_.size();
        for (std::size_t i = 0; i < rawX_.size(); ++i) {
            const auto category = categories_[mode_][i];
            const auto& colors = modes_[mode_].colors;
            const auto rgb = category < colors.size() ? colors[category] : 0xb8b8b8u;
            preview->samples.push_back({{rawX_[i] + xOrigin_, 0, y_[i]}, 0, 0xff000000u | rgb});
        }
        scene.preview = std::move(preview);
        scene.cylindricalLayer.source = nullptr;
        scene.cylinderSource = nullptr;
    }
    if (scene.pending.valid() && scene.pending.wait_for(std::chrono::seconds(0)) == std::future_status::ready) {
        try {
            auto ready = std::make_shared<SweepVolume>(scene.pending.get());
            if (!scene.cache.count(ready->selected) && scene.cache.size() >= 3) scene.cache.erase(scene.cache.begin());
            scene.cache[ready->selected] = {scene.requestedEpoch, ready};
            if (ready->selected == volumeRequestDepth()) {
                scene.data = std::move(ready);
                if (scene.circle && volumeShown() && !circleAvailable()) scene.circle = false;
                scene.error.clear();
                scene.chromeDirty = true;
                barImage_.reset();
            }
        } catch (const std::exception& error) { scene.error = error.what(); }
    }
    const auto desired = volumeRequestDepth();
    const auto cached = scene.cache.find(desired);
    const bool cachedCurrent = cached != scene.cache.end() && cached->second.first == volumeEpoch_;
    if ((volumeShown() || (!sweepData_ && rawX_.empty()))
        && !scene.pending.valid() && figure_ && figure_->sweepVolumeSource && !cachedCurrent
        && (scene.requestedEpoch != volumeEpoch_ || scene.requestedDepth != desired)) {
        if (cached != scene.cache.end()) scene.data = cached->second.second;
        scene.requestedEpoch = volumeEpoch_;
        scene.requestedDepth = desired;
        scene.error.clear();
        scene.cancellation = std::make_shared<std::atomic<bool>>(false);
        auto source = figure_->sweepVolumeSource;
        const bool omitAnchor = sweepData_ || !rawX_.empty();
        std::packaged_task<SweepVolume()> task([source, depth = desired, omitAnchor, cancel = scene.cancellation] {
            SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
            return readSweepVolume(*source, depth, [&] { return cancel->load(); }, omitAnchor);
        });
        scene.pending = task.get_future();
        std::thread(std::move(task)).detach();
    }
    if (!volumeShown() && scene.preview && !scene.preview->samples.empty()) {
        drawCylinder(g, *scene.preview, scene.circleCamera);
        return;
    }
    constexpr COLORREF text = RGB(55, 65, 78);
    const auto message = [&](const std::wstring& label) {
        drawMathTextPixels(g, LR"(\text{)" + label + L"}", plot_, 15 * scale_, text, Gdiplus::StringAlignmentCenter);
    };
    const auto source = scene.data && scene.data->selected == desired ? scene.data : nullptr;
    if (!scene.combined || scene.preview != scene.combinedPreview || source != scene.combinedSource
        || desired != scene.combinedDepth) {
        auto combined = source ? std::make_shared<SweepVolume>(*source) : std::make_shared<SweepVolume>();
        if (scene.preview && !scene.preview->samples.empty()) {
            const double depth = combined->anchorDepth.value_or(0.0);
            combined->samples.reserve(combined->samples.size() + scene.preview->samples.size());
            for (auto sample : scene.preview->samples) {
                sample.point.y = depth;
                combined->samples.push_back(sample);
            }
            combined->sampleCount += scene.preview->sampleCount;
            combined->wrapPeriod = scene.preview->wrapPeriod;
            combined->sheets.push_back({depth, false});
        }
        scene.planarLayer.source = scene.cylindricalLayer.source = scene.cylinderSource = nullptr;
        scene.combined = std::move(combined);
        scene.combinedPreview = scene.preview;
        scene.combinedSource = source;
        scene.combinedDepth = desired;
    }
    const auto& anchor = *scene.combined;
    if (anchor.samples.empty()) {
        if (!scene.error.empty()) message(sweepboard::utf16(scene.error));
        else if (scene.pending.valid() || detailPending()) message(L"Loading bifurcation diagram…");
        else message(L"No compatible archived points");
        return;
    }
    if (circleDomain()) {
        drawCylinder(g, anchor, scene.circleCamera);
        return;
    }
    const auto saved = g.Save();
    g.SetClip(plot_, Gdiplus::CombineModeIntersect);
    struct SliceTrack {
        const Figure::SweepRun* run{};
        double slice{}, scale{1}, first{}, last{};
        bool perpendicular{};
    };
    std::vector<SliceTrack> tracks;
    const auto addTrack = [&](const Figure::SweepRun& run, double slice, double scale, bool perpendicular) {
        const auto first = run.x0 * scale, last = run.x1 * scale;
        tracks.push_back({&run, slice, scale, std::min(first, last), std::max(first, last), perpendicular});
    };
    for (const auto& run : runs_) {
        if (const auto slice = anchor.jobSlices.find(run.sweepId); slice != anchor.jobSlices.end())
            addTrack(run, slice->second.coordinate, slice->second.scale, slice->second.perpendicular);
        else if (!source && run.sweepId == figure_->sweepRefinementSource)
            addTrack(run, anchor.samples.front().point.y, 1, false);
    }
    for (const auto& [id, slice] : anchor.jobSlices)
        if (slice.perpendicular && slice.snapshot.status != "completed"
            && std::none_of(runs_.begin(), runs_.end(), [&](const auto& run) { return run.sweepId == id; }))
            addTrack(slice.snapshot, slice.coordinate, slice.scale, true);
    std::sort(tracks.begin(), tracks.end(), [](const auto& a, const auto& b) {
        return std::tie(a.perpendicular, a.slice, a.first) < std::tie(b.perpendicular, b.slice, b.first);
    });
    auto bounds = boundsOf(anchor);
    for (const auto& track : tracks) {
        bounds.minimum.y = std::min(bounds.minimum.y, track.perpendicular ? track.first : track.slice);
        bounds.maximum.y = std::max(bounds.maximum.y, track.perpendicular ? track.last : track.slice);
    }
    const auto& low = bounds.minimum;
    const auto& high = bounds.maximum;
    const double sheetDepth = anchor.anchorDepth.value_or(anchor.samples.front().point.y);
    const bool reflectDepth = high.y - sheetDepth < sheetDepth - low.y;
    const double front = reflectDepth ? high.y : low.y;
    const double back = reflectDepth ? low.y : high.y;
    const float inset = std::min(48 * scale_, plot_.Height / 8);
    const float trackSpace = tracks.empty() ? 0.f : std::min(48 * scale_, plot_.Height / 9);
    const Plot3DViewport viewport{plot_.X, plot_.Y + inset + trackSpace - 8 * scale_,
        plot_.Width, plot_.Height - 2 * inset - trackSpace};
    const double aspect = std::clamp(double(plot_.Width) / std::max(1.f, plot_.Height), 0.7, 3.5);
    // Scale the amplitude–state sheet to the 2D panel's proportions. Depth
    // gets a shallower display scale; its ticks retain physical coordinates.
    Plot3DBounds projectionBounds = bounds;
    const auto projectionRange = [](double& lo, double& hi, double halfSpan) {
        const double centre = (lo + hi) * 0.5;
        const double halfRange = (hi - lo) * 0.5 / halfSpan;
        lo = centre - halfRange;
        hi = centre + halfRange;
    };
    projectionRange(projectionBounds.minimum.x, projectionBounds.maximum.x, 0.88 * aspect);
    projectionRange(projectionBounds.minimum.y, projectionBounds.maximum.y, 0.48);
    projectionRange(projectionBounds.minimum.z, projectionBounds.maximum.z, 0.88);
    const auto project = [&](Plot3DPoint p) {
        if (reflectDepth) p.y = low.y + high.y - p.y;
        const auto xy = scene.camera.project(p, projectionBounds, viewport);
        return Gdiplus::PointF(static_cast<float>(xy.x), static_cast<float>(xy.y));
    };
    const Gdiplus::PointF corners[]{
        project(low), project({high.x,low.y,low.z}), project({low.x,high.y,low.z}),
        project({high.x,high.y,low.z}), project({low.x,low.y,high.z}), project({high.x,low.y,high.z}),
        project({low.x,high.y,high.z}), project(high)};
    constexpr int edges[][2]{{0,1},{0,2},{1,3},{2,3},{4,5},{4,6},{5,7},{6,7},{0,4},{1,5},{2,6},{3,7}};
    Gdiplus::Pen framePen(Gdiplus::Color(255,202,207,215), 1);
    for (const auto& edge : edges) g.DrawLine(&framePen, corners[edge[0]], corners[edge[1]]);
    if (anchor.sheets.size() <= 12) {
        Gdiplus::SolidBrush glass(Gdiplus::Color(22,94,138,191));
        for (const auto& sheet : anchor.sheets) {
            const double q = sheet.coordinate;
            const std::array<Gdiplus::PointF,4> points = sheet.perpendicular
                ? std::array<Gdiplus::PointF,4>{project({q,low.y,low.z}),project({q,high.y,low.z}),
                    project({q,high.y,high.z}),project({q,low.y,high.z})}
                : std::array<Gdiplus::PointF,4>{project({low.x,q,low.z}),project({high.x,q,low.z}),
                    project({high.x,q,high.z}),project({low.x,q,high.z})};
            g.FillPolygon(&glass, points.data(), static_cast<int>(points.size()));
        }
    }
    const int width = std::max(1, static_cast<int>(plot_.Width));
    const int height = std::max(1, static_cast<int>(plot_.Height));
    if (std::uint64_t(width) * height <= 8u * 1024u * 1024u) {
        auto& cache = scene.planarLayer;
        if (cache.update(anchor, scene.camera, width, height, mode_)) {
            constexpr std::uint32_t colors[]{0x286cc0,0xd56129,0x008e78,0x77389e,0xac3159,0x388729};
            constexpr auto paletteSize = sizeof(colors) / sizeof(*colors);
            std::vector<bool> currentSheet(cache.pixels.size());
            for (const auto& sample : anchor.samples) {
                const auto& p = sample.point;
                const double fx = (p.x - low.x) / (high.x - low.x);
                const double fy = (p.y - low.y) / (high.y - low.y);
                const double fz = (p.z - low.z) / (high.z - low.z);
                const auto a = corners[0], b = corners[1], c = corners[2], d = corners[4];
                const int x = static_cast<int>(std::floor(a.X + (b.X - a.X) * fx + (c.X - a.X) * fy + (d.X - a.X) * fz - plot_.X));
                const int y = static_cast<int>(std::floor(a.Y + (b.Y - a.Y) * fx + (c.Y - a.Y) * fy + (d.Y - a.Y) * fz - plot_.Y));
                if (x < 0 || y < 0 || x >= width || y >= height) continue;
                const auto index = static_cast<std::size_t>(y) * width + x;
                auto& pixel = cache.pixels[index];
                if (sample.rgba) {
                    if (!currentSheet[index] || (sample.rgba >> 24) >= (pixel >> 24)) pixel = sample.rgba;
                    currentSheet[index] = true;
                    continue;
                }
                const auto rgb = mode_ == 0 ? colors[sample.group % paletteSize] : 0xb8b8b8u;
                const auto alpha = std::min(185u, (pixel >> 24) + (anchor.samples.size() < 12000 ? 150u : 86u));
                pixel = (alpha << 24) | ((((rgb >> 16) & 255u) * alpha / 255u) << 16)
                    | ((((rgb >> 8) & 255u) * alpha / 255u) << 8) | ((rgb & 255u) * alpha / 255u);
            }
        }
        Gdiplus::Bitmap image(width, height, width * 4, PixelFormat32bppPARGB, reinterpret_cast<BYTE*>(cache.pixels.data()));
        g.DrawImage(&image, plot_.X, plot_.Y, float(width), float(height));
    }
    if (figure_->sweepCurves)
        drawProjectedCurves(g, *figure_->sweepCurves, showCurves_, showQCurves_, scale_, low.x, high.x,
            anchor.wrapPeriod, [&](double x, double theta) {
                return project({x, sheetDepth, theta});
            });
    std::map<std::pair<bool, double>, std::vector<double>> trackEnds;
    for (const auto& track : tracks) {
        const auto& run = *track.run;
        const double first = std::max(track.first, track.perpendicular ? low.y : low.x);
        const double last = std::min(track.last, track.perpendicular ? high.y : high.x);
        if (!(last > first) || (track.perpendicular && (track.slice < low.x || track.slice > high.x))) continue;
        auto& ends = trackEnds[{track.perpendicular, track.slice}];
        const double gap = 0.012 * (track.perpendicular ? high.y - low.y : high.x - low.x);
        auto lane = std::find_if(ends.begin(), ends.end(), [&](double end) { return end + gap <= first; });
        const auto row = static_cast<std::size_t>(lane - ends.begin());
        if (lane == ends.end()) ends.push_back(last);
        else *lane = last;
        const double height = high.z + (0.042 + row * 0.052) * (high.z - low.z);
        const auto position = [&](double value, double level) {
            return track.perpendicular ? project({track.slice, value, level}) : project({value, track.slice, level});
        };
        const auto left = position(first, height), right = position(last, height);
        const auto colour = sweepRunColour(run.sweepId);
        Gdiplus::Pen pending(Gdiplus::Color(168, 107, 118, 130), 2 * scale_);
        Gdiplus::Pen published(colour, 2 * scale_);
        Gdiplus::Pen extent(Gdiplus::Color(113, colour.GetR(), colour.GetG(), colour.GetB()), scale_);
        g.DrawLine(&pending, left, right);
        g.DrawLine(&extent, left, position(first, high.z));
        g.DrawLine(&extent, right, position(last, high.z));
        for (const auto& [a, b] : run.published) {
            const double start = std::max(first, a * track.scale), end = std::min(last, b * track.scale);
            if (start < end) g.DrawLine(&published, position(start, height), position(end, height));
        }
        if (track.perpendicular && run.published.empty() && run.fraction > 0) {
            const double end = std::clamp(track.first + run.fraction * (track.last - track.first), first, last);
            if (end > first) g.DrawLine(&published, left, position(end, height));
        }
        drawRunLabel(g, left, right, run, scale_, colour);
    }
    const auto axis = [&](const Gdiplus::PointF& a, const Gdiplus::PointF& b,
                          const std::wstring& label, double minimum, double maximum, Gdiplus::PointF outside,
                          bool vertical = false, int divisions = 4) {
        Gdiplus::Pen pen(Gdiplus::Color(255,79,92,109), 1.2f);
        g.DrawLine(&pen, a, b);
        const int precision = std::clamp(SweepPlot::decimals(std::abs(maximum - minimum) / divisions), 4, 9);
        for (int tick = 0; tick <= divisions; ++tick) {
            const float f = static_cast<float>(tick) / divisions;
            const auto pos = Gdiplus::PointF(a.X + f * (b.X - a.X), a.Y + f * (b.Y - a.Y));
            g.DrawLine(&pen, pos, {pos.X + outside.X * 4 * scale_, pos.Y + outside.Y * 4 * scale_});
            const auto value = sweepNumberText(minimum + f * (maximum - minimum), precision);
            const float x = pos.X + outside.X * 29 * scale_, y = pos.Y + outside.Y * 10 * scale_;
            drawMathTextPixels(g, value, {x - 32 * scale_, y - 8 * scale_, 64 * scale_, 16 * scale_}, 11 * scale_, text,
                               Gdiplus::StringAlignmentCenter);
        }
        const float x = (a.X + b.X) * 0.5f + outside.X * 64 * scale_;
        const float y = (a.Y + b.Y) * 0.5f + outside.Y * 31 * scale_;
        if (vertical) {
            const auto savedAxis = g.Save();
            g.TranslateTransform(x, y);
            g.RotateTransform(outside.X < 0 ? -90.f : 90.f);
            drawMathTextPixels(g, label, {-120 * scale_, -10 * scale_, 240 * scale_, 20 * scale_},
                14 * scale_, text, Gdiplus::StringAlignmentCenter);
            g.Restore(savedAxis);
        } else {
            const float margin = std::min(55 * scale_, plot_.Width / 2);
            const float titleX = std::clamp(x, plot_.X + margin, plot_.GetRight() - margin);
            drawMathTextPixels(g, label, {titleX - 120 * scale_, y - 10 * scale_, 240 * scale_, 20 * scale_},
                14 * scale_, text, Gdiplus::StringAlignmentCenter);
        }
    };
    const auto depth = anchor.selected < anchor.axes.size() ? anchor.axes[anchor.selected].label : std::string("Depth");
    const auto xName = xLabel_ == "gamma" ? L"\\text{Normalized driving amplitude }\\gamma"
                                          : sweepboard::utf16(sweepMathLabel(xLabel_));
    const auto yName = yLabel_ == "theta (wrapped)" ? L"\\text{Wrapped angle }\\theta\\text{ (rad)}"
                                                  : sweepboard::utf16(sweepMathLabel(yLabel_));
    const auto first = project({low.x, front, low.z}), last = project({high.x, front, low.z});
    const bool xIncreasesRight = first.X <= last.X;
    const double verticalX = xIncreasesRight ? low.x : high.x;
    const double depthX = xIncreasesRight ? high.x : low.x;
    const auto depthBack = project({depthX, back, low.z});
    const auto depthFront = project({depthX, front, low.z});
    axis(first, last, xName, low.x, high.x, {0, 1});
    if (anchor.selected < anchor.axes.size())
        axis(depthFront, depthBack, LR"(\text{)" + sweepboard::utf16(depth) + L"}", front, back, {1, -0.65f}, false, 2);
    axis(project({verticalX, front, low.z}), project({verticalX, front, high.z}),
        yName, low.z, high.z, {-1, 0}, true);
    spatialParameterAxis_ = SpatialParameterAxis{first, last, low.x, high.x};
    drawSpatialSelection(g);
    g.Restore(saved);
    auto status = sweepCountText(anchor.samples.size()) + L" shown of "
        + sweepCountText(static_cast<std::size_t>(anchor.sampleCount)) + L" archived samples";
    if (scene.pending.valid()) status += L" · updating slices";
    if (anchor.unreadableChunks) status += L" · " + std::to_wstring(anchor.unreadableChunks) + L" unreadable chunks";
    drawMathTextPixels(g, LR"(\text{)" + status + L"}",
        {plot_.X, plot_.GetBottom() + 8 * scale_, plot_.Width, 21 * scale_}, 13 * scale_, text);
}

void SweepPlot::drawCylinder(Gdiplus::Graphics& g, const SweepVolume& data, const Plot3DCamera& camera) {
    if (data.samples.empty() || !(data.wrapPeriod > 0)) return;
    const bool nested = volumeShown();
    double first = data.samples.front().point.x, last = first, maxDamping = 0;
    for (const auto& sample : data.samples) {
        first = std::min(first, sample.point.x);
        last = std::max(last, sample.point.x);
        maxDamping = std::max(maxDamping, sample.point.y);
    }
    // Give constant-amplitude perpendicular data a finite longitudinal extent.
    const double axialSpan = std::max(last - first, 1e-12);
    const auto unitX = [&](double x) { return last > first ? 2.5 * ((x - first) / axialSpan - 0.5) : 0.0; };
    const auto model = [&](double axial, double value, double damping) {
        return sweepCylinderPoint(axial, value, data.wrapPeriod,
            nested ? sweepCylinderRadius(damping, maxDamping) : 1.0);
    };
    const Plot3DBounds bounds{{-1.35,-1.1,-1.1},{1.35,1.1,1.1}};
    const Plot3DViewport viewport{plot_.X, plot_.Y, plot_.Width, plot_.Height};
    const auto origin = camera.project({0,0,0}, bounds, viewport);
    const auto ax = camera.project({1,0,0}, bounds, viewport);
    const auto ay = camera.project({0,1,0}, bounds, viewport);
    const auto az = camera.project({0,0,1}, bounds, viewport);
    const auto project = [&](Plot3DPoint p) {
        return Gdiplus::PointF(float(origin.x + p.x * (ax.x-origin.x) + p.y * (ay.x-origin.x) + p.z * (az.x-origin.x)),
            float(origin.y + p.x * (ax.y-origin.y) + p.y * (ay.y-origin.y) + p.z * (az.y-origin.y)));
    };
    const auto saved = g.Save();
    g.SetClip(plot_, Gdiplus::CombineModeIntersect);
    Gdiplus::Pen wire(Gdiplus::Color(210,168,184,202), 1.0f);
    const double period = data.wrapPeriod;
    const auto ring = [&](double at, double damping) {
        std::array<Gdiplus::PointF,65> arc;
        for (std::size_t i = 0; i < arc.size(); ++i)
            arc[i] = project(model(at, period * double(i) / (arc.size() - 1), damping));
        g.DrawLines(&wire, arc.data(), static_cast<INT>(arc.size()));
    };
    const auto wireCylinder = [&](double damping) {
        ring(-1.25, damping);
        ring(1.25, damping);
        for (int meridian = 0; meridian < 4; ++meridian) {
            const double angle = meridian * period / 4;
            g.DrawLine(&wire, project(model(-1.25, angle, damping)), project(model(1.25, angle, damping)));
        }
    };
    if (nested && data.sheets.size() <= 10) {
        for (const auto& sheet : data.sheets)
            if (!sheet.perpendicular && sheet.coordinate < maxDamping) wireCylinder(sheet.coordinate);
    }
    const auto cylinderGrid = [&](bool front) {
        constexpr int facets = 48;
        const double dy = ay.depth - origin.depth, dz = az.depth - origin.depth;
        const double directionLength = std::max(1e-12, std::hypot(dy, dz));
        const auto facing = [&](double phase) {
            const double theta = 6.283185307179586 * phase;
            return (dy * std::cos(theta) + dz * std::sin(theta)) / directionLength;
        };
        const auto point = [&](double axial, double phase) {
            return project(model(axial, period * phase, maxDamping));
        };
        for (int segment = 0; segment < facets; ++segment) {
            const double a = double(segment) / facets, b = double(segment + 1) / facets;
            const double direction = facing((a + b) / 2);
            if ((direction >= 0) != front) continue;
            const auto opacity = static_cast<BYTE>((front ? 5 : 8) + 7 * std::abs(direction));
            const std::array<Gdiplus::PointF, 4> quad{
                point(-1.25, a), point(1.25, a), point(1.25, b), point(-1.25, b)};
            Gdiplus::SolidBrush fill(Gdiplus::Color(opacity, 124, 154, 183));
            g.FillPolygon(&fill, quad.data(), static_cast<INT>(quad.size()));
        }
        Gdiplus::Pen grid(Gdiplus::Color(front ? 110 : 43, 105, 135, 165), 0.85f * scale_);
        Gdiplus::Pen rim(Gdiplus::Color(front ? 169 : 82, 94, 124, 156), 1.2f * scale_);
        for (int station = 0; station <= 5; ++station) {
            const double axial = -1.25 + 0.5 * station;
            for (int segment = 0; segment < facets; ++segment) {
                const double a = double(segment) / facets, b = double(segment + 1) / facets;
                if ((facing((a + b) / 2) >= 0) == front)
                    g.DrawLine(station == 0 || station == 5 ? &rim : &grid, point(axial, a), point(axial, b));
            }
        }
        for (int meridian = 0; meridian < 12; ++meridian) {
            const double phase = double(meridian) / 12;
            if ((facing(phase) >= 0) == front)
                g.DrawLine(&grid, point(-1.25, phase), point(1.25, phase));
        }
    };
    cylinderGrid(false);
    const auto density = std::min(1.0, std::sqrt(4000000.0 / (double(plot_.Width) * plot_.Height)));
    const int width = std::max(1, int(plot_.Width * density)), height = std::max(1, int(plot_.Height * density));
    {
        auto& scene = *volume_;
        auto& cache = scene.cylindricalLayer;
        if (scene.cylinderSource != &data || scene.cylinderNested != nested) {
            scene.cylinderSource = &data;
            scene.cylinderNested = nested;
            cache.source = nullptr;
            scene.cylinderPoints.clear();
            scene.cylinderPoints.reserve(data.samples.size());
            for (const auto& sample : data.samples)
                scene.cylinderPoints.push_back(model(unitX(sample.point.x), sample.point.z, sample.point.y));
        }
        if (cache.update(data, camera, width, height, mode_)) {
            std::vector<float> front(cache.pixels.size(), -std::numeric_limits<float>::infinity());
            constexpr std::uint32_t colors[]{0xff346bab,0xffac582e,0xff15816e,0xff783393,0xffa13e60,0xff3e7834};
            for (std::size_t i = 0; i < data.samples.size(); ++i) {
                const auto& sample = data.samples[i];
                const auto& p = scene.cylinderPoints[i];
                const auto q = project(p);
                const double qx = (q.X - plot_.X) * density, qy = (q.Y - plot_.Y) * density;
                if (!(qx >= 0 && qx < width && qy >= 0 && qy < height)) continue;
                const auto pixel = std::size_t(qy) * width + std::size_t(qx);
                const auto depth = float(p.x * (ax.depth - origin.depth) + p.y * (ay.depth - origin.depth)
                    + p.z * (az.depth - origin.depth));
                if (depth < front[pixel]) continue;
                front[pixel] = depth;
                cache.pixels[pixel] = sample.rgba ? sample.rgba : (mode_ == 0
                    ? colors[sample.group % std::size(colors)] : 0xffb8b8b8u);
            }
        }
        Gdiplus::Bitmap image(width,height,width*4,PixelFormat32bppPARGB,reinterpret_cast<BYTE*>(cache.pixels.data()));
        g.DrawImage(&image,plot_.X,plot_.Y,plot_.Width,plot_.Height);
    }
    cylinderGrid(true);
    if (figure_->sweepCurves && (!nested || data.damping))
        drawProjectedCurves(g, *figure_->sweepCurves, showCurves_, showQCurves_, scale_, first, last, 0.0,
            [&](double x, double theta) { return project(model(unitX(x), theta, data.damping.value_or(0.0))); });
    const Gdiplus::Color ink(255,49,64,81);
    for (int tick = 0; tick <= 4; ++tick) {
        const double u = tick * 0.25;
        const auto p = project(model(-1.25 + 2.5*u, -period/4, maxDamping));
        sweepboard::plainText(g, sweepNumberText(first + (last-first)*u,5), p.X, p.Y+12*scale_, 12*scale_, ink,
            Gdiplus::StringAlignmentCenter, Gdiplus::StringAlignmentCenter);
    }
    spatialParameterAxis_ = SpatialParameterAxis{project(model(-1.25, -period / 4, maxDamping)),
        project(model(1.25, -period / 4, maxDamping)), first, last};
    drawSpatialSelection(g);
    const auto angleLabels = std::array<std::wstring,4>{L"0", L"π/2", L"π", L"−π/2"};
    for (int tick = 0; tick < 4; ++tick) {
        const double v = (tick == 3 ? -1 : tick) * period / 4;
        const auto p = project(model(1.29, v, maxDamping));
        auto label = std::abs(period - 6.283185307179586) < 1e-9
            ? angleLabels[static_cast<std::size_t>(tick)] : sweepNumberText(v, 4);
        sweepboard::plainText(g, label, p.X + 15*scale_, p.Y, 12*scale_, ink, Gdiplus::StringAlignmentCenter, Gdiplus::StringAlignmentCenter);
    }
    // Find the two silhouettes across the cylinder's projected axis. A bracket
    // occupies the first free longitudinal slot on either side of its cylinder.
    const double ux = ax.x - origin.x, uy = ax.y - origin.y;
    const double sideAngle = std::atan2(ux * (az.y - origin.y) - uy * (az.x - origin.x),
        ux * (ay.y - origin.y) - uy * (ay.x - origin.x));
    constexpr double pi = 3.141592653589793;
    std::map<double, std::array<std::vector<double>, 2>> endsByCylinder;
    struct CircularTrack { const Figure::SweepRun* run{}; double damping{}, scale{1}; };
    std::vector<CircularTrack> tracks;
    for (const auto& run : runs_) {
        if (!nested) tracks.push_back({&run});
        else if (const auto found = data.jobSlices.find(run.sweepId);
                 found != data.jobSlices.end() && !found->second.perpendicular)
            tracks.push_back({&run, found->second.coordinate, found->second.scale});
    }
    std::sort(tracks.begin(), tracks.end(), [](const auto& a, const auto& b) {
        return a.run->x0 * a.scale < b.run->x0 * b.scale;
    });
    for (const auto& track : tracks) {
        const auto& run = *track.run;
        const double left = std::max(first, run.x0 * track.scale);
        const double right = std::min(last, run.x1 * track.scale);
        if (!(right > left)) continue;
        auto& ends = endsByCylinder[track.damping];
        const double projectedLength = 2.5 * std::hypot(ux, uy);
        const double labelSpan = axialSpan * std::min(1.0, (sweepboard::measurePlain(g, sweepboard::utf16(run.label),
            11 * scale_) + 8 * scale_) / std::max(1.0, projectedLength));
        const double centre = (left + right) * 0.5;
        const double occupiedLeft = std::min(left, centre - labelSpan / 2);
        const double occupiedRight = std::max(right, centre + labelSpan / 2);
        const auto slot = [&](std::size_t side) {
            const auto& rows = ends[side];
            return static_cast<std::size_t>(std::find_if(rows.begin(), rows.end(), [&](double edge) {
                return edge + axialSpan * 0.02 < occupiedLeft;
            }) - rows.begin());
        };
        const auto rowA = slot(0), rowB = slot(1);
        const std::size_t side = rowA <= rowB ? 0 : 1;
        const std::size_t row = std::min(rowA, rowB);
        if (row == ends[side].size()) ends[side].push_back(occupiedRight);
        else ends[side][row] = occupiedRight;
        const double ringRadius = nested ? sweepCylinderRadius(track.damping, maxDamping) : 1.0;
        const double railRadius = ringRadius + 0.10 + row * 0.12;
        const double theta = sideAngle + side * pi;
        const auto position = [&](double value, double angle, double radius) {
            return project({unitX(value), radius * std::cos(angle), radius * std::sin(angle)});
        };
        const auto a = position(left, theta, railRadius), b = position(right, theta, railRadius);
        const auto colour = sweepRunColour(run.sweepId);
        Gdiplus::Pen pending(Gdiplus::Color(170, 103, 116, 131), 2 * scale_);
        Gdiplus::Pen progress(colour, 2 * scale_);
        Gdiplus::Pen bracket(Gdiplus::Color(185, colour.GetR(), colour.GetG(), colour.GetB()), scale_);
        g.DrawLine(&pending, a, b);
        for (const auto& [firstPublished, lastPublished] : run.published) {
            const double start = std::max(left, firstPublished * track.scale), end = std::min(right, lastPublished * track.scale);
            if (end > start) g.DrawLine(&progress, position(start, theta, railRadius), position(end, theta, railRadius));
        }
        for (const double value : {left, right}) {
            std::array<Gdiplus::PointF, 13> arc;
            for (std::size_t step = 0; step < arc.size(); ++step) {
                const double t = double(step) / (arc.size() - 1);
                arc[step] = position(value, theta + (side ? -0.30 : 0.30) * t,
                    railRadius + (ringRadius - railRadius) * t);
            }
            g.DrawLines(&bracket, arc.data(), static_cast<INT>(arc.size()));
        }
        drawRunLabel(g, a, b, run, scale_, colour);
    }
    g.Restore(saved);
    std::wstring caption = xLabel_ == "gamma" ? L"Normalized driving amplitude γ" : sweepboard::utf16(xLabel_);
    caption += L" · " + sweepboard::utf16(yLabel_) + L" on T¹";
    if (nested) caption += L" · radius increases with damping β";
    sweepboard::plainText(g, caption, plot_.X + plot_.Width/2, plot_.GetBottom() + 16*scale_,
        13*scale_, ink, Gdiplus::StringAlignmentCenter, Gdiplus::StringAlignmentCenter);
}

}  // namespace dsl
