#include "dynsyslab_viewer/SweepFigure.hpp"
#include "SweepVolumeState.hpp"
#include "dynsyslab_viewer/MathTextDrawing.hpp"
#include "Plot3DDrawing.hpp"
#include "SweepBoard.hpp"
#include "SweepOverviewCache.hpp"
#include <dynsyslab/core/Json.hpp>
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

std::shared_ptr<const CachedVolumePreview> cacheVolumePreview(const SweepVolumeSource& source,
    std::size_t depth, const std::atomic<bool>& cancelled) {
    auto axes = source.initialAxes;
    if (depth >= axes.size() || axes[depth].choices.empty()) {
        if (source.statusPath.empty()) return {};
        axes = readSweepSheetCatalog(source.root,
            dynsyslab::core::json::load(source.statusPath.wstring())).axes;
    }
    if (depth >= axes.size()) return {};
    auto result = std::make_shared<CachedVolumePreview>();
    result->axis = std::move(axes[depth]);
    constexpr std::size_t cacheBudget = 64u * 1024u * 1024u;
    std::size_t cachedBytes = 0;
    for (const auto& choice : result->axis.choices) {
        if (cancelled) return {};
        if (choice.value == result->axis.current) continue;
        SweepView bounds;
        const auto read = [&](const auto& path) {
            return readSweepOverview(path.lexically_normal().generic_u8string() + "|sweep_composite", bounds, false);
        };
        // Read all saved colour layers in the worker so changing palette can
        // reuse the same physical points in either projection.
        auto frame = read(choice.source);
        for (const auto& alternative : choice.cacheAlternatives) {
            if (frame || cancelled) break;
            frame = read(alternative);
        }
        if (frame && frame->request.projection.axis.empty() && frame->pixelBytes() <= cacheBudget - cachedBytes) {
            cachedBytes += frame->pixelBytes();
            result->sheets.emplace_back(choice.value * result->axis.parameter.displayScale, std::move(frame));
        }
    }
    return result->sheets.empty() ? nullptr : result;
}

Plot3DBounds boundsOf(const SweepVolume& volume) {
    auto low = volume.samples.front().point;
    auto high = low;
    for (const auto& sample : volume.samples) {
        const auto& p = sample.point;
        low = {std::min(low.x,p.x),std::min(low.y,p.y),std::min(low.z,p.z)};
        high = {std::max(high.x,p.x),std::max(high.y,p.y),std::max(high.z,p.z)};
    }
    for (const auto& sheet : volume.sheets)
        if (!sheet.perpendicular) {
            low.y = std::min(low.y, sheet.coordinate);
            high.y = std::max(high.y, sheet.coordinate);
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

}  // namespace


void SweepPlot::toggleVolume() {
    if (!figure_ || !figure_->sweep().sweepVolumeSource) return;
    if (!volume_) volume_ = std::make_shared<VolumeState>();
    volume_->shown = !volume_->shown;
    selectVolumeData();
}

bool SweepPlot::volumeShown() const { return volume_ && volume_->shown; }
bool SweepPlot::circleDomain() const { return volume_ && volume_->circle; }
bool SweepPlot::spatialSweepShown() const { return volumeShown() || circleDomain(); }

bool SweepPlot::circleAvailable() const {
    if (!figure_ || !figure_->sweep().sweepVolumeSource || !(figure_->sweep().sweepWrapPeriod > 0)) return false;
    return true;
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
    if (!volumeShown() || !figure_ || !figure_->sweep().sweepVolumeSource) return;
    const auto count = volume_->data ? volume_->data->axes.size()
        : figure_->sweep().sweepVolumeSource->initialAxes.size();
    if (count < 2) return;
    volume_->depth = (volume_->depth + 1) % count;
    selectVolumeData();
}

std::wstring SweepPlot::volumeAxisLabel() const {
    if (!volumeShown() || !figure_ || !figure_->sweep().sweepVolumeSource) return L"Depth";
    if (volume_->data && volume_->depth < volume_->data->axes.size())
        return sweepboard::utf16(volume_->data->axes[volume_->depth].label);
    const auto& hints = figure_->sweep().sweepVolumeSource->initialAxes;
    if (volume_->depth < hints.size()) return sweepboard::utf16(hints[volume_->depth].parameter.label);
    return L"Depth";
}

bool SweepPlot::detailPending() const {
    return (rasterWorker_ && rasterWorker_->pending()) || selection_->busy() ||
        (spatialSweepShown() && (volume_->pending.valid() || volume_->chromeDirty));
}

bool SweepPlot::volumeChanged() const {
    if (!spatialSweepShown()) return false;
    const auto& scene = *volume_;
    const auto depth = volumeRequestDepth();
    const bool previewReady = (!scene.data || scene.data->selected != depth)
        && scene.previewMailbox && scene.requestedDepth == depth
        && std::atomic_load(scene.previewMailbox.get()) != scene.combinedCachedSheets;
    return scene.chromeDirty || previewReady || (scene.pending.valid()
        && scene.pending.wait_for(std::chrono::seconds(0)) == std::future_status::ready);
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

void SweepPlot::alignVolume(int axis) {
    if (!volumeShown()) return;
    rememberVolume();
    (circleDomain() ? volume_->circleCamera : volume_->camera).alignAxis(axis);
}

void SweepPlot::drawOrientation(Gdiplus::Graphics& g) {
    const Plot3DViewport viewport{plot_.X, plot_.Y, plot_.Width, plot_.Height};
    const auto& camera = circleDomain() ? volume_->circleCamera : volume_->camera;
    const auto controls = plot3DOrientationControls(viewport, scale_);
    const std::array<const wchar_t*, 4> descriptions{L"Align along X. Click again for the opposite side.",
        L"Align along Y. Click again for the opposite side.", L"Align along Z. Click again for the opposite side.",
        L"Restore the default 3D view."};
    auto highlight = Plot3DControl::none;
    for (int i = 0; i < 4; ++i) {
        const auto& control = controls[i];
        if (control.control == Plot3DControl::none) continue;
        hits_.push_back({{float(control.left), float(control.top), float(control.width), float(control.height)},
            -25-i, descriptions[i]});
        if (toolbarFocus_ == -25-i) highlight = control.control;
    }
    drawPlot3DOrientation(g, viewport, camera, scale_, highlight);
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
void SweepPlot::zoomVolume(double multiplier, gesture::Axis axis) {
    if (!spatialSweepShown()) return;
    auto& camera = circleDomain() ? volume_->circleCamera : volume_->camera;
    if (axis == gesture::Axis::all) { camera.zoomBy(multiplier); return; }
    const auto f = gesture::axisFactors(axis, multiplier);
    camera.scaleAxes(f.x, f.y, f.z);
}
void SweepPlot::orbitVolume(double dx, double dy) {
    if (spatialSweepShown()) (circleDomain() ? volume_->circleCamera : volume_->camera).orbit(dx, dy);
}

void SweepPlot::panVolume(double dx, double dy) {
    if (spatialSweepShown()) (circleDomain() ? volume_->circleCamera : volume_->camera).pan(dx, dy, {plot_.X, plot_.Y, plot_.Width, plot_.Height});
}

void SweepPlot::invalidateVolumeProjection() {
    if (!volume_) return;
    auto& scene = *volume_;
    scene.planarLayer.source = scene.cylindricalLayer.source = scene.cylinderSource = nullptr;
}

double SweepPlot::spatialParameter(POINT point) const {
    if (!spatialParameterAxis_) return std::numeric_limits<double>::quiet_NaN();
    const auto& axis = *spatialParameterAxis_;
    const double dx = axis.right.X - axis.left.X, dy = axis.right.Y - axis.left.Y;
    const double lengthSquared = dx * dx + dy * dy;
    if (lengthSquared < 64) return std::numeric_limits<double>::quiet_NaN();
    const double t = std::clamp(((point.x - axis.left.X) * dx + (point.y - axis.left.Y) * dy) /
        lengthSquared, 0.0, 1.0);
    return parameterOf(shownX(axis.first) + t * (shownX(axis.last) - shownX(axis.first)));
}

void SweepPlot::drawSpatialSelection(Gdiplus::Graphics& g) const {
    if (!selectSweep_ || !spatialParameterAxis_) return;
    const auto& a = *spatialParameterAxis_;
    Gdiplus::Pen axis(Gdiplus::Color(190, 37, 125, 224), 2 * scale_);
    g.DrawLine(&axis, a.left, a.right);
    if (!box_ || !(a.last > a.first)) return;
    const auto project = [&](POINT point) {
        const double range = shownX(a.last) - shownX(a.first);
        const double t = range > 0 ? (shownX(spatialParameter(point)) - shownX(a.first)) / range : 0;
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
    if (raster_ && (raster_->complete || !frame) && raster_->request.projection.axis.empty()
        && !logAxis_ && raster_->request.projection.view.x0 == home_.x0
        && raster_->request.projection.view.x1 == home_.x1
        && (!frame || (sweepData_ && raster_->sourceRevision == sweepData_->revision && frame->sourceRevision != sweepData_->revision))) frame = raster_;
    if (frame && frame->request.projection.axis.empty()
        && (scene.previewFrame != frame || scene.previewMode != mode_)) {
        scene.previewFrame = frame;
        scene.previewMode = mode_;
        auto preview = std::make_shared<SweepVolume>();
        preview->wrapPeriod = figure_->sweep().sweepWrapPeriod;
        preview->sampleCount = frame->visible;
        const auto& projection = frame->request.projection;
        const auto& pixels = frame->pixelsFor(mode_).empty() ? frame->pixelsFor(0) : frame->pixelsFor(mode_);
        if (!pixels.empty()) {
            const auto& view = projection.view;
            const double dx = (view.x1 - view.x0) / projection.width;
            const double dy = (view.y1 - view.y0) / projection.height;
            preview->previewStepX = dx;
            preview->previewStepY = dy;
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
        preview->wrapPeriod = figure_->sweep().sweepWrapPeriod;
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
                scene.previewMailbox.reset();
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
        && !scene.pending.valid() && figure_ && figure_->sweep().sweepVolumeSource && !cachedCurrent
        && (scene.requestedEpoch != volumeEpoch_ || scene.requestedDepth != desired)) {
        if (cached != scene.cache.end()) scene.data = cached->second.second;
        scene.requestedEpoch = volumeEpoch_;
        scene.requestedDepth = desired;
        scene.error.clear();
        scene.cancellation = std::make_shared<std::atomic<bool>>(false);
        auto source = figure_->sweep().sweepVolumeSource;
        const bool omitAnchor = sweepData_ || !rawX_.empty();
        scene.previewMailbox = std::make_shared<std::shared_ptr<const CachedVolumePreview>>();
        std::packaged_task<SweepVolume()> task([source, depth = desired, omitAnchor, cancel = scene.cancellation,
                                              mailbox = scene.previewMailbox] {
            SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
            if (omitAnchor && depth != kSweepSection) {
                try { std::atomic_store(mailbox.get(), cacheVolumePreview(*source, depth, *cancel)); }
                catch (const std::exception&) { /* Exact loading still runs. */ }
            }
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
    const auto cachedSheets = !source && scene.previewMailbox && scene.requestedDepth == desired
        ? std::atomic_load(scene.previewMailbox.get()) : nullptr;
    if (!scene.combined || scene.preview != scene.combinedPreview || source != scene.combinedSource
        || cachedSheets != scene.combinedCachedSheets || mode_ != scene.combinedMode
        || desired != scene.combinedDepth || (!source && scene.combinedHints != figure_->sweep().sweepVolumeSource)) {
        auto combined = source ? std::make_shared<SweepVolume>(*source) : std::make_shared<SweepVolume>();
        if (!source && desired != kSweepSection && figure_->sweep().sweepVolumeSource) {
            const auto& hints = figure_->sweep().sweepVolumeSource->initialAxes;
            if (desired < hints.size()) {
                for (const auto& hint : hints) combined->axes.push_back(hint.parameter);
                const auto& axis = hints[desired];
                combined->selected = desired;
                combined->anchorDepth = axis.current * axis.parameter.displayScale;
                for (const auto& choice : axis.choices)
                    combined->sheets.push_back({choice.value * axis.parameter.displayScale, false});
            }
        }
        if (cachedSheets) {
            const auto& axis = cachedSheets->axis;
            combined->selected = desired;
            combined->anchorDepth = axis.current * axis.parameter.displayScale;
            if (combined->axes.size() <= desired) combined->axes.resize(desired + 1);
            combined->axes[desired] = axis.parameter;
            for (const auto& [depth, frame] : cachedSheets->sheets) {
                const auto& layer = frame->pixelsFor(mode_).empty() ? frame->pixelsFor(0) : frame->pixelsFor(mode_);
                if (layer.empty()) continue;
                const auto& p = frame->request.projection;
                const int stride = 2;
                const double dx = (p.view.x1 - p.view.x0) / p.width;
                const double dy = (p.view.y1 - p.view.y0) / p.height;
                for (int row = 0; row < p.height; row += stride)
                    for (int col = 0; col < p.width; col += stride) {
                        const auto rgba = layer[std::size_t(row) * p.width + col];
                        if (rgba >> 24)
                            combined->samples.push_back({{p.view.x0 + (col + .5) * dx, depth,
                                p.view.y1 - (row + .5) * dy}, 0, rgba, float(stride * dx), float(stride * dy)});
                    }
                combined->sampleCount += frame->visible;
                combined->sheets.push_back({depth, false});
            }
        }
        if (scene.preview && !scene.preview->samples.empty()) {
            const double depth = combined->anchorDepth.value_or(0.0);
            combined->samples.reserve(combined->samples.size() + scene.preview->samples.size());
            for (auto sample : scene.preview->samples) {
                sample.point.y = depth;
                combined->samples.push_back(sample);
            }
            combined->sampleCount += scene.preview->sampleCount;
            combined->wrapPeriod = scene.preview->wrapPeriod;
            combined->previewStepX = scene.preview->previewStepX;
            combined->previewStepY = scene.preview->previewStepY;
            combined->sheets.push_back({depth, false});
        }
        scene.planarLayer.source = scene.cylindricalLayer.source = scene.cylinderSource = nullptr;
        scene.combined = std::move(combined);
        scene.combinedPreview = scene.preview;
        scene.combinedSource = source;
        scene.combinedHints = figure_->sweep().sweepVolumeSource;
        scene.combinedDepth = desired;
        scene.combinedCachedSheets = cachedSheets;
        scene.combinedMode = mode_;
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
        const SweepFigure::SweepRun* run{};
        double slice{}, scale{1}, first{}, last{};
        bool perpendicular{};
    };
    std::vector<SliceTrack> tracks;
    const auto addTrack = [&](const SweepFigure::SweepRun& run, double slice, double scale, bool perpendicular) {
        const auto first = run.x0 * scale, last = run.x1 * scale;
        tracks.push_back({&run, slice, scale, std::min(first, last), std::max(first, last), perpendicular});
    };
    for (const auto& run : runs_) {
        if (const auto slice = anchor.jobSlices.find(run.sweepId); slice != anchor.jobSlices.end())
            addTrack(run, slice->second.coordinate, slice->second.scale, slice->second.perpendicular);
        else if (!source)
            addTrack(run, anchor.samples.front().point.y, 1, false);
    }
    for (const auto& [id, slice] : anchor.jobSlices)
        if (slice.snapshot.status != "completed"
            && std::none_of(runs_.begin(), runs_.end(), [&](const auto& run) { return run.sweepId == id; }))
            addTrack(slice.snapshot, slice.coordinate, slice.scale, slice.perpendicular);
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
    const double aspect = std::clamp(double(plot_.Width) / std::max(1.f, plot_.Height), 0.7, 3.5);
    const double shownFirst = shownX(low.x), shownLast = shownX(high.x);
    const double shownSpan = std::max(1e-12, shownLast - shownFirst);
    const double depthSpan = high.y - low.y;
    const double faceOnScale = 0.42 * std::max(1.0, std::min(double(plot_.Width), 0.74 * plot_.Height));
    const double zPerPixel = (high.z - low.z) / (1.76 * faceOnScale);
    const double faceOnWidth = 1.76 * aspect * faceOnScale;
    const double faceOnDepth = 0.96 * faceOnScale;
    struct LabelSlot {
        const SliceTrack* track{};
        double first{}, last{}, width{}, desired{};
        std::wstring label;
    };
    struct LabelRow { std::vector<LabelSlot> labels; double used{}, gap{}, planePixels{}; };
    std::map<std::pair<bool, double>, std::vector<LabelSlot>> labelsBySheet;
    const float labelStep = 18 * scale_;
    const auto along = [&](double value, bool perpendicular) {
        return perpendicular ? (value - low.y) / depthSpan : (shownX(value) - shownFirst) / shownSpan;
    };
    for (const auto& track : tracks) {
        const double first = std::max(track.first, track.perpendicular ? low.y : low.x);
        const double last = std::min(track.last, track.perpendicular ? high.y : high.x);
        const double planePixels = track.perpendicular ? faceOnDepth : faceOnWidth;
        if (planePixels < 30 * scale_ || !(last > first)
            || (track.perpendicular && (track.slice < low.x || track.slice > high.x))) continue;
        auto label = sweepboard::utf16(track.run->label);
        const double width = std::min(1.0, (sweepboard::measurePlain(g, label, 11 * scale_) + 8 * scale_) / planePixels);
        const double a = along(first, track.perpendicular), b = along(last, track.perpendicular);
        labelsBySheet[{track.perpendicular, track.slice}].push_back({&track, a, b, width, (a + b) / 2,
            std::move(label)});
    }
    std::vector<LabelRow> bottomRows, topRows;
    const auto maxRows = static_cast<std::size_t>(std::max(2.0f, std::floor(plot_.Height / (3 * labelStep))));
    for (auto& [sheet, labels] : labelsBySheet) {
        const double planePixels = sheet.first ? faceOnDepth : faceOnWidth;
        const double gap = 6 * scale_ / planePixels;
        std::stable_sort(labels.begin(), labels.end(), [](const auto& a, const auto& b) { return a.width > b.width; });
        std::vector<LabelRow> rows;
        for (auto& label : labels) {
            const auto row = std::find_if(rows.begin(), rows.end(), [&](const auto& candidate) {
                return candidate.used + gap + label.width <= 1;
            });
            if (row == rows.end()) rows.push_back({{std::move(label)}, label.width, gap, planePixels});
            else {
                row->used += gap + label.width;
                row->labels.push_back(std::move(label));
            }
        }
        for (auto& row : rows) {
            if (bottomRows.size() + topRows.size() >= maxRows) break;
            // A row belongs to exactly one slice, even when another slice
            // projects over it in a face-on view.
            auto& side = bottomRows.size() <= 2 * topRows.size() ? bottomRows : topRows;
            side.push_back(std::move(row));
        }
    }
    const float inset = std::min(48 * scale_, plot_.Height / 8);
    const float topPadding = inset + labelStep * static_cast<float>(topRows.size());
    const float bottomPadding = inset + labelStep * static_cast<float>(bottomRows.size())
        + (bottomRows.empty() ? 0.f : 12 * scale_);
    const Plot3DViewport viewport{plot_.X, plot_.Y + topPadding, plot_.Width,
        std::max(1.f, plot_.Height - topPadding - bottomPadding)};
    // Scale the amplitude–state sheet to the 2D panel's proportions. Depth
    // gets a shallower display scale; its ticks retain physical coordinates.
    Plot3DBounds projectionBounds = bounds;
    const auto projectionRange = [](double& lo, double& hi, double halfSpan) {
        const double centre = (lo + hi) * 0.5;
        const double halfRange = (hi - lo) * 0.5 / halfSpan;
        lo = centre - halfRange;
        hi = centre + halfRange;
    };
    projectionBounds.minimum.x = shownFirst;
    projectionBounds.maximum.x = shownFirst + shownSpan;
    projectionRange(projectionBounds.minimum.x, projectionBounds.maximum.x, 0.88 * aspect);
    projectionRange(projectionBounds.minimum.y, projectionBounds.maximum.y, 0.48);
    projectionRange(projectionBounds.minimum.z, projectionBounds.maximum.z, 0.88);
    const auto projectShown = [&](Plot3DPoint p) {
        if (reflectDepth) p.y = low.y + high.y - p.y;
        const auto xy = scene.camera.project(p, projectionBounds, viewport);
        return Gdiplus::PointF(static_cast<float>(xy.x), static_cast<float>(xy.y));
    };
    const auto project = [&](Plot3DPoint p) {
        p.x = shownX(p.x);
        return projectShown(p);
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
    if (stripes_) {
        Gdiplus::SolidBrush shade(Gdiplus::Color(30, 94, 138, 191));
        for (std::size_t i = 0; i + 1 < clock_.size(); i += 2) {
            const double a = std::max(low.x, clock_[i]), b = std::min(high.x, clock_[i+1]);
            if (!(b > a)) continue;
            const std::array<Gdiplus::PointF, 4> stripe{project({a, sheetDepth, low.z}),
                project({b, sheetDepth, low.z}), project({b, sheetDepth, high.z}), project({a, sheetDepth, high.z})};
            g.FillPolygon(&shade, stripe.data(), static_cast<INT>(stripe.size()));
        }
    }
    const int width = std::max(1, static_cast<int>(plot_.Width));
    const int height = std::max(1, static_cast<int>(plot_.Height));
    if (std::uint64_t(width) * height <= 8u * 1024u * 1024u) {
        auto& cache = scene.planarLayer;
        if (cache.update(anchor, scene.camera, width, height, mode_, {topPadding, viewport.height, low.y, high.y})) {
            constexpr std::uint32_t colors[]{0x286cc0,0xd56129,0x008e78,0x77389e,0xac3159,0x388729};
            constexpr auto paletteSize = sizeof(colors) / sizeof(*colors);
            std::vector<bool> currentSheet(cache.pixels.size());
            for (const auto& sample : anchor.samples) {
                const auto& p = sample.point;
                const double fx = (shownX(p.x) - shownFirst) / shownSpan;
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
    if (figure_->sweep().sweepCurves)
        drawProjectedCurves(g, *figure_->sweep().sweepCurves, showCurves_, showQCurves_, showKCurves_, scale_, low.x, high.x,
            anchor.wrapPeriod, [&](double x, double theta) {
                return project({x, sheetDepth, theta});
            });
    std::vector<Gdiplus::RectF> axisText;
    const auto axis = [&](const Gdiplus::PointF& a, const Gdiplus::PointF& b,
                          const std::wstring& label, double minimum, double maximum, Gdiplus::PointF outside,
                          bool vertical = false, int divisions = 4, bool logarithmic = false) {
        if (std::hypot(a.X-b.X, a.Y-b.Y) < 8*scale_) return;
        Gdiplus::Pen pen(Gdiplus::Color(255,79,92,109), 1.2f);
        g.DrawLine(&pen, a, b);
        const int precision = std::clamp(SweepPlot::decimals(std::abs(maximum - minimum) / divisions), 4, 9);
        for (int tick = 0; tick <= divisions; ++tick) {
            const float f = static_cast<float>(tick) / divisions;
            const auto pos = Gdiplus::PointF(a.X + f * (b.X - a.X), a.Y + f * (b.Y - a.Y));
            g.DrawLine(&pen, pos, {pos.X + outside.X * 4 * scale_, pos.Y + outside.Y * 4 * scale_});
            const double tickValue = minimum + f * (maximum - minimum);
            const auto value = logarithmic
                ? logTickText(parameterOf(tickValue))
                : sweepNumberText(tickValue, precision);
            float x = pos.X + outside.X * 29 * scale_, y = pos.Y + outside.Y * 10 * scale_;
            const auto size = measureMathTextPixels(g, value, 11 * scale_);
            Gdiplus::RectF labelBounds(x - size.Width / 2 - 3 * scale_, y - 8 * scale_,
                size.Width + 6 * scale_, 16 * scale_);
            const auto occupied = [&](const Gdiplus::RectF& box) {
                return std::any_of(axisText.begin(), axisText.end(),
                    [&](const auto& other) { return other.IntersectsWith(box); });
            };
            for (int shift = 0; shift < 6 && occupied(labelBounds); ++shift)
                labelBounds.Offset(outside.X * 14 * scale_, outside.Y * 15 * scale_);
            if (occupied(labelBounds)) continue;
            x = labelBounds.X + labelBounds.Width / 2;
            y = labelBounds.Y + labelBounds.Height / 2;
            axisText.push_back(labelBounds);
            drawMathTextPixels(g, value, {x - 32 * scale_, y - 8 * scale_, 64 * scale_, 16 * scale_}, 11 * scale_, text,
                               Gdiplus::StringAlignmentCenter);
        }
        const float x = (a.X + b.X) * 0.5f + outside.X * 64 * scale_;
        const float y = (a.Y + b.Y) * 0.5f + outside.Y * 31 * scale_;
        const auto titleSize = measureMathTextPixels(g, label, 14 * scale_);
        if (vertical) {
            axisText.emplace_back(x - 11 * scale_, y - titleSize.Width / 2 - 3 * scale_,
                22 * scale_, titleSize.Width + 6 * scale_);
            const auto savedAxis = g.Save();
            g.TranslateTransform(x, y);
            g.RotateTransform(outside.X < 0 ? -90.f : 90.f);
            drawMathTextPixels(g, label, {-120 * scale_, -10 * scale_, 240 * scale_, 20 * scale_},
                14 * scale_, text, Gdiplus::StringAlignmentCenter);
            g.Restore(savedAxis);
        } else {
            const float margin = std::min(55 * scale_, plot_.Width / 2);
            const float titleX = std::clamp(x, plot_.X + margin, plot_.GetRight() - margin);
            Gdiplus::RectF titleBounds(titleX - titleSize.Width / 2 - 3 * scale_, y - 11 * scale_,
                titleSize.Width + 6 * scale_, 22 * scale_);
            for (int shift = 0; shift < 6 && std::any_of(axisText.begin(), axisText.end(),
                    [&](const auto& occupied) { return occupied.IntersectsWith(titleBounds); }); ++shift)
                titleBounds.Offset(0, 14 * scale_);
            axisText.push_back(titleBounds);
            const float titleY = titleBounds.Y + titleBounds.Height / 2;
            drawMathTextPixels(g, label, {titleX - 120 * scale_, titleY - 10 * scale_, 240 * scale_, 20 * scale_},
                14 * scale_, text, Gdiplus::StringAlignmentCenter);
        }
    };
    const auto depth = anchor.selected < anchor.axes.size() ? anchor.axes[anchor.selected].label : std::string("Depth");
    auto xName = xLabel_ == "gamma" ? L"\\text{Normalized driving amplitude }\\gamma"
                                          : sweepboard::utf16(sweepMathLabel(xLabel_));
    if (logAxis_) xName += L"\\text{ (log distance)}";
    const auto yName = yLabel_ == "theta (wrapped)" ? L"\\text{Angle }\\theta\\text{ (rad)}"
                                                  : sweepboard::utf16(sweepMathLabel(yLabel_));
    const auto first = project({low.x, front, low.z}), last = project({high.x, front, low.z});
    const bool xIncreasesRight = first.X <= last.X;
    const double verticalX = xIncreasesRight ? low.x : high.x;
    const double depthX = verticalX;
    const auto depthBack = project({depthX, back, low.z});
    const auto depthFront = project({depthX, front, low.z});
    axis(first, last, xName, shownFirst, shownLast, {0, 1}, false, 4, logAxis_);
    if (anchor.selected < anchor.axes.size())
        axis(depthFront, depthBack, LR"(\text{)" + sweepboard::utf16(depth) + L"}", front, back, {-0.80f, 1.20f}, false, 2);
    axis(project({verticalX, front, low.z}), project({verticalX, front, high.z}),
        yName, low.z, high.z, {-1, 0}, true);
    std::vector<std::string> ids;
    for (const auto& track : tracks) ids.push_back(track.run->sweepId);
    const auto colours = sweepRunColours(std::move(ids));
    struct PlacedLabel {
        const LabelSlot* label;
        Gdiplus::PointF topLeft, topRight, bottomLeft;
        float width{}, height{};
    };
    std::vector<PlacedLabel> placedLabels;
    const auto links = g.Save();
    for (const auto& bound : axisText) g.ExcludeClip(bound);
    const auto drawRows = [&](std::vector<LabelRow>& rows, bool below) {
        const double edge = below ? low.z : high.z;
        const double outward = below ? -1 : 1;
        const auto at = [&](const LabelSlot& label, double x, double z) {
            const auto& track = *label.track;
            return track.perpendicular ? projectShown({shownX(track.slice), low.y + x * depthSpan, z})
                : projectShown({shownFirst + x * shownSpan, track.slice, z});
        };
        const float textHeight = 15 * scale_;
        const double halfHeight = textHeight * zPerPixel / 2;
        for (std::size_t i = 0; i < rows.size(); ++i) {
            auto& row = rows[i];
            std::stable_sort(row.labels.begin(), row.labels.end(), [](const auto& a, const auto& b) {
                return a.desired < b.desired;
            });
            const double rowZ = edge + outward * zPerPixel
                * ((below ? 58 : 18) * scale_ + static_cast<double>(i) * labelStep);
            const double labelEdge = rowZ - outward * halfHeight;
            const double rail = labelEdge - outward * 5 * scale_ * zPerPixel;
            double occupied = 0;
            for (const auto& label : row.labels) {
                const double left = std::clamp(label.desired - label.width / 2, occupied,
                    std::max(occupied, 1 - row.used));
                const double right = left + label.width, centre = (left + right) / 2;
                occupied = right + row.gap;
                row.used -= label.width + row.gap;
                const auto& run = *label.track->run;
                const auto colour = colours.at(run.sweepId);
                Gdiplus::Pen pending(Gdiplus::Color(145, 107, 118, 130), 1.5f * scale_);
                Gdiplus::Pen extent(Gdiplus::Color(162, colour.GetR(), colour.GetG(), colour.GetB()), scale_);
                Gdiplus::Pen published(colour, 2 * scale_);
                const auto a = at(label, label.first, rail), b = at(label, label.last, rail);
                g.DrawLine(&extent, at(label, centre, labelEdge), at(label, centre, rail));
                g.DrawLine(&extent, at(label, std::min(centre, label.first), rail),
                    at(label, std::max(centre, label.last), rail));
                g.DrawLine(&pending, a, b);
                for (const auto& [first, last] : run.published) {
                    const double lo = std::max(label.first, along(first * label.track->scale, label.track->perpendicular));
                    const double hi = std::min(label.last, along(last * label.track->scale, label.track->perpendicular));
                    if (lo < hi) g.DrawLine(&published, at(label, lo, rail), at(label, hi, rail));
                }
                g.DrawLine(&extent, a, at(label, label.first, edge));
                g.DrawLine(&extent, b, at(label, label.last, edge));
                // The full text rectangle lies in the same world plane as the
                // run. Reverse its horizontal basis from the rear to stay legible.
                auto p = at(label, left, rowZ + halfHeight);
                auto q = at(label, right, rowZ + halfHeight);
                const bool reversed = p.X > q.X;
                if (reversed) std::swap(p, q);
                placedLabels.push_back({&label, p, q, at(label, reversed ? right : left, rowZ - halfHeight),
                    static_cast<float>(label.width * row.planePixels), textHeight});
            }
        }
    };
    drawRows(bottomRows, true);
    drawRows(topRows, false);
    Gdiplus::Font jobFont(L"Segoe UI", 11 * scale_, Gdiplus::FontStyleRegular, Gdiplus::UnitPixel);
    Gdiplus::StringFormat jobText;
    jobText.SetLineAlignment(Gdiplus::StringAlignmentCenter);
    jobText.SetAlignment(Gdiplus::StringAlignmentCenter);
    jobText.SetTrimming(Gdiplus::StringTrimmingEllipsisCharacter);
    jobText.SetFormatFlags(Gdiplus::StringFormatFlagsNoWrap);
    const Gdiplus::SolidBrush jobFace(Gdiplus::Color(238, 255, 255, 255));
    for (const auto& item : placedLabels) {
        const auto& p = item.topLeft;
        const float ux = (item.topRight.X - p.X) / item.width, uy = (item.topRight.Y - p.Y) / item.width;
        const float vx = (item.bottomLeft.X - p.X) / item.height, vy = (item.bottomLeft.Y - p.Y) / item.height;
        // Edge-on text has no readable projected area.
        if (std::abs(ux * vy - uy * vx) < 0.09f) continue;
        Gdiplus::Matrix transform(ux, uy, vx, vy, p.X, p.Y);
        const auto labelState = g.Save();
        g.MultiplyTransform(&transform);
        const Gdiplus::RectF local(0, 0, item.width, item.height);
        g.FillRectangle(&jobFace, local);
        const Gdiplus::SolidBrush ink(colours.at(item.label->track->run->sweepId));
        g.DrawString(item.label->label.c_str(), -1, &jobFont, local, &jobText, &ink);
        g.Restore(labelState);
    }
    g.Restore(links);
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

}  // namespace dsl
