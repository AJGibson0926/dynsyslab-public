#include "SweepPlot.hpp"
#include <algorithm>
#include <cmath>

namespace dsl {
void SweepPlot::drawLodPoints(Gdiplus::Graphics& graphics, std::uint32_t* target, int stride, bool prepareOverview) {
    SweepRasterRequest request;
    request.data = sweepData_; request.mode = interactive_ ? 0 : mode_;
    if (interactive_) for (std::size_t m = 1; m < modes_.size() && m < request.palettes.size(); ++m)
        request.palettes[m] = modes_[m].colors;
    auto rasterView = prepareOverview ? home_ : view_;
    if (prepareOverview && logAxis_ && sweepData_->count) {
        const auto& bounds = sweepData_->bounds;
        const double span = bounds.x1 > bounds.x0 ? bounds.x1 - bounds.x0 : 1.0;
        rasterView.x0 = bounds.x0 - .01 * span;
        rasterView.x1 = bounds.x1 + .01 * span;
    }
    const bool logarithmic = !prepareOverview && logAxis_ && accumulation_.has_value();
    request.projection = {rasterView, std::max(1, int(std::lround(plot_.Width))), std::max(1, int(std::lround(plot_.Height))),
        logarithmic, logarithmic ? *accumulation_ : 0};
    const double period = figure_ ? figure_->sweepWrapPeriod : 0;
    if (period > 0 && (rasterView.y0 < -period / 2 || rasterView.y1 > period / 2))
        request.projection.valuePeriod = period;
    if (backgroundRaster_ && sweepData_->count > 5000000) {
        request.projection.detailPixels = kSweepFitDetailPixels;
        if (interactive_ && !logarithmic && figure_ && figure_->sweepWrapPeriod > 0.0
            && !sweepData_->overviewKey.empty() && (prepareOverview ||
                (rasterView.x0 == home_.x0 && rasterView.x1 == home_.x1
                    && rasterView.y0 == home_.y0 && rasterView.y1 == home_.y1))) {
            // The fitted plot has one geometry on disk, independent of window size.
            request.projection.width = kSweepFitWidth;
            request.projection.height = kSweepFitHeight;
        }
    }
    // Bound both transient and cached rasters on very large/high-DPI displays.
    const double pixels = double(request.projection.width) * request.projection.height;
    const double budget = interactive_ ? 2 * 1024 * 1024 : 4 * 1024 * 1024;
    if (pixels > budget) {
        const double scale = std::sqrt(budget / pixels);
        request.projection.width = std::max(1, int(request.projection.width * scale));
        request.projection.height = std::max(1, int(request.projection.height * scale));
    }
    if (request.mode < modes_.size()) request.colors = modes_[request.mode].colors;
    const auto sameView = [](const SweepView& a, const SweepView& b) {
        return a.x0 == b.x0 && a.x1 == b.x1 && a.y0 == b.y0 && a.y1 == b.y1;
    };
    const auto sameAxis = [&](const SweepProjection& previous) {
        return previous.logarithmic == request.projection.logarithmic
            && (!previous.logarithmic || previous.accumulation == request.projection.accumulation);
    };
    const auto compatible = [&](const SweepRaster& image) {
        return !image.pixelsFor(mode_).empty() && sameAxis(image.request.projection)
            && image.request.mode == request.mode;
    };
    const auto fitsHome = [&](const SweepProjection& previous) {
        const auto& old = previous.view;
        const double dx = (rasterView.x1 - rasterView.x0) / request.projection.width;
        const double dy = (rasterView.y1 - rasterView.y0) / request.projection.height;
        // Cached fits can round their bounds differently from the exact index.
        // Only reuse a frame that covers the same pixels at the home scale.
        return std::abs(old.x0 - rasterView.x0) < dx * 0.5 && std::abs(old.x1 - rasterView.x1) < dx * 0.5
            && std::abs(old.y0 - rasterView.y0) < dy * 0.5 && std::abs(old.y1 - rasterView.y1) < dy * 0.5;
    };
    request.saveOverview = interactive_ && !logarithmic && (prepareOverview || sameView(rasterView, home_))
        && !sweepData_->indexing && !sweepData_->overviewKey.empty();
    if (backgroundRaster_ && sweepData_->startupOverview && sweepData_->startupOverview->complete)
        overviewRaster_ = sweepData_->startupOverview;
    if (backgroundRaster_ && !sweepData_->parts.empty()) {
        const bool currentOverview = request.saveOverview && overviewRaster_ && overviewRaster_->complete
            && overviewRaster_->sourceRevision == sweepData_->revision
            && fitsHome(overviewRaster_->request.projection)
            && compatible(*overviewRaster_)
            && overviewRaster_->request.projection.width * 5 >= request.projection.width * 4
            && overviewRaster_->request.projection.height * 5 >= request.projection.height * 4;
        if (currentOverview) {
            if (rasterWorker_) rasterWorker_->cancel();
            raster_ = overviewRaster_;
        } else {
            if (!rasterWorker_) rasterWorker_ = std::make_shared<SweepRasterWorker>();
            rasterWorker_->request(request);
            raster_ = rasterWorker_->latest();
        }
    } else if (backgroundRaster_ && sweepData_->startupOverview) {
        // A progressive load can publish a newer fitted image before opening
        // the spatial index. Display it immediately, even at the same bounds.
        raster_ = sweepData_->startupOverview;
    } else if (!backgroundRaster_) raster_ = renderSweepRaster(request);
    // Preserve the full view through pans, zooms and raster-cache eviction. On Reset the
    // narrow last frame cannot cover the new viewport, whereas the overview can.
    if (interactive_ && raster_ && raster_->complete && compatible(*raster_) && !raster_->request.projection.logarithmic
        && sameView(raster_->request.projection.view, prepareOverview ? rasterView : home_))
        overviewRaster_ = raster_;
    if (prepareOverview) return;
    const SweepRaster* display = raster_ ? raster_.get() : overviewRaster_.get();
    if (interactive_ && sameView(view_, home_) && overviewRaster_ && compatible(*overviewRaster_)
        && (!display || !compatible(*display) || !sameView(display->request.projection.view, view_)))
        display = overviewRaster_.get();
    if (!display || display->pixelsFor(mode_).empty()) return;
    const auto& layer = display->pixelsFor(mode_);
    const auto& previous = display->request.projection;
    if (!sameAxis(previous)) return;
    const auto& old = previous.view;
    const double sx = plot_.Width / (view_.x1 - view_.x0), sy = plot_.Height / (view_.y1 - view_.y0);
    const double x0 = std::max(old.x0, view_.x0), x1 = std::min(old.x1, view_.x1);
    if (!(x1 > x0 && std::isfinite(sx) && std::isfinite(sy))) return;
    const double sourceX = previous.width / (old.x1 - old.x0);
    const double sourceY = previous.height / (old.y1 - old.y0);
    const auto drawCopy = [&](double shift) {
        const double y0 = std::max(old.y0 + shift, view_.y0), y1 = std::min(old.y1 + shift, view_.y1);
        if (!(y1 > y0)) return;
        const Gdiplus::RectF destination(float(plot_.X + (x0 - view_.x0) * sx), float(plot_.Y + (view_.y1 - y1) * sy),
            float((x1 - x0) * sx), float((y1 - y0) * sy));
        if (target && plot_.X >= 0 && plot_.Y >= 0 && plot_.GetRight() <= stride) {
            // The background has already been flushed into this top-down DIB by drawPoints.
            // Composite only the visible rectangle, avoiding a scaled GDI+ DrawImage on input.
            const int left = int(std::lround(plot_.X)), top = int(std::lround(plot_.Y));
            const int firstX = std::clamp(int(std::ceil(destination.X)), left, left + stride);
            const int lastX = std::min(left + int(std::lround(plot_.Width)), int(std::ceil(destination.GetRight())));
            const int firstY = std::max(top, int(std::ceil(destination.Y)));
            const int lastY = std::min(top + int(std::lround(plot_.Height)), int(std::ceil(destination.GetBottom())));
            const auto column = [&](int x) {
                const double coord = view_.x0 + (x - left + 0.5) / sx;
                return std::clamp(int((coord - old.x0) * sourceX), 0, previous.width - 1);
            };
            std::vector<int> columns;
            for (int x = firstX; x < lastX; ++x) columns.push_back(column(x));
            for (int y = firstY; y < lastY; ++y) {
                const double coord = view_.y1 - (y - top + 0.5) / sy;
                const int row = std::clamp(int((old.y1 + shift - coord) * sourceY), 0, previous.height - 1);
                const auto* source = layer.data() + std::size_t(row) * previous.width;
                auto* out = target + std::size_t(y) * stride + firstX;
                for (const int x : columns) {
                    const auto pixel = source[x];
                    const unsigned alpha = pixel >> 24;
                    if (alpha == 255) *out = pixel;
                    else if (alpha) {
                        const unsigned inverse = 255 - alpha;
                        const unsigned rb = (((*out & 0xff00ff) * inverse + 0x800080) >> 8) & 0xff00ff;
                        const unsigned green = (((*out & 0xff00) * inverse + 0x8000) >> 8) & 0xff00;
                        *out = 0xff000000 | ((pixel & 0xffffff) + rb + green);
                    }
                    ++out;
                }
            }
            return;
        }
        // The shared result owns this buffer for the whole DrawImage call; the worker never mutates it.
        Gdiplus::Bitmap bitmap(previous.width, previous.height, previous.width * 4, PixelFormat32bppPARGB,
            reinterpret_cast<BYTE*>(const_cast<std::uint32_t*>(layer.data())));
        const auto saved = graphics.Save();
        graphics.SetClip(plot_, Gdiplus::CombineModeIntersect);
        // Keep gesture blits cheap. The worker supplies antialiasing at the actual destination
        // resolution as soon as it finishes, rather than interpolating the old image in GDI+.
        graphics.SetInterpolationMode(Gdiplus::InterpolationModeNearestNeighbor);
        graphics.SetPixelOffsetMode(Gdiplus::PixelOffsetModeHalf);
        graphics.DrawImage(&bitmap, destination, float((x0 - old.x0) * sourceX), float((old.y1 + shift - y1) * sourceY),
            float((x1 - x0) * sourceX), float((y1 - y0) * sourceY), Gdiplus::UnitPixel);
        graphics.Restore(saved);
    };
    if (!(period > 0)) {
        drawCopy(0);
        return;
    }
    const auto firstCopy = static_cast<int>(std::floor((view_.y0 - old.y1) / period)) + 1;
    const auto lastCopy = static_cast<int>(std::ceil((view_.y1 - old.y0) / period)) - 1;
    for (int copy = firstCopy; copy <= lastCopy; ++copy) drawCopy(copy * period);
}
} // namespace dsl
