#include "dynsyslab_viewer/SweepFigure.hpp"
#include "SweepPlot.hpp"
#include <algorithm>
#include <emmintrin.h>
#include <cmath>

namespace dsl {
void SweepPlot::drawLodPoints(Gdiplus::Graphics& graphics, std::uint32_t* target, int stride, bool prepareOverview) {
    SweepRasterRequest request;
    request.data = sweepData_; request.mode = mode_;
    if (mode_ < modes_.size()) request.colors = modes_[mode_].colors;
    auto rasterView = prepareOverview ? home_ : view_;
    if (prepareOverview && logAxis_ && sweepData_->count) {
        const auto& bounds = sweepData_->bounds;
        const double span = bounds.x1 > bounds.x0 ? bounds.x1 - bounds.x0 : 1.0;
        rasterView.x0 = bounds.x0 - .01 * span;
        rasterView.x1 = bounds.x1 + .01 * span;
    }
    const bool logarithmic = !prepareOverview && logAxis_ && !centres_.empty();
    request.projection = {rasterView, std::max(1, int(std::lround(plot_.Width))), std::max(1, int(std::lround(plot_.Height))),
        logarithmic ? centres_ : dynsyslab::core::LogDistanceAxis{}};
    const double period = figure_ ? figure_->sweep().sweepWrapPeriod : 0;
    if (period > 0 && (rasterView.y0 < -period / 2 || rasterView.y1 > period / 2))
        request.projection.valuePeriod = period;
    // One raster pixel per screen pixel up to 2560 x 1600; beyond that memory matters more than the last bit of sharpness.
    const double pixels = double(request.projection.width) * request.projection.height;
    constexpr double budget = 4.2e6;
    if (pixels > budget) {
        const double scale = std::sqrt(budget / pixels);
        request.projection.width = std::max(1, int(request.projection.width * scale));
        request.projection.height = std::max(1, int(request.projection.height * scale));
    }
    const auto sameView = [](const SweepView& a, const SweepView& b) {
        return a.x0 == b.x0 && a.x1 == b.x1 && a.y0 == b.y0 && a.y1 == b.y1;
    };
    const bool atHome = !logarithmic && (prepareOverview || sameView(rasterView, home_));
    if (backgroundRaster_ && interactive_ && !prepareOverview && !atHome) addPanBuffer(request, period, budget);
    if (backgroundRaster_) {
        if (!overviewRaster_ && sweepData_->startupOverview) overviewRaster_ = sweepData_->startupOverview;
        if (sweepData_->parts.empty()) raster_ = sweepData_->startupOverview;
        else {
            for (std::size_t m = 0; m < modes_.size() && m < request.palettes.size(); ++m) request.palettes[m] = modes_[m].colors;
            request.saveOverview = interactive_ && atHome && !sweepData_->indexing;
            if (!rasterWorker_) rasterWorker_ = std::make_shared<SweepRasterWorker>();
            rasterWorker_->request(request);
            // The first frame of a view takes a few milliseconds: waiting for it here keeps gestures sharp.
            raster_ = rasterWorker_->waitForFrame(prepareOverview ? 0 : 12);
            if (auto newer = rasterWorker_->overview()) overviewRaster_ = std::move(newer);
        }
    } else raster_ = renderSweepRaster(request);
    if (prepareOverview) return;
    const auto drawable = [&](const std::shared_ptr<const SweepRaster>& image) {
        return image && image->request.projection.sameAxes(request.projection) && !image->pixelsFor(mode_).empty();
    };
    // The overview covers the whole diagram in every mode: it stands in for a home view that is still being drawn and
    // for any view whose first frame is not there yet.
    const auto shows = [&](const SweepRaster& image) { return sameView(image.request.projection.view, view_); };
    const SweepRaster* display = drawable(raster_) ? raster_.get() : nullptr;
    if (interactive_ && drawable(overviewRaster_) && (!display || (atHome && !(shows(*display) && display->complete))))
        display = overviewRaster_.get();
    // A mode whose picture is not drawn yet shows the one on screen in its own colours, never a blank plot.
    std::size_t layerMode = mode_;
    if (!display)
        for (const auto* image : {raster_.get(), overviewRaster_.get()})
            if (image && image->request.projection.sameAxes(request.projection) && !image->pixels.empty()) {
                display = image;
                layerMode = image->request.mode;
                break;
            }
    if (!display) return;
    const auto& layer = display->pixelsFor(layerMode);
    const auto& previous = display->request.projection;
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
            const bool direct = !columns.empty() && columns.back() - columns.front() == int(columns.size()) - 1;
            const __m128i zero = _mm_setzero_si128(), full = _mm_set1_epi16(255), half = _mm_set1_epi16(128),
                opaque = _mm_set1_epi32(int(0xff000000));
            std::uint32_t under[4];
            for (int y = firstY; y < lastY; ++y) {
                const double coord = view_.y1 - (y - top + 0.5) / sy;
                const int row = std::clamp(int((old.y1 + shift - coord) * sourceY), 0, previous.height - 1);
                const auto* source = layer.data() + std::size_t(row) * previous.width;
                auto* out = target + std::size_t(y) * stride + firstX;
                const std::size_t count = columns.size();
                std::uint32_t four[4];
                for (std::size_t i = 0; i < count; i += 4) {
                    const auto lanes = std::min<std::size_t>(4, count - i);
                    const std::uint32_t* from = source + columns[i];
                    if (!direct || lanes < 4) {
                        for (std::size_t k = 0; k < 4; ++k) four[k] = k < lanes ? source[columns[i + k]] : 0;
                        from = four;
                    }
                    const __m128i over = _mm_loadu_si128(reinterpret_cast<const __m128i*>(from));
                    if (_mm_movemask_epi8(_mm_cmpeq_epi32(over, zero)) == 0xffff) continue;
                    // Premultiplied source over an opaque destination: source + destination (255 - alpha) / 256, rounded.
                    if (lanes < 4) std::copy_n(out + i, lanes, under);
                    auto* to = reinterpret_cast<__m128i*>(lanes < 4 ? under : out + i);
                    const __m128i alpha = _mm_srli_epi32(over, 24), both = _mm_or_si128(alpha, _mm_slli_epi32(alpha, 16));
                    const __m128i keepLow = _mm_sub_epi16(full, _mm_unpacklo_epi32(both, both));
                    const __m128i keepHigh = _mm_sub_epi16(full, _mm_unpackhi_epi32(both, both));
                    const __m128i old = _mm_loadu_si128(to);
                    const __m128i low = _mm_srli_epi16(_mm_add_epi16(_mm_mullo_epi16(_mm_unpacklo_epi8(old, zero), keepLow), half), 8);
                    const __m128i high = _mm_srli_epi16(_mm_add_epi16(_mm_mullo_epi16(_mm_unpackhi_epi8(old, zero), keepHigh), half), 8);
                    _mm_storeu_si128(to, _mm_or_si128(_mm_adds_epu8(over, _mm_packus_epi16(low, high)), opaque));
                    if (lanes < 4) std::copy_n(under, lanes, out + i);
                }
            }
            return;
        }
        // The shared result owns this buffer for the whole DrawImage call; the worker never mutates it.
        Gdiplus::Bitmap bitmap(previous.width, previous.height, previous.width * 4, PixelFormat32bppPARGB,
            reinterpret_cast<BYTE*>(const_cast<std::uint32_t*>(layer.data())));
        const auto saved = graphics.Save();
        graphics.SetClip(plot_, Gdiplus::CombineModeIntersect);
        // Keep gesture blits cheap: the worker supplies the picture at this resolution a moment later.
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
