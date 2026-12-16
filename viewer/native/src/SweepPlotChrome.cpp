#include "SweepPlot.hpp"
#include <algorithm>
#include <cmath>

namespace dsl {
void SweepPlot::drawBar(Gdiplus::Graphics& graphics, const Gdiplus::RectF& area, bool interactive, float& bottom) {
    // Text measurement and drawing are relatively expensive. Gesture changes affect axes and
    // readout, not the toolbar. Cache its pixels and hit regions until its content/layout changes.
    if (!interactive || double(area.Width) * area.Height > 4 * 1024 * 1024) {
        drawBarContents(graphics, area, interactive, bottom); return;
    }
    const std::array<double, 11> state{area.X, area.Y, area.Width, area.Height, scale_, double(mode_),
        double(stripes_), double(logAxis_), double(boxMode_), double(selectSweep_), double(selectPoint_)};
    if (!barImage_ || state != barState_) {
        const int width = std::max(1, int(std::ceil(area.Width))), height = std::max(1, int(std::ceil(area.Height)));
        Gdiplus::Bitmap staging(width, height, PixelFormat32bppPARGB);
        if (staging.GetLastStatus() != Gdiplus::Ok) { drawBarContents(graphics, area, interactive, bottom); return; }
        {
            Gdiplus::Graphics cached(&staging);
            cached.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
            cached.SetTextRenderingHint(Gdiplus::TextRenderingHintAntiAliasGridFit);
            cached.Clear(Gdiplus::Color(255, 255, 255, 255));
            float localBottom = 0;
            drawBarContents(cached, {0, 0, area.Width, area.Height}, true, localBottom);
            barBottom_ = localBottom;
            for (auto& hit : hits_) { hit.rect.X += area.X; hit.rect.Y += area.Y; }
            barHits_ = hits_;
        }
        barImage_.reset(staging.Clone(0, 0, width, std::min(height, std::max(1, int(std::ceil(barBottom_)))), PixelFormat32bppPARGB));
        barState_ = state;
    }
    if (!barImage_) { hits_.clear(); drawBarContents(graphics, area, interactive, bottom); return; }
    hits_ = barHits_; bottom = area.Y + barBottom_;
    graphics.DrawImage(barImage_.get(), area.X, area.Y, float(barImage_->GetWidth()), float(barImage_->GetHeight()));
}
} // namespace dsl
