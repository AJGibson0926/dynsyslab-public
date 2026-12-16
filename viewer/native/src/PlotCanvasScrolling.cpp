#include "dynsyslab_viewer/PlotCanvas.hpp"
#include "PlotColorbar.hpp"
#include "PlotSubplots.hpp"
#include "dynsyslab_viewer/PanelWorkspace.hpp"
#include "dynsyslab_viewer/MathTextDrawing.hpp"
#include <algorithm>
#include <cmath>
namespace dsl {
std::string PlotCanvas::valueScaling() const {
    return payload_ && !payload_->figures.empty() ? payload_->figures.front().valueScale
        : preferredValueScale_.empty() ? "auto" : preferredValueScale_;
}
void PlotCanvas::setValueScaling(const std::string& requested) {
    if (payload_ && !payload_->figures.empty() && std::all_of(payload_->figures.begin(),payload_->figures.end(),
        [&](const auto& f) { return f.valueScale == requested; })) { preferredValueScale_ = requested; return; }
    rasterCache_.reset();
    if (payload_) {
        payload_ = std::make_shared<Payload>(*payload_);
        setValueScale(*payload_,requested);
        for (std::size_t i = 0; i < payload_->figures.size(); ++i)
            if (supportsValueScale(payload_->figures[i])) axisLimits_.erase(i);
    } else { Payload empty; setValueScale(empty,requested); }
    preferredValueScale_ = requested;
    hoverProbe_.reset(); hitRegions_.clear(); InvalidateRect(window_,nullptr,FALSE);
}
bool PlotCanvas::verticallyScrollable() const {
    return payload_ && (splitWorkspace() || payload_->view == "observable_workspace");
}
int PlotCanvas::spectrumPaneWidth(int width) const {
    if (!splitWorkspace()) return 0;
    const bool eigenfunctions = std::any_of(payload_->figures.begin(),payload_->figures.end(),[](const auto& f) { return !spectrumPanel(f); });
    if (!eigenfunctions) return width;
    // Wide enough for the legend's two columns, and never more than the eigenfunctions' half.
    return static_cast<int>(std::max(width * .36f, std::min(width * .46f, 580.f * scientificTextScale(fonts_->body))));
}
void PlotCanvas::updateScrollLayout() {
    GetClientRect(window_, &scrollViewport_);
    scrollViewport_.left = spectrumPaneWidth(scrollViewport_.right);
    if (!verticallyScrollable()) { scrollBar_.configure(0,scrollViewport_.bottom); scrollMaximum_ = 0; return; }
    const int width = scrollViewport_.right - scrollViewport_.left - OrnamentalScrollBar::preferredWidth(window_);
    const auto scale = scientificTextScale(fonts_->body);
    layoutColumns_ = width >= 900 * scale ? 2 : 1;
    std::vector<PanelSpan> spans;
    std::vector<std::pair<std::size_t, const Figure*>> shown;
    for (const auto& figure : payload_->figures) if (!spectrumPanel(figure) || !splitWorkspace()) shown.emplace_back(shown.size(), &figure);
    for (const auto& cell : panelCells(shown)) spans.push_back({shown[cell.front()].second->gridSpan,shown[cell.front()].second->rowSpan});
    const auto placements = packPanelGrid(spans,layoutColumns_);
    layoutRows_ = packedPanelRows(placements);
    scrollRowHeight_ = std::max(std::min(340.f * scale, static_cast<float>(scrollViewport_.bottom-16)), static_cast<float>(scrollViewport_.bottom-16) / std::max(1,std::min(2,layoutRows_)) - 4);
    // Fields of eigenfunctions, one per selected eigenvalue: the grid that leaves the most area to the fields themselves,
    // after axes, titles and colour bars and without long thin shapes. Too many to stay readable: two across, and scrolling.
    if (const int count = static_cast<int>(spans.size()); splitWorkspace() && count && std::all_of(payload_->figures.begin(),payload_->figures.end(),
            [](const auto& f) { return spectrumPanel(f) || f.kind == "krom_heatmap" || f.kind == "eigenfunction_missing"; })) {
        const float W = static_cast<float>(width-16), H = static_cast<float>(scrollViewport_.bottom-16);
        float bars = 0;
        for (const auto& f : payload_->figures) if (!spectrumPanel(f)) bars = std::max(bars, plotColorbarReserve(f));
        const float sides = (100 + bars) * scale, ends = 95 * scale, readable = 110 * scale;
        float best = 0;
        for (int c = 1; c <= count; ++c) {
            const float w = W/c - sides, h = H/((count+c-1)/c) - ends;
            if (w < readable || h < readable) continue;
            const float area = std::min(w, 2*h) * std::min(h, 1.5f*w);
            if (area > best) { best = area; layoutColumns_ = c; }
        }
        if (best == 0) layoutColumns_ = std::min(count, W/2 - sides >= readable ? 2 : 1);
        layoutRows_ = packedPanelRows(packPanelGrid(spans,layoutColumns_));
        scrollRowHeight_ = best > 0 ? (H+8)/layoutRows_ - 8 : std::min(H, std::max(readable + ends, 0.7f*W/layoutColumns_));
    }
    const int content = static_cast<int>(16 + layoutRows_ * (scrollRowHeight_+8) - 8);
    scrollMaximum_ = std::max(0,content-static_cast<int>(scrollViewport_.bottom));
    scrollBar_.configure(content,scrollViewport_.bottom);
}
void PlotCanvas::setScrollPosition(int pixels) {
    stopScroll();
    updateScrollLayout();
    if (scrollBar_.scrollBy(std::clamp(pixels,0,scrollMaximum_) - scrollBar_.position())) {
        hoverProbe_.reset(); hitRegions_.clear(); InvalidateRect(window_,nullptr,FALSE);
    }
}
std::vector<std::size_t> PlotCanvas::visibleFigureIndices() const {
    std::vector<std::size_t> result;
    for (const auto& hit : hitRegions_) result.push_back(hit.figureIndex);
    return result;
}
void PlotCanvas::stopScroll() {
    if (window_) KillTimer(window_,scrollTimerId_);
    scrollTick_ = 0; scrollTarget_ = scrollBar_.position();
}
void PlotCanvas::wheelScroll(int delta) {
    KillTimer(window_,cacheTimerId_);
    updateScrollLayout();
    UINT lines = 3; SystemParametersInfoW(SPI_GETWHEELSCROLLLINES,0,&lines,0);
    const double distance = lines == WHEEL_PAGESCROLL ? std::max(1L,scrollViewport_.bottom-40)
        : 40.0*lines;
    if (!scrollTick_) scrollTarget_ = scrollBar_.position();
    scrollTarget_ = std::clamp(scrollTarget_-static_cast<int>(std::lround(delta*distance/WHEEL_DELTA)),0,scrollMaximum_);
    if (scrollTarget_ == scrollBar_.position()) { stopScroll(); return; }
    if (!scrollTick_) scrollTick_ = GetTickCount64()-16;
    advanceScroll();
    if (scrollTick_) SetTimer(window_,scrollTimerId_,16,nullptr);
}
void PlotCanvas::advanceScroll() {
    if (!scrollTick_) return;
    scrollTarget_ = std::clamp(scrollTarget_,0,scrollMaximum_);
    const auto now = GetTickCount64();
    const double elapsed = static_cast<double>(now-scrollTick_); scrollTick_ = now;
    const int remaining = scrollTarget_-scrollBar_.position();
    const int step = std::abs(remaining) <= 1 ? remaining : static_cast<int>(std::copysign(
        std::max(1.0,std::round(std::abs(remaining)*(1-std::exp(-elapsed/32.0)))),remaining));
    if (scrollBar_.scrollBy(step)) {
        hoverProbe_.reset(); hoveredPanel_.reset(); hitRegions_.clear();
        InvalidateRect(window_,&scrollViewport_,FALSE);
    }
    if (scrollBar_.position() == scrollTarget_) stopScroll();
}

}
