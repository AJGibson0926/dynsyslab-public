#include "dynsyslab_viewer/PlotCanvas.hpp"
#include "ComplexHeatmap.hpp"
#include "ConjugateChoices.hpp"
#include "PlotSeries.hpp"
#include <algorithm>
#include <cmath>
namespace dsl {
void PlotCanvas::setComplexDisplay(const std::string& display) {
    if (!payload_ || payload_->complexDisplay.empty() || payload_->complexDisplay == display) return;
    if (!validComplexDisplay(display)) return;
    payload_->complexDisplay = display;
    if (splitWorkspace()) { PostMessageW(GetParent(window_),kPlotSettingsChangedMessage,0,0); return; }
    // Other complex heat maps keep their values: re-encode in place.
    for (auto& figure : payload_->figures) encodeComplexHeatmap(figure, display);
    rasterCache_.reset();
    InvalidateRect(window_,nullptr,FALSE);
}
void PlotCanvas::setEigenpairMeasure(const std::string& measure) {
    if (!payload_ || !payload_->eigenpairView || payload_->eigenpairView->measure == measure) return;
    for (const auto& m : payload_->eigenpairView->measures)
        if (m.id == measure && m.available) {
            payload_->eigenpairView->measure = measure;
            PostMessageW(GetParent(window_),kPlotSettingsChangedMessage,0,0);
        }
}
void PlotCanvas::setEigenvaluePlane(bool discrete, double deltaT) {
    if (!payload_ || !payload_->eigenpairView) return;
    auto& view = *payload_->eigenpairView;
    if (!(discrete ? view.hasDiscrete : view.hasContinuous) || !(deltaT > 0 || !discrete)) return;
    if (view.discrete == discrete && (!discrete || view.deltaT == deltaT)) return;
    view.discrete = discrete;
    if (deltaT > 0) view.deltaT = deltaT;
    // The old limits belong to the other plane.
    for (std::size_t i = 0; i < payload_->figures.size(); ++i) if (spectrumPanel(payload_->figures[i])) axisLimits_.erase(i);
    PostMessageW(GetParent(window_),kPlotSettingsChangedMessage,0,0);
}
void PlotCanvas::showPseudospectrum(bool shown) {
    if (!payload_ || !payload_->eigenpairView || !payload_->eigenpairView->hasPseudospectrum || payload_->eigenpairView->pseudospectrum == shown) return;
    payload_->eigenpairView->pseudospectrum = shown;
    PostMessageW(GetParent(window_),kPlotSettingsChangedMessage,0,0);
}
void PlotCanvas::setLatticeOrder(std::size_t order) {
    if (!payload_ || !payload_->eigenpairView || !payload_->eigenpairView->latticeOrder || !order || payload_->eigenpairView->latticeOrder == order) return;
    payload_->eigenpairView->latticeOrder = order;
    for (std::size_t i = 0; i < payload_->figures.size(); ++i) if (spectrumPanel(payload_->figures[i])) axisLimits_.erase(i);   // the wider lattice in full
    PostMessageW(GetParent(window_),kPlotSettingsChangedMessage,0,0);
}
void PlotCanvas::setFourier(FourierView settings) {
    if (!fourier()) return;
    payload_=std::make_shared<Payload>(*payload_);
    payload_->fourier = std::move(settings);
    PostMessageW(GetParent(window_),kPlotSettingsChangedMessage,0,0);
}
namespace {
constexpr unsigned modifierControl = 1u, modifierAlt = 2u, modifierShift = 4u;  // PlotCanvasInteraction.cpp

// Calls visit(trace, point index, selection id) for every selectable eigenvalue of the figure.
template <class Visit> void eachChoice(Figure& figure, const Visit& visit) {
    for (auto& trace : figure.traces) {
        if (trace.selectionId >= 0 && !trace.x.empty() && !trace.y.empty()) visit(trace, std::size_t{0}, trace.selectionId);
        const auto count = std::min({trace.selectionIds.size(), trace.x.size(), trace.y.size()});
        for (std::size_t k = 0; k < count; ++k) if (trace.selectionIds[k] >= 0) visit(trace, k, trace.selectionIds[k]);
    }
}
}
bool PlotCanvas::selectsEigenvalues() const {
    if (!payload_) return false;
    bool any = false;
    for (auto& figure : payload_->figures)
        if (spectrumPanel(figure)) eachChoice(figure, [&](Trace&, std::size_t, int) { any = true; });
    return any;
}
void PlotCanvas::selectKromModes(std::vector<std::size_t> modes) {
    if (!isKrom() && !selectsEigenvalues()) return;
    modes = withConjugateChoices(*payload_, std::move(modes));
    if (modes == payload_->selectedModes) return;
    rasterCache_.reset();
    payload_->selectedModes = std::move(modes);
    for (auto& figure : payload_->figures) if (spectrumPanel(figure))
        eachChoice(figure, [&](Trace& trace, std::size_t point, int id) {
            const bool selected = std::binary_search(payload_->selectedModes.begin(),payload_->selectedModes.end(),std::size_t(id));
            if (trace.selectionId >= 0) { trace.selected = selected; return; }
            trace.selectedPoints.resize(trace.selectionIds.size());
            trace.selectedPoints[point] = selected;
        });
    InvalidateRect(window_,nullptr,FALSE);
    PostMessageW(GetParent(window_),kPlotSettingsChangedMessage,0,0);
}
void PlotCanvas::selectAllKromModes(bool all) {
    std::vector<std::size_t> modes;
    if (all && payload_) for (auto& figure : payload_->figures) if (spectrumPanel(figure))
        eachChoice(figure, [&](Trace&, std::size_t, int id) { modes.push_back(std::size_t(id)); });
    selectKromModes(std::move(modes));
}
namespace {
// The eigenvalue within reach of the mouse on a drawn spectrum, or -1.
int eigenvalueNear(Figure& figure, const PlotTransform& t, POINT point) {
    int chosen = -1; double distance = 12;
    eachChoice(figure, [&](Trace& trace, std::size_t k, int id) {
        const double px = t.left+(trace.x[k]-t.xMin)*t.width/(t.xMax-t.xMin);
        const double py = t.top+(t.yMax-trace.y[k])*t.height/(t.yMax-t.yMin);
        const double d = std::hypot(px-point.x,py-point.y);
        if (d < distance) { distance = d; chosen = id; }
    });
    return chosen;
}
}
void PlotCanvas::hoverEigenvalueAt(POINT point) {
    int found = -1;
    if (payload_) for (const auto& hit : hitRegions_)
        if (hit.figureIndex < payload_->figures.size() && spectrumPanel(payload_->figures[hit.figureIndex])
            && payload_->figures[hit.figureIndex].interaction.empty() && PtInRect(&hit.plot,point))
            found = eigenvalueNear(payload_->figures[hit.figureIndex], hit.transform, point);
    if (found == hoveredEigenvalue_) return;
    hoveredEigenvalue_ = found;
    if (found >= 0) hoverProbe_.reset();
    for (const auto& hit : hitRegions_)
        if (hit.figureIndex < payload_->figures.size() && spectrumPanel(payload_->figures[hit.figureIndex])) InvalidateRect(window_,&hit.card,FALSE);
}
void PlotCanvas::drawHoveredEigenvalue(Gdiplus::Graphics& graphics, const Figure& figure, const PlotTransform& t) const {
    if (hoveredEigenvalue_ < 0 || !spectrumPanel(figure)) return;
    for (const auto& trace : figure.traces)
        for (std::size_t k = 0; k < trace.x.size() && k < trace.y.size(); ++k)
            if ((k == 0 && trace.selectionId == hoveredEigenvalue_) || (k < trace.selectionIds.size() && trace.selectionIds[k] == hoveredEigenvalue_))
                drawChosenPoint(graphics, {float(t.left+(trace.x[k]-t.xMin)*t.width/(t.xMax-t.xMin)), float(t.top+(t.yMax-trace.y[k])*t.height/(t.yMax-t.yMin))});
}
// A nonreal eigenvalue comes and goes with its conjugate. A click selects that eigenvalue (pair) alone; Shift adds it, Alt takes it out, Ctrl toggles it. Elsewhere on a spectrum plot
// the click pans or zooms as on any plot; the KROM workspace's small spectrum keeps the click.
bool PlotCanvas::selectEigenvalueAt(POINT point, unsigned modifiers) {
    if (!payload_) return false;
    for (const auto& hit : hitRegions_) {
        if (hit.figureIndex >= payload_->figures.size()) continue;
        auto& figure = payload_->figures[hit.figureIndex];
        const bool workspace = figure.kind == "krom_spectrum";
        if (!spectrumPanel(figure) || !figure.interaction.empty() || !PtInRect(workspace ? &hit.card : &hit.plot,point)) continue;
        const int chosen = eigenvalueNear(figure, hit.transform, point);
        if (chosen < 0) return workspace;
        auto modes = modifiers & (modifierShift | modifierAlt | modifierControl) ? payload_->selectedModes : std::vector<std::size_t>{};
        const auto found = std::find(modes.begin(),modes.end(),std::size_t(chosen));
        const bool there = found != modes.end();
        const auto take = [&] {
            const auto partner = conjugateChoice(*payload_, std::size_t(chosen));
            modes.erase(std::remove_if(modes.begin(), modes.end(), [&](std::size_t id) { return id == std::size_t(chosen) || (partner && id == *partner); }), modes.end());
        };
        if (modifiers & modifierAlt) { if (there) take(); }
        else if (!there) modes.push_back(std::size_t(chosen));
        else if ((modifiers & modifierControl) && !(modifiers & modifierShift)) take();
        selectKromModes(std::move(modes));
        return true;
    }
    return false;
}
}
