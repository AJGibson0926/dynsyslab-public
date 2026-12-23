// Data, view and input of the sweep plot (SweepPlot.hpp). The gestures follow the HTML explorer:
// a click selects a component of the diagram (SweepPlotSelection.cpp), wheel zoom at the cursor (Shift: parameter only, Ctrl: value only), drag pan, Shift+drag or "Box
// zoom" to zoom to a rectangle, Back undoes a view
// change, Reset and double-click return home.
#include "SweepPlot.hpp"
#include "dynsyslab_viewer/SweepFigure.hpp"
#include "SweepBoard.hpp"
#include "dynsyslab_viewer/SweepLabels.hpp"
#include "Sweep3D.hpp"
#include "PlotView.hpp"

#include "dynsyslab_viewer/Theme.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>

namespace dsl {
namespace {
constexpr std::size_t kHistory = 50;
constexpr double kWheelPerUnit = 0.00125;   // explorer: exp(0.0015 per wheel pixel), 100 pixels a notch

std::uint8_t hexByte(const std::string& text, std::size_t at) {
    return static_cast<std::uint8_t>(std::stoi(text.substr(at, 2), nullptr, 16));
}
}  // namespace

double SweepPlot::niceStep(double span, int count) {
    if (!(span > 0) || count < 1) return 1.0;
    const double raw = span / count;
    if (!(raw > 0) || !std::isfinite(raw)) return 1.0;
    const double power = std::pow(10.0, std::floor(std::log10(raw))), m = raw / power;
    return (m < 1.5 ? 1 : m < 3.5 ? 2 : m < 7.5 ? 5 : 10) * power;
}

int SweepPlot::decimals(double step) {
    return step > 0 && std::isfinite(step) ? std::clamp(-static_cast<int>(std::floor(std::log10(step) + 1e-9)), 0, 17) : 0;
}

// The log axis (core/LogDistanceAxis.hpp): the geometric flips on one side of an accumulation point and merges on the other are
// evenly spaced.
double SweepPlot::shownX(double x) const { return logAxis_ ? centres_.shown(x) : x; }

double SweepPlot::parameterOf(double shown) const { return logAxis_ ? centres_.parameter(shown) : shown; }

std::wstring SweepPlot::logTickText(double parameter) const {
    return centres_.size() == 1 ? sweepNumberText(parameter - centres_.begin()->at, 8) : sweepNumberText(parameter, 6);
}

double SweepPlot::between(double first, double last, double fraction) const {
    if (fraction <= 0 || fraction >= 1) return fraction <= 0 ? first : last;
    if (!logAxis_) return first + fraction * (last - first);
    const double a = shownX(first);
    return parameterOf(a + fraction * (shownX(last) - a));
}

void SweepPlot::rebuildX() {
    shownOrigin_ = logAxis_ ? 0.0 : xOrigin_;
    if (sweepData_ && sweepData_->count) {
        const auto b = sweepData_->bounds;
        const double a = shownX(b.x0), z = shownX(b.x1), span = z > a ? z - a : 1;
        home_.x0 = a - 0.01 * span; home_.x1 = z + 0.01 * span;
        fitHome();
        return;
    }
    x_.resize(rawX_.size());
    double xMin = std::numeric_limits<double>::infinity(), xMax = -xMin;
    for (std::size_t i = 0; i < rawX_.size(); ++i) {
        const double shown = shownX(rawX_[i] + xOrigin_);
        x_[i] = static_cast<float>(shown - shownOrigin_);
        xMin = std::min(xMin, shown); xMax = std::max(xMax, shown);
    }
    if (!std::isfinite(xMin)) { xMin = 0; xMax = 1; }
    const double dx = xMax > xMin ? xMax - xMin : 1.0;
    home_.x0 = xMin - 0.01 * dx; home_.x1 = xMax + 0.01 * dx;
    fitHome();
}

void SweepPlot::fitHome() {
    if (figure_ && figure_->sweep().sweepParameterFloor) home_.x0 = std::max(home_.x0, shownX(*figure_->sweep().sweepParameterFloor));
}

void SweepPlot::setLogAxis(bool on) {
    if (on && centres_.empty()) return;
    if (on == logAxis_) return;
    logAxis_ = on;
    invalidateVolumeProjection();
    rebuildX();
    view_.x0 = home_.x0; view_.x1 = home_.x1;
    history_.clear();
}

void SweepPlot::setBoardWorker(std::string worker) {
    for (auto& ch : worker) if (ch >= 'A' && ch <= 'Z') ch = char(ch - 'A' + 'a');
    if (boardWorker_ == worker) return;
    boardWorker_ = std::move(worker);
    filterBoard();
}

void SweepPlot::filterBoard() {
    filteredRuns_.clear();
    filteredJobs_.clear();
    if (boardWorker_ == "all") return;
    for (const auto& job : jobs_) {
        auto host = job.host.empty() ? std::string("local") : job.host;
        for (auto& ch : host) if (ch >= 'A' && ch <= 'Z') ch = char(ch - 'A' + 'a');
        if (host == boardWorker_) filteredJobs_.push_back(job);
    }
    for (const auto& run : runs_) {
        const auto belongs = [&](const auto& job) { return job.sweepId == run.sweepId; };
        const auto active = std::count_if(filteredJobs_.begin(), filteredJobs_.end(), belongs);
        if (!active) continue;
        filteredRuns_.push_back(run);
        filteredRuns_.back().chunks = static_cast<std::size_t>(active);
        filteredRuns_.back().workers = static_cast<std::size_t>(std::count_if(filteredJobs_.begin(), filteredJobs_.end(),
            [&](const auto& job) { return belongs(job) && job.alive; }));
    }
}

void SweepPlot::load(const Figure& figure, const std::string& key) {
    const bool same = key == key_ && !key.empty();
    const bool keepPreferences = !same && std::exchange(retainSheetPreferences_, false);
    const bool keepCircle = keepPreferences && circleDomain();
    const bool atHome = view_.x0 == home_.x0 && view_.x1 == home_.x1
        && view_.y0 == home_.y0 && view_.y1 == home_.y1;
    figure_ = &figure; key_ = key; xLabel_ = figure.xLabel; yLabel_ = figure.yLabel;
    hasPCurves_ = hasQCurves_ = hasKCurves_ = false;
    if (figure.sweep().sweepCurves) for (const auto& curve : figure.sweep().sweepCurves->series) {
        hasPCurves_ |= curve.period > 0;
        hasQCurves_ |= curve.period == 0 && !curve.reflectedCritical;
        hasKCurves_ |= curve.reflectedCritical;
    }
    barImage_.reset();
    if (!same) {
        curveSearchBusy_ = false;
        volume_.reset();
        if (keepCircle) toggleCircleDomain();
        selectPoint_ = false;
        clearPointMarker();
        selectedPoint_.reset();
    }
    if (!figure.sweep().sweepData || !figure.sweep().sweepData->indexing) ++volumeEpoch_;
    sweepData_ = figure.sweep().sweepData && std::none_of(figure.traces.begin(), figure.traces.end(),
        [](const auto& trace) { return !trace.x.empty(); }) ? figure.sweep().sweepData : nullptr;
    if (!same) selection_ = std::make_shared<DiagramSelection>();
    selection_->setData(sweepData_, figure.sweep().sweepWrapPeriod);
    if (!same) {
        // A previous sheet can still be reading its archive on the raster worker.
        // Invalidate that job without waiting for it on the Viewer thread.
        if (rasterWorker_) rasterWorker_->cancel(true);
        raster_.reset();
        overviewRaster_.reset();
        legendDrag_.reset();
        legendOffset_ = 0;
    }
    double xMin = std::numeric_limits<double>::infinity(), xMax = -xMin, yMin = xMin, yMax = -xMin;
    if (sweepData_ && sweepData_->count) { const auto b = sweepData_->bounds; xMin = b.x0; xMax = b.x1; yMin = b.y0; yMax = b.y1; }
    if (!sweepData_) for (const auto& trace : figure.traces)
        for (std::size_t i = 0; i < std::min(trace.x.size(), trace.y.size()); ++i)
            if (std::isfinite(trace.x[i]) && std::isfinite(trace.y[i])) {
                xMin = std::min(xMin, trace.x[i]); xMax = std::max(xMax, trace.x[i]);
                yMin = std::min(yMin, trace.y[i]); yMax = std::max(yMax, trace.y[i]);
            }
    if (!std::isfinite(xMin)) { xMin = 0; xMax = 1; yMin = 0; yMax = 1; }
    xOrigin_ = 0.5 * (xMin + xMax);
    // Colour modes: the figure's, else one mode with a colour per trace (a figure from another source).
    modes_.clear();
    for (const auto& mode : figure.sweep().sweepModes) {
        const auto rgb = [](const std::string& color) {
            return color.size() == 7 && color[0] == '#'
                ? static_cast<std::uint32_t>(hexByte(color, 1)) << 16 | hexByte(color, 3) << 8 | hexByte(color, 5) : 0xB8B8B8u;
        };
        Mode m{mode.name, mode.labels, {}, mode.legend, std::vector<std::size_t>(mode.colors.size(), 0), {}};
        for (const auto& color : mode.colors) m.colors.push_back(rgb(color));
        for (const auto& item : mode.key) {
            Mode::KeyItem k{{}, item.text};
            for (const auto& color : item.colors) k.colors.push_back(rgb(color));
            m.key.push_back(std::move(k));
        }
        modes_.push_back(std::move(m));
    }
    const bool own = modes_.empty();
    if (own) {
        Mode m{"Sweep", {}, {}, {}, {}, {}};
        for (std::size_t index = 0; index < figure.traces.size(); ++index) {
            const auto& trace = figure.traces[index];
            std::uint32_t rgb;
            if (trace.color.size() == 7 && trace.color[0] == '#')
                rgb = static_cast<std::uint32_t>(hexByte(trace.color, 1)) << 16 | hexByte(trace.color, 3) << 8 | hexByte(trace.color, 5);
            else { const auto c = theme::plotColor(trace.color, index); rgb = static_cast<std::uint32_t>(c.GetR()) << 16 | c.GetG() << 8 | c.GetB(); }
            m.labels.push_back(trace.label); m.colors.push_back(rgb); m.legend.push_back(index); m.counts.push_back(0);
        }
        modes_.push_back(std::move(m));
    }
    rawX_.clear(); y_.clear();
    categories_.assign(modes_.size(), {});
    if (!sweepData_) for (std::size_t index = 0; index < figure.traces.size(); ++index) {
        const auto& trace = figure.traces[index];
        const auto n = std::min(trace.x.size(), trace.y.size());
        for (std::size_t i = 0; i < n; ++i) {
            if (!(std::isfinite(trace.x[i]) && std::isfinite(trace.y[i]))) continue;
            rawX_.push_back(static_cast<float>(trace.x[i] - xOrigin_));
            y_.push_back(static_cast<float>(trace.y[i]));
            for (std::size_t m = 0; m < modes_.size(); ++m) {
                std::uint16_t category = own ? static_cast<std::uint16_t>(index)
                    : m < trace.sweepCategories.size() && i < trace.sweepCategories[m].size() ? trace.sweepCategories[m][i] : 0;
                if (category >= modes_[m].colors.size()) category = 0;
                categories_[m].push_back(category);
                if (category < modes_[m].counts.size()) ++modes_[m].counts[category];
            }
        }
    }
    if (sweepData_) for (const auto& part : sweepData_->parts) for (const auto& style : part.styles)
        for (std::size_t m = 0; m < modes_.size() && m < kSweepModeCount; ++m) {
            const auto category = style.at(m, 0);
            if (category < modes_[m].counts.size()) ++modes_[m].counts[category];
        }
    jobs_ = figure.sweep().sweepJobs;
    runs_ = figure.sweep().sweepRuns;
    pageEta_ = figure.sweep().sweepPageEta;
    systemEta_ = figure.sweep().sweepSystemEta;
    filterBoard();
    clock_ = figure.sweep().sweepClock;
    knownAccumulation_ = figure.sweep().sweepAccumulation;
    if (!same) centred_ = false;
    if (!centred_) {
        centres_ = {};
        if (knownAccumulation_) centres_.add(*knownAccumulation_);
    }
    if (!same && !keepPreferences) {
        mode_ = std::min(figure.sweep().sweepMode, modes_.empty() ? std::size_t{0} : modes_.size() - 1);
        showCurves_ = figure.sweep().showSweepCurves;
        showQCurves_ = figure.sweep().showSweepCurves && hasQCurves_;
        showKCurves_ = figure.sweep().showSweepCurves && hasKCurves_;
        stripes_ = figure.sweep().sweepStripes && !clock_.empty();
        logAxis_ = figure.sweep().sweepLogAxis && !centres_.empty();
        showConstants_ = figure.sweep().sweepConstants && hasConstants();
        if (!runsPreferenceSet_) runsOpen_ = figure.sweep().sweepRunsOpen;
        if (!start_.empty()) {
            const char* names[]{"sweep", "address", "bands", "resonance", "attractor", "ergodic"};
            for (std::size_t m = 0; m < kSweepModeCount && m < modes_.size(); ++m) if (start_.rfind(names[m], 0) == 0) mode_ = m;
            if (start_.find("+clock") != std::string::npos && !clock_.empty()) stripes_ = true;
            if (start_.find("+log") != std::string::npos && !centres_.empty()) logAxis_ = true;
            if (start_.find("+constants") != std::string::npos && hasConstants()) showConstants_ = true;
            if (start_.find("+curves") != std::string::npos) {
                showCurves_ = true;
                if (!hasPCurves_) showQCurves_ = true;
            }
            if (start_.find("+qcurves") != std::string::npos) showQCurves_ = true;
            if (start_.find("+runs") != std::string::npos) {
                runsOpen_ = true;
                runsPreferenceSet_ = true;
            }
            start_.clear();
        }
    } else {
        mode_ = std::min(mode_, modes_.size() - 1);
        if (centres_.empty()) logAxis_ = false;
        if (clock_.empty()) stripes_ = false;
        if (!hasConstants()) showConstants_ = false;
    }
    const double dy = yMax > yMin ? yMax - yMin : 1.0;
    home_.y0 = yMin - 0.015 * dy; home_.y1 = yMax + 0.015 * dy;
    if (figure.sweep().sweepWrapPeriod > 0.0) {
        home_.y0 = -figure.sweep().sweepWrapPeriod / 2;
        home_.y1 = figure.sweep().sweepWrapPeriod / 2;
    }
    rebuildX();
    if (!same) {
        view_ = home_; history_.clear(); boxMode_ = selectSweep_ = false;
        drag_.reset(); box_.reset(); selectedRange_.reset(); notice_.clear();
    }
    else if (atHome) view_ = home_;   // a live sweep that grew: follow it until the user moves the view
    clampValueAxis(view_);
}

std::size_t SweepPlot::pointsInView() const {
    if (sweepData_) return raster_ ? static_cast<std::size_t>(raster_->visible)
        : overviewRaster_ ? static_cast<std::size_t>(overviewRaster_->visible) : 0;
    const auto x0 = static_cast<float>(view_.x0 - shownOrigin_), x1 = static_cast<float>(view_.x1 - shownOrigin_);
    const auto period = figure_ ? figure_->sweep().sweepWrapPeriod : 0.0;
    std::size_t count = 0;
    for (std::size_t i = 0; i < x_.size(); ++i) {
        if (x_[i] < x0 || x_[i] > x1) continue;
        const auto y = sweepWrappedValue(y_[i], view_.y0, period);
        count += y >= view_.y0 && y <= view_.y1;
    }
    return count;
}

double SweepPlot::dataX(double px) const { return view_.x0 + (px - plot_.X) / plot_.Width * (view_.x1 - view_.x0); }
double SweepPlot::dataY(double py) const { return view_.y1 - (py - plot_.Y) / plot_.Height * (view_.y1 - view_.y0); }

void SweepPlot::push() {
    history_.push_back(view_);
    if (history_.size() > kHistory) history_.erase(history_.begin());
}

void SweepPlot::clampValueAxis(SweepView& view) const {
    keepToOneTurn(view.y0, view.y1, figure_ ? figure_->sweep().sweepWrapPeriod : 0.0);
    if (figure_ && figure_->sweep().sweepParameterFloor) {   // a pan stops there, a zoom gives the rest to the other side
        const double floor = shownX(*figure_->sweep().sweepParameterFloor), below = floor - view.x0;
        if (below > 0 && std::isfinite(below)) { view.x0 = floor; view.x1 = std::max(view.x1 + below, floor); }
    }
}

void SweepPlot::setView(SweepView view) {
    clampValueAxis(view);
    view_ = view;
}

void SweepPlot::zoomAt(double px, double py, double fx, double fy) {
    const double g = dataX(px), t = dataY(py);
    zoomAxis(g, fx, view_.x0, view_.x1);
    zoomAxis(t, fy, view_.y0, view_.y1);
    clampValueAxis(view_);
}

bool SweepPlot::wheel(POINT point, int delta, bool parameterOnly, bool valueOnly) {
    if (showLyapunov_ && delta && lyapunovRect_.Contains(float(point.x), float(point.y)) && !spatialSweepShown()) {
        // The Λ strip shares the parameter axis: a wheel step there scales x about the pointer only.
        const auto now = GetTickCount64();
        if (now - lastWheel_ > 600) push();
        lastWheel_ = now;
        zoomAt(point.x, plot_.Y + plot_.Height / 2, std::exp(-delta * kWheelPerUnit), 1.0);
        return true;
    }
    if (!plot_.Contains(static_cast<float>(point.x), static_cast<float>(point.y)) || !delta) return false;
    if (spatialSweepShown()) {
        const auto now = GetTickCount64();
        if (now - lastWheel_ > 600) rememberVolume();
        lastWheel_ = now;
        // Ctrl, Shift and both scale one axis.
        const auto axis = gesture::diagramWheelAxis((parameterOnly ? gesture::kShift : 0u) | (valueOnly ? gesture::kControl : 0u), true);
        zoomVolume(std::exp(delta * kWheelPerUnit), axis);
        return true;
    }
    // An outward step that reaches the wrap cap uses the same reduced factor on both axes.
    // Further unmodified outward steps at the cap are consumed without changing the view.
    double f = std::exp(-delta * kWheelPerUnit);
    const double period = figure_ ? figure_->sweep().sweepWrapPeriod : 0.0;
    const double span = view_.y1 - view_.y0;
    const bool reachesCap = !parameterOnly && f > 1.0 && period > 0.0 && span * f >= period;
    if (reachesCap) f = period / span;
    if (f == 1.0 || (parameterOnly && valueOnly)) return true;
    const auto now = GetTickCount64();
    if (now - lastWheel_ > 600) push();   // one Back step per wheel gesture
    lastWheel_ = now;
    zoomAt(point.x, point.y, valueOnly ? 1.0 : f, parameterOnly ? 1.0 : f);
    if (reachesCap) {
        view_.y0 = -period / 2.0;
        view_.y1 = period / 2.0;
    }
    cursor_ = point;
    return true;
}

bool SweepPlot::pointerDown(POINT point, bool control, bool shift) {
    toolbarFocus_ = 0;
    float x = static_cast<float>(point.x), y = static_cast<float>(point.y);
    if (legendLimit_ > 0 && legendHit_.Contains(x, y)) {
        legendDrag_ = LegendDrag{point.x, legendOffset_};
        return true;
    }
    notice_.clear();
    for (const auto& hit : hits_) {
        if (!hit.rect.Contains(x, y)) continue;
        if (hit.action <= -10 && hit.action > -20) mode_ = static_cast<std::size_t>(-10 - hit.action);
        else if (hit.action == -20) stripes_ = !stripes_;
        else if (hit.action == -21) toggleLogAxis();
        else if (hit.action == -30) { showConstants_ = !showConstants_; barImage_.reset(); }
        else if (hit.action == -1) reset();
        else if (hit.action == -2) back();
        else if (hit.action == -3) {
            cancelSweepSelection();
            if (selectPoint_) { selectPoint_ = false; clearPointMarker(); selectedPoint_.reset(); pointSelectionClosed_ = true; }
            boxMode_ = !boxMode_;
        }
        else if (hit.action == -5) toggleSweepSelection();
        else if (hit.action == -6) toggleVolume();
        else if (hit.action == -7) cycleVolumeAxis();
        else if (hit.action == -8) { showCurves_ = !showCurves_; barImage_.reset(); }
        else if (hit.action == -22) { showQCurves_ = !showQCurves_; barImage_.reset(); }
        else if (hit.action == -31) { showLyapunov_ = !showLyapunov_; barImage_.reset(); }
        else if (hit.action == -29) { showKCurves_ = !showKCurves_; barImage_.reset(); }
        else if (hit.action == -23) togglePointSelection();
        else if (hit.action == -24) curveSearchRequested_ = true;
        else if (hit.action == -32) consolidateRequested_ = true;
        else if (hit.action == -9) toggleCircleDomain();
        else if (hit.action == -28) resetVolume();
        else if (hit.action >= -27 && hit.action <= -25) alignVolume(-25 - hit.action);
        return true;
    }
    if (showLyapunov_ && lyapunovRect_.Contains(x, y) && !spatialSweepShown()) {
        if (lyapunovComputeRect_.Contains(x, y)) { lyapunovBackfillRequested_ = true; return true; }
        if (!selectPoint_) {
            push();
            drag_ = Drag{point, view_, false, true};
            return true;
        }
        point.y = LONG(plot_.Y + plot_.Height / 2);   // Select point works on the strip as on the diagram
        y = float(point.y);
    }
    if (!plot_.Contains(x, y)) return false;
    if (selectPoint_ && !spatialSweepShown()) {
        const auto parameter = pointParameter(point);
        if (std::isfinite(parameter) && figure_) {
            const double period = figure_->sweep().sweepWrapPeriod;
            const bool onLine = pointMarker_ && pointOrdinate_ && onPointLine(x);
            pointDrag_ = PointDrag{point.x, onLine ? *pointMarker_ : parameter,
                onLine ? *pointOrdinate_ : sweepWrappedValue(dataY(y), -period / 2, period), pointMarker_, pointRange_, shift};
            pointPlayback_.reset();
            pointRange_.reset();
            pointMarker_ = pointDrag_->start;
        }
        return true;
    }
    if (spatialSweepShown()) {
        if (selectSweep_ && !spatialParameterAxis_) {
            notice_ = L"The parameter axis is unavailable in this view. Rotate the plot or switch to 2D.";
            return true;
        }
        // As every 3-D plot (PlotGestures.hpp): a drag pans the volume, with Ctrl it turns it.
        if ((selectSweep_ && spatialParameterAxis_) || boxMode_) box_ = Box{point, point};
        else { rememberVolume(); drag_ = Drag{point, view_, control}; }
        return true;
    }
    if (!selectSweep_) push();
    if (selectSweep_ || boxMode_ || shift) box_ = Box{point, point};
    else drag_ = Drag{point, view_};
    return true;
}

bool SweepPlot::toolbarKey(WPARAM key) {
    const auto usable = [](const Hit& hit) { return hit.action && !hit.tooltip.empty(); };
    const auto first = std::find_if(hits_.begin(), hits_.end(), usable);
    if (key == VK_F6 && first != hits_.end()) {
        toolbarFocus_ = toolbarFocus_ ? 0 : first->action;
        return true;
    }
    if (!toolbarFocus_ || first == hits_.end()) return false;
    const auto current = std::find_if(hits_.begin(), hits_.end(), [&](const Hit& hit) { return hit.action == toolbarFocus_; });
    if (key == VK_ESCAPE) { toolbarFocus_ = 0; return true; }
    if (key == VK_LEFT || key == VK_RIGHT) {
        if (key == VK_LEFT) {
            const auto left = std::find_if(std::make_reverse_iterator(current), hits_.rend(), usable);
            toolbarFocus_ = (left == hits_.rend() ? std::find_if(hits_.rbegin(), hits_.rend(), usable) : left)->action;
        } else {
            const auto right = current == hits_.end() ? first : std::find_if(std::next(current), hits_.end(), usable);
            toolbarFocus_ = (right == hits_.end() ? first : right)->action;
        }
        return true;
    }
    if ((key == VK_RETURN || key == VK_SPACE) && current != hits_.end()) {
        const auto action = current->action;
        const auto r = current->rect;
        pointerDown({static_cast<LONG>(r.X + r.Width / 2), static_cast<LONG>(r.Y + r.Height / 2)}, false);
        toolbarFocus_ = action;
        return true;
    }
    return false;
}

std::vector<std::pair<RECT, std::wstring>> SweepPlot::toolbarTooltips() const {
    std::vector<std::pair<RECT, std::wstring>> tools;
    for (const auto& hit : hits_) {
        if (hit.tooltip.empty()) continue;
        const auto& r = hit.rect;
        tools.emplace_back(RECT{LONG(r.X), LONG(r.Y), LONG(std::ceil(r.GetRight())), LONG(std::ceil(r.GetBottom()))}, hit.tooltip);
    }
    return tools;
}

double SweepPlot::pointParameter(POINT point) const {
    if (adhere_ && snap_) return *snap_;
    const double shown = dataX(std::clamp(double(point.x), double(plot_.X), double(plot_.GetRight())));
    return parameterOf(shown);
}

void SweepPlot::trackPointSelection(POINT point, bool commit) {
    auto& drag = *pointDrag_;
    drag.moved |= std::abs(point.x - drag.pixel) > (drag.range ? 6 : 2);
    const auto parameter = drag.moved ? pointParameter(point) : drag.start;
    if (!std::isfinite(parameter) || !figure_) return;
    const bool range = drag.range && drag.moved && parameter != drag.start;
    const bool live = !drag.range && drag.moved && pointMarker_ != parameter;   // the line takes the trajectory with it
    pointRange_ = range ? std::optional(std::pair{drag.start, parameter}) : std::nullopt;
    pointMarker_ = parameter;
    if (commit) pointOrdinate_ = drag.ordinate;
    if (commit || live)
        selectedPoint_ = SweepPointSelection{figure_->sweep().sweepRefinementSource, xLabel_, parameter,
            drag.ordinate, figure_->sweep().sweepRefinementSlice, range ? std::optional(drag.start) : std::nullopt,
            figure_->sweep().sweepVolumeSource ? figure_->sweep().sweepVolumeSource->root.u8string() : std::string{}};
}

bool SweepPlot::onPointLine(float x) const {
    return pointMarker_ && view_.x1 > view_.x0
        && std::abs(plot_.X + (shownX(*pointMarker_) - view_.x0) / (view_.x1 - view_.x0) * plot_.Width - x) <= 6 * scale_;
}

void SweepPlot::clearPointMarker() {
    pointMarker_.reset();
    pointRange_.reset();
    pointDrag_.reset();
    pointPlayback_.reset();
    pointBifurcations_.reset();
    cursor_.reset();
}

bool SweepPlot::restorePointSelection(const SweepPointSelection& selection) {
    if (pointDrag_ || !figure_ || figure_->sweep().sweepRefinementSource.empty()
        || xLabel_ != selection.axis || figure_->sweep().sweepRefinementSlice != selection.slice) return false;
    const auto range = selection.rangeStart
        ? std::optional(std::pair{*selection.rangeStart, selection.parameter}) : std::nullopt;
    const bool changed = pointMarker_ != selection.parameter || pointRange_ != range;
    pointMarker_ = selection.parameter;
    pointRange_ = range;
    return changed;
}

bool SweepPlot::cancelPointDrag() {
    const auto drag = std::exchange(pointDrag_, {});
    if (!drag) return false;
    pointMarker_ = drag->previousMarker;
    pointRange_ = drag->previousRange;
    return true;
}

void SweepPlot::setPointPlayback(const Figure::TrajectoryTorus& torus) {
    if (!pointRange_ || !torus.sweepParameter || !figure_ || !(figure_->sweep().sweepWrapPeriod > 0)) return;
    auto& frame = pointPlayback_.emplace();
    frame.parameter = *torus.sweepParameter;
    const double scale = figure_->sweep().sweepWrapPeriod / 6.283185307179586;
    for (const auto& p : torus.intersections) {
        const auto ordinate = std::atan2(p[2], std::hypot(p[0], p[1]) - torus.majorRadius) * scale;
        if (std::isfinite(ordinate)) frame.ordinates.push_back(ordinate);
    }
}

bool SweepPlot::pointerMove(POINT point) {
    cursor_ = point;
    updateSnap(point);
    if (pointDrag_) { trackPointSelection(point, false); return true; }
    if (legendDrag_) {
        const float offset = std::clamp(legendDrag_->offset + static_cast<float>(legendDrag_->x - point.x),
            0.f, legendLimit_);
        return std::exchange(legendOffset_, offset) != offset;
    }
    if (box_) { box_->end = point; return true; }
    if (drag_) {
        if (spatialSweepShown()) {
            if (drag_->turn) orbitVolume(point.x - drag_->start.x, point.y - drag_->start.y);
            else panVolume(point.x - drag_->start.x, point.y - drag_->start.y);
            drag_->start = point;
            return true;
        }
        const double sx = (drag_->view.x1 - drag_->view.x0) / plot_.Width;
        const double sy = (drag_->view.y1 - drag_->view.y0) / plot_.Height;
        view_.x0 = drag_->view.x0 - (point.x - drag_->start.x) * sx;
        view_.x1 = drag_->view.x1 - (point.x - drag_->start.x) * sx;
        if (!drag_->xOnly) {
            view_.y0 = drag_->view.y0 + (point.y - drag_->start.y) * sy;
            view_.y1 = drag_->view.y1 + (point.y - drag_->start.y) * sy;
        }
        clampValueAxis(view_);
        return true;
    }
    return selectPoint_ && !pointMarker_;
}

bool SweepPlot::toggleSweepSelection() {
    if (!figure_ || figure_->sweep().sweepRefinementSource.empty()) return false;
    if (cancelSweepSelection()) return true;
    if (dragging()) return false;
    selectSweep_ = true;
    if (selectPoint_) { selectPoint_ = false; clearPointMarker(); selectedPoint_.reset(); pointSelectionClosed_ = true; }
    boxMode_ = false;
    return true;
}

bool SweepPlot::togglePointSelection() {
    if (spatialSweepShown() || !figure_ || figure_->sweep().sweepRefinementSource.empty() ||
        !(figure_->sweep().sweepWrapPeriod > 0) || dragging()) return false;
    cancelSweepSelection();
    boxMode_ = false;
    selectPoint_ = !selectPoint_;
    // Off: the red line goes, and so does the trajectory beside the plot.
    if (!selectPoint_) { clearPointMarker(); selectedPoint_.reset(); pointSelectionClosed_ = true; }
    return true;
}

bool SweepPlot::cancelSweepSelection() {
    if (!selectSweep_) return false;
    selectSweep_ = false;
    box_.reset();
    return true;
}

bool SweepPlot::cancelSweepDrag() {
    if (!sweepDragActive()) return false;
    box_.reset();
    notice_ = L"Sweep drag canceled. Drag again to select a new range.";
    return true;
}

bool SweepPlot::pointerUp(POINT point) {
    if (pointDrag_) {
        trackPointSelection(point, true);
        pointDrag_.reset();
        return true;
    }
    if (legendDrag_) {
        pointerMove(point);
        legendDrag_.reset();
        return true;
    }
    if (box_) {
        const auto a = *box_; box_.reset();
        if (selectSweep_) {
            const auto parameter = [&](POINT at) {
                if (spatialSweepShown()) return spatialParameter(at);
                const double shown = dataX(std::clamp(double(at.x), double(plot_.X), double(plot_.GetRight())));
                return parameterOf(shown);
            };
            const auto start = parameter(a.start), end = parameter(point);
            const auto first = std::min(start, end), last = std::max(start, end);
            const double distance = spatialSweepShown() ? std::hypot(point.x - a.start.x, point.y - a.start.y)
                                                        : std::abs(point.x - a.start.x);
            if (distance > 6 && std::isfinite(first) && std::isfinite(last) && first < last) {
                selectedRange_ = SweepRangeSelection{figure_->sweep().sweepRefinementSource, xLabel_, first, last,
                                                     figure_->sweep().sweepRefinementSlice,
                                                     figure_->sweep().sweepVolumeSource ? figure_->sweep().sweepVolumeSource->root.u8string() : std::string{},
                                                     logAxis_ ? centres_ : dynsyslab::core::LogDistanceAxis{}};
                selectSweep_ = false;
            } else if (distance <= 6) {
                notice_ = L"Sweep selection is too narrow. Zoom in or drag across at least 7 pixels.";
            } else {
                notice_ = L"Sweep selection did not span two parameter values. Drag along the parameter axis.";
            }
            return true;
        }
        if (spatialSweepShown()) { boxZoomVolume(a.start, point); return true; }
        const double w = std::abs(a.end.x - a.start.x), h = std::abs(a.end.y - a.start.y);
        if (w > 6 && h > 6) {
            const double g0 = dataX(std::min(a.start.x, a.end.x)), g1 = dataX(std::max(a.start.x, a.end.x));
            const double t1 = dataY(std::min(a.start.y, a.end.y)), t0 = dataY(std::max(a.start.y, a.end.y));
            setView({g0, g1, t0, t1});
        } else {   // a click, not a zoom
            if (!history_.empty()) history_.pop_back();
            clickComponent(point, gesture::modifiers() | gesture::kShift);
        }
        return true;
    }
    if (drag_) {
        if (spatialSweepShown()) { drag_.reset(); return true; }
        const bool moved = view_.x0 != drag_->view.x0 || view_.y0 != drag_->view.y0;
        drag_.reset();
        if (!moved && !history_.empty()) history_.pop_back();
        if (!moved) clickComponent(point, gesture::modifiers());
        return true;
    }
    return false;
}

bool SweepPlot::doubleClick(POINT point) {
    if (!plot_.Contains(static_cast<float>(point.x), static_cast<float>(point.y))) return false;
    if (selectPoint_ || selectSweep_) return pointerDown(point, false);
    return reset();
}

bool SweepPlot::back() {
    if (spatialSweepShown()) return backVolume();
    if (history_.empty()) return false;
    setView(history_.back()); history_.pop_back();
    return true;
}

bool SweepPlot::reset() {
    if (spatialSweepShown()) { resetVolume(); return true; }
    push(); view_ = home_; return true;
}

bool SweepPlot::leave() {
    const bool had = selectPoint_ && !pointMarker_ && cursor_.has_value();
    cursor_.reset();
    return had;
}

std::wstring SweepPlot::statusContext() const {
    if (!notice_.empty()) return notice_;
    if (selectSweep_) return L"Drag along the parameter axis. Right-click cancels the drag. Esc exits Issue sweep.";
    return raster_ ? sweepboard::utf16(raster_->error) : std::wstring{};
}

gesture::Pointer SweepPlot::pointer(POINT point) const {
    using gesture::Pointer;
    const float x = static_cast<float>(point.x), y = static_cast<float>(point.y);
    if (legendDrag_ || (legendLimit_ > 0 && legendHit_.Contains(x, y))) return Pointer::width;
    for (const auto& hit : hits_) if (hit.action && hit.rect.Contains(x, y)) return Pointer::hand;
    if (drag_) return drag_->turn ? Pointer::turn : Pointer::move;
    if (!plot_.Contains(x, y)) return Pointer::arrow;
    if (pointDrag_) return pointDrag_->range ? Pointer::box : Pointer::closedHand;
    if (selectPoint_ && !spatialSweepShown() && onPointLine(x) && !(gesture::modifiers() & gesture::kShift)) return Pointer::openHand;   // the line can be dragged
    if (boxMode_ || selectSweep_ || selectPoint_ || box_) return Pointer::box;
    if (!drag_ && componentAt(point)) return Pointer::hand;   // a click selects it
    if (!spatialSweepShown() && (gesture::modifiers() & gesture::kKeys) == gesture::kShift) return Pointer::box;   // Shift drags a zoom box
    if (spatialSweepShown() && (gesture::modifiers() & gesture::kKeys) == gesture::kControl) return Pointer::turn;
    return gesture::pointerFor(gesture::diagramWheelAxis(gesture::modifiers(), spatialSweepShown()));
}

}  // namespace dsl
