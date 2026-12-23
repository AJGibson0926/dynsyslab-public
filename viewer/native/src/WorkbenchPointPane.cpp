// The panes of a point picked in the bifurcation diagram: the torus, the legend strip and the Poincare section; the movie of a
// swept range is in WorkbenchPointMovie.cpp (docs/architecture/TORUS_SECTIONS.md). A pick asks the solver for its own attractor only; the other attractors
// and the unstable orbits are asked for when the legend switches them on. The solver stores every reply with the sweep.
#include "dynsyslab_viewer/Workbench.hpp"
#include "PhaseContext.hpp"
#include "PointPane.hpp"
#include "SectionPlot.hpp"
#include "SweepPlot.hpp"
#include "TorusLegend.hpp"
#include "TorusSectionData.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>

namespace dsl {
namespace {

Payload pointTrajectoryPayload(const SweepPointSelection& selection, const std::filesystem::path& archive, bool movie, bool dragging,
                               bool several, const std::shared_ptr<TorusDisplay>& display) {
    json::Value request = json::Value::Object{{"source", selection.source}, {"parameter", selection.parameter},
        {"ordinate", selection.ordinate}, {"contract", "dynsyslab.torus-sections/1"}, {"periods", pointSetting(movie ? "solver.movie_periods" : "solver.periods")},
        {"coexisting", display->all || several}, {"search", display->unstable.load()},
        {"bifurcations", !movie && !dragging && display->bifurcations},
        {"basins", !movie && !dragging && display->basins}};
    if (selection.slice) request.at("slice") = *selection.slice;
    const auto sections = parseTorusSections(callSweepTrajectorySidecar(request, archive));
    sections->display = display;
    sections->axis = selection.axis;
    Payload payload{"sweep-point-trajectory", "three_d", "Driven trajectory", 1};
    Figure figure{"three_d"};
    figure.legendPlacement = "none";
    figure.cameraAzimuthDegrees = pointSetting("display.camera_azimuth_degrees");
    figure.cameraElevationDegrees = pointSetting("display.camera_elevation_degrees");
    figure.cameraZoom = pointSetting("display.camera_zoom");   // the torus fills a rectangle wider than high
    auto& torus = figure.trajectoryTorus.emplace();
    torus.majorRadius = sections->majorRadius;
    torus.minorRadius = sections->minorRadius;
    torus.sweepParameter = selection.parameter;
    torus.sweepAxis = selection.axis;
    torus.sectionPhase = sections->drivePhase;
    torus.sections = sections;
    // The sweep's own section (the drive phase it samples at) of each attractor drawn: the points a movie moves on the diagram.
    for (std::size_t i = 0; i < sections->attractors.size(); ++i)
        if (sections->drawn(sections->attractors[i]))
            for (const auto& p : sections->torusSection(i, sections->drivePhase, 64)) torus.intersections.push_back({p.x, p.y, p.z});
    Trace trace;
    trace.label = "Continuous trajectory";
    trace.color = "#000000";
    for (const auto& attractor : sections->attractors)
        if (attractor.selected)
            for (const auto& p : attractor.curve) { trace.x.push_back(p.x); trace.y.push_back(p.y); trace.z.push_back(p.z); }
    if (trace.x.size() < 2) throw std::runtime_error("The solution has too few continuous trajectory samples.");
    figure.traces.push_back(std::move(trace));
    payload.figures.push_back(std::move(figure));
    return payload;
}

}  // namespace

bool Workbench::ensurePointTrajectoryPane() {
    if (pointTrajectoryPlot_) return true;
    auto pane = std::make_unique<PlotCanvas>();
    if (!pane->create(window_, plotFonts_)) return false;
    pointTrajectoryPlot_ = std::move(pane);
    pointTrajectoryPlot_->setTorusSectionObserver([this](double angle) {
        pointSectionAngle_ = angle;
        if (pointSectionPlot_) pointSectionPlot_->setAngle(angle);
    });
    pointSectionPlot_ = std::make_shared<SectionPlot>();
    if (!pointSectionPlot_->create(window_)) pointSectionPlot_.reset();
    if (!pointDisplay_) pointDisplay_ = torusDisplay();   // the options outlive the pane
    pointLegend_ = std::make_shared<TorusLegend>();
    if (!pointLegend_->create(window_, pointDisplay_, [this](bool needsData) { pointDisplayChanged(needsData); },
                              [this](double parameter, double ordinate) { goToPoint(parameter, ordinate); })) pointLegend_.reset();
    layout();
    return true;
}

// A bifurcation of the legend's list: the line of the diagram goes there, with the orbit that bifurcates.
void Workbench::goToPoint(double parameter, double ordinate) {
    if (!displayedPointSelection_) return;
    auto selection = *displayedPointSelection_;
    selection.rangeStart.reset();
    selection.parameter = parameter;
    selection.ordinate = ordinate;
    startPointSelection(std::move(selection));
}

// Whether the legend asks for something the solver was not asked for with the point shown.
bool Workbench::pointDataMissing() const {
    if (pointMovieRange_)
        return std::any_of(pointMovieFrames_.begin(), pointMovieFrames_.end(), [this](const auto& frame) { return frame && !pointDataEnough(*frame); });
    return pointShown_ && !pointDataEnough(*pointShown_);
}

bool Workbench::pointDataEnough(const Payload& frame) const {
    const auto& torus = frame.figures.front().trajectoryTorus;
    return !torus || !torus->sections || ((!pointDisplay_->all || torus->sections->hasAll) && (!pointDisplay_->unstable || torus->sections->hasUnstable)
        && (!pointDisplay_->bifurcations || pointMovieRange_ || torus->sections->hasBifurcations)
        && (!pointDisplay_->basins || pointMovieRange_ || torus->sections->hasBasins));
}

// An option of the legend: what the solver already returned is only drawn again; otherwise the point or the movie is asked for.
void Workbench::pointDisplayChanged(bool needsData) {
    fitPointLegend();
    const bool missing = needsData && pointDataMissing();
    const bool building = needsData && pointMovieRange_ && !pointMovieReady();
    if ((missing || building) && displayedPointSelection_) startPointSelection(*displayedPointSelection_);
    else if (pointShown_) {
        if (pointMovieRange_ && pointMovieReady()) { pointGif_.clear(); ++pointGifRevision_; updatePointMovieButtons(); updatePointMovieRange(); }
        showTrajectoryFrame(pointShown_);
    }
}

void Workbench::resetPointViews() {
    if (pointTrajectoryPlot_) pointTrajectoryPlot_->resetCameras();
    pointCameras_.clear();
    if (pointSectionPlot_) pointSectionPlot_->resetView();
}

void Workbench::closePointTrajectoryPane() {
    ++pointGeneration_;
    (void)plots_.takePointSelection();
    pendingPointSelection_.reset();
    pointMovieRange_.reset();
    displayedPointSelection_.reset();
    pointShown_.reset();
    pointMovieFrames_.clear();
    pointSolved_.clear();
    pointGif_.clear();
    pointMoviePaused_ = false;
    status_.finish("point-animation");
    pointTrajectoryPlayVisible_ = false;
    KillTimer(window_, kPointMovieTimer);
    pointCameras_.clear();
    pointColourKey_.clear();
    if (pointTrajectoryPlot_) {
        const auto focus = GetFocus();
        const bool restoreFocus = focus == pointTrajectoryPlot_->handle() || focus == pointTrajectoryClose_
            || focus == pointTrajectorySave_ || focus == pointTrajectoryPlay_;
        DestroyWindow(pointTrajectoryPlot_->handle());
        pointTrajectoryPlot_.reset();
        if (pointSectionPlot_) DestroyWindow(pointSectionPlot_->handle());
        pointSectionPlot_.reset();
        if (pointLegend_) DestroyWindow(pointLegend_->handle());
        pointLegend_.reset();
        pointSectionAngle_.reset();
        layout();
        if (restoreFocus) SetFocus(plots_.handle());
    }
    if (auto* sweep = plots_.shownSweepPlot()) sweep->clearPointMarker();
    InvalidateRect(plots_.handle(), nullptr, FALSE);
}

void Workbench::selectSweepPoint() {
    auto selection = plots_.takePointSelection();
    if (!selection) return;
    const bool opening = !pointTrajectoryPlot_;
    if (!ensurePointTrajectoryPane()) {
        closePointTrajectoryPane();
        plots_.setSweepNotice(L"Unable to open the trajectory pane");
        return;
    }
    // The end of a drag repeats its last parameter.
    if (const auto& shown = displayedPointSelection_; shown && !shown->rangeStart && !selection->rangeStart && shown->source == selection->source
        && shown->parameter == selection->parameter && shown->ordinate == selection->ordinate && shown->slice == selection->slice
        && !pointDataMissing()) return;
    // A component selected in the diagram is what the panes show, so a new selection switches "All attractors" off; it can be
    // switched on again beside it. Without a selection the option is what the settings say.
    if (const auto* sweep = plots_.shownSweepPlot(); sweep && sweep->selection().revision() != pointSelectionRevision_) {
        const bool had = std::exchange(pointSelectionHeld_, !sweep->selection().empty());
        pointSelectionRevision_ = sweep->selection().revision();
        pointSolved_.clear();
        if (pointSelectionHeld_) pointDisplay_->all = false;
        else if (had) pointDisplay_->all = torusDisplay()->all.load();
        if (pointLegend_) InvalidateRect(pointLegend_->handle(), nullptr, FALSE);
    }
    startPointSelection(std::move(*selection));
    if (opening && !pointMovieRange_) messagePointPane(L"Solving the selected point");
}

void Workbench::messagePointPane(const std::wstring& message) {
    if (!pointTrajectoryPlot_) return;
    if (auto state = pointTrajectoryPlot_->captureState(); state.payload) pointCameras_ = std::move(state.cameras3D);
    pointShown_.reset();
    pointTrajectoryPlot_->setMessage({}, message);
    if (pointSectionPlot_) pointSectionPlot_->setMessage(message);
    if (pointLegend_) pointLegend_->setData(nullptr);
    fitPointLegend();
}

// False while the diagram has not read the samples it would take the colours from.
bool Workbench::colourPoint(const Payload& frame) {
    const auto* sweep = plots_.shownSweepPlot();
    if (!sweep || frame.figures.empty() || !frame.figures.front().trajectoryTorus) return true;
    const auto& data = frame.figures.front().trajectoryTorus->sections;
    if (!data) return true;
    auto colours = std::make_shared<TorusSectionData::Colours>();
    for (const auto& attractor : data->attractors) colours->attractors.push_back(sweep->pointColours(data->parameter, data->ordinates(attractor.grid)));
    for (const auto& orbit : data->orbits)
        colours->orbits.push_back(orbit.attractor ? sweep->pointColours(data->parameter, data->ordinates(orbit.loop)) : std::vector<std::uint32_t>{});
    const bool found = std::none_of(colours->attractors.begin(), colours->attractors.end(), [](const auto& c) { return c.empty(); });
    data->setColours(std::move(colours));
    return found;
}

// Which of the frame's attractors belong to the components selected in the diagram.
void Workbench::choosePointAttractors(const Payload& frame) {
    const auto* sweep = plots_.shownSweepPlot();
    const auto& data = frame.figures.front().trajectoryTorus->sections;
    if (!sweep || !data) return;
    const auto& selection = sweep->selection();
    if (selection.empty()) { data->setChosen(nullptr); return; }
    auto chosen = std::make_shared<TorusSectionData::Chosen>();
    for (const auto& attractor : data->attractors) chosen->attractors.push_back(selection.contains(data->parameter, data->ordinates(attractor.grid)));
    for (const auto& orbit : data->orbits) chosen->orbits.push_back(orbit.attractor && selection.contains(data->parameter, data->ordinates(orbit.loop)));
    data->setChosen(std::move(chosen));
}

void Workbench::matchPointColours() {
    const auto* sweep = plots_.shownSweepPlot();
    if (!sweep || !pointShown_) return;
    auto key = sweep->colourKey();
    if (key == pointColourKey_) return;
    bool found = colourPoint(*pointShown_);
    for (const auto& frame : pointMovieFrames_) if (frame && frame != pointShown_) found = colourPoint(*frame) && found;
    pointColourKey_ = found ? std::move(key) : std::string{};   // asked again until everything has its colour
    if (pointMovieRange_ && found) { pointGif_.clear(); ++pointGifRevision_; updatePointMovieButtons(); }
    showTrajectoryFrame(pointShown_);
}

// The legend takes the lines it has something for. A movie keeps those of its fullest frame, and a drag of the line never
// gives lines back, so that the plots do not jump from frame to frame.
void Workbench::fitPointLegend() {
    if (!pointLegend_) return;
    int lines = pointLegend_->lines();
    if (pointMovieRange_)
        for (const auto& frame : pointMovieFrames_)
            if (const auto* torus = torusOf(frame); torus && torus->sections) lines = std::max(lines, pointLegend_->lines(torus->sections.get()));
    const int before = pointLegend_->preferredHeight();
    if (const auto* sweep = plots_.shownSweepPlot(); sweep && sweep->pointDragging()) lines = std::max(lines, pointLegendLines_);
    pointLegendLines_ = lines;
    pointLegend_->setLines(lines);
    if (pointLegend_->preferredHeight() != before) layout();
}

void Workbench::startPointSelection(SweepPointSelection selection) {
    // While the line is dragged the points follow one another: the one being solved is still shown, then the newest.
    const bool follows = !selection.rangeStart && !pointMovieRange_ && displayedPointSelection_;
    if (!follows) ++pointGeneration_;
    pointMovieFrames_.clear();
    pointMovieRange_.reset();
    pointGif_.clear();
    pointMoviePaused_ = false;
    updatePointMovieRange();
    updatePointMovieButtons();
    pendingPointSelection_.reset();
    displayedPointSelection_ = selection;
    if (selection.rangeStart) {
        startPointMovie(std::move(selection));
    } else {
        status_.progress("point-animation", L"Solving the selected point");
        pendingPointSelection_ = std::move(selection);
    }
    pollPointTrajectory();
}

void Workbench::showTrajectoryFrame(const std::shared_ptr<Payload>& payload) {
    pointShown_ = payload;
    // The section plane keeps the angle the user turned it to while frames change (the movie or another point).
    if (!payload->figures.empty())
        if (auto& torus = payload->figures.front().trajectoryTorus; torus && torus->sections) {
            if (pointSectionAngle_) torus->sectionPhase = *pointSectionAngle_;
            else pointSectionAngle_ = torus->sectionPhase;
            if (pointSectionPlot_) {
                pointSectionPlot_->setData(torus->sections);
                pointSectionPlot_->setAngle(*pointSectionAngle_);
            }
            if (pointLegend_) {
                pointLegend_->setData(torus->sections);
                fitPointLegend();
            }
        }
    pointTrajectoryPlot_->updateTrajectoryFrame(payload);
    if (!pointCameras_.empty()) {   // back from a message: the view the torus had
        auto state = pointTrajectoryPlot_->captureState();
        state.cameras3D = std::exchange(pointCameras_, {});
        pointTrajectoryPlot_->restoreState(std::move(state));
    }
    if (auto* sweep = plots_.shownSweepPlot())
        if (const auto* torus = torusOf(payload)) {
            sweep->setPointBifurcations(torus->sections);
            InvalidateRect(plots_.handle(), nullptr, FALSE);
        }
    // Now, together: left to the queue, these small paints would wait behind the diagram's in a drag or a movie. The torus takes
    // the longest and each pane appears when it is finished, so it goes first: after the others, it would show the last frame
    // beside their new one all that time.
    UpdateWindow(pointTrajectoryPlot_->handle());
    if (pointLegend_) UpdateWindow(pointLegend_->handle());
    if (pointSectionPlot_) UpdateWindow(pointSectionPlot_->handle());
    if (auto* sweep = plots_.shownSweepPlot(); sweep && pointMovieRange_)
        if (const auto* torus = torusOf(payload)) {
            sweep->restorePointSelection(*pointMovieRange_);
            sweep->setPointPlayback(*torus);
            InvalidateRect(plots_.handle(), nullptr, FALSE);
        }
}

void Workbench::takePointResults() {
    for (std::size_t i = 0; i < pointTasks_.size();) {
        if (pointTasks_[i].result.wait_for(std::chrono::seconds(0)) != std::future_status::ready) { ++i; continue; }
        auto task = std::move(pointTasks_[i]);
        pointTasks_.erase(pointTasks_.begin() + std::ptrdiff_t(i));
        const bool current = pointTrajectoryPlot_ && task.generation == pointGeneration_;
        try {
            auto frame = std::make_shared<Payload>(task.result.get());
            if (!current) continue;
            choosePointAttractors(*frame);
            if (!colourPoint(*frame)) pointColourKey_.clear();
            if (!task.frame) {
                if (!pendingPointSelection_) status_.finish("point-animation", L"Selected trajectory ready");
                showTrajectoryFrame(frame);
                continue;
            }
            pointMovieFrames_[*task.frame] = frame;
            pointSolved_[pointMovieParameters_[*task.frame]] = frame;
            pointMovieProgress();
        } catch (const std::exception& error) {
            if (!current || (!task.frame && pendingPointSelection_)) continue;
            ++pointGeneration_;
            pointMovieRange_.reset();
            pointMovieFrames_.clear();
            pointShown_.reset();
            status_.finish("point-animation", L"Trajectory unavailable. " + wide(error.what()));
            pointTrajectoryPlot_->setMessage(L"Trajectory unavailable", wide(error.what()));
            if (pointSectionPlot_) pointSectionPlot_->setMessage(L"Trajectory unavailable");
        }
    }
}

void Workbench::pollPointTrajectory() {
    if (displayedPointSelection_)
        if (auto* sweep = plots_.shownSweepPlot(); sweep && sweep->restorePointSelection(*displayedPointSelection_))
            InvalidateRect(plots_.handle(), nullptr, FALSE);
    if (pointGifTask_.valid() && pointGifTask_.wait_for(std::chrono::seconds(0)) == std::future_status::ready) {
        const bool current = pointTrajectoryPlot_ && pointGifStarted_ == pointGifRevision_ && pointMovieReady();
        try {
            auto gif = pointGifTask_.get();
            if (current) {
                pointGif_ = std::move(gif);
                updatePointMovieButtons();
                status_.finish("point-animation", L"Trajectory GIF is ready to save");
            }
        } catch (const std::exception& error) {
            if (current) status_.finish("point-animation", L"Could not create GIF. " + wide(error.what()));
        }
    }
    takePointResults();
    if (!pointTrajectoryPlot_) return;
    matchPointColours();
    if (pointMovieReady()) {
        startPointMovieEncoding();
        if (const auto* sweep = plots_.shownSweepPlot(); pointMoviePaused_ || (sweep && sweep->pointDragging())
            || pointTrajectoryPlot_->torusSectionDragging()) return;   // the movie waits while the line or the plane is dragged
        if (const auto now = GetTickCount64(); now >= nextPointFrame_) {
            showTrajectoryFrame(pointMovieFrames_[pointMovieFrame_]);
            pointMovieFrame_ = (pointMovieFrame_ + 1) % pointMovieFrames_.size();
            const auto step = pointMovieStep();
            nextPointFrame_ += step;   // from the frame's due time: even steps
            if (nextPointFrame_ <= now) nextPointFrame_ = now + step;
        }
        return;
    }
    const auto start = [this](SweepPointSelection point, std::optional<std::size_t> frame) {
        // The sweep's own archive (it may be another root than the application's: management/sweep-archives.json).
        const auto archive = point.archiveRoot.empty() ? arguments_.backend.archiveRoot : std::filesystem::u8path(point.archiveRoot);
        const auto* sweep = plots_.shownSweepPlot();
        const bool dragging = sweep && sweep->pointDragging();   // the bifurcations wait for its end
        bool several = false;                                    // selected attractors at this value: all are solved, these are shown
        if (sweep) {
            const auto picks = sweep->selection().picks(point.parameter, point.ordinate);
            if (!picks.empty()) point.ordinate = picks.front();
            several = picks.size() > 1;
        }
        // A message says when it is done: the task timer waits behind every mouse move and repaint of a drag.
        auto work = std::make_shared<std::packaged_task<Payload()>>([point = std::move(point), archive, movie = frame.has_value(), dragging, several, display = pointDisplay_] {
            if (movie) SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
            return pointTrajectoryPayload(point, archive, movie, dragging, several, display);
        });
        PointTask task;
        task.result = work->get_future();
        task.generation = pointGeneration_;
        task.frame = frame;
        task.runner = std::async(std::launch::async, [work, window = window_] {
            (*work)();
            PostMessageW(window, kPointSolvedMessage, 0, 0);
        });
        pointTasks_.push_back(std::move(task));
    };
    const auto together = std::size_t(pointSetting("display.movie_tasks"));   // frames solved at once, below normal priority
    if (pendingPointSelection_) {
        // One at a time; one that no longer counts (another selection, a closed pane) does not hold up the next.
        const bool busy = pointTasks_.size() >= together
            || std::any_of(pointTasks_.begin(), pointTasks_.end(), [&](const auto& task) { return task.generation == pointGeneration_; });
        if (!busy) start(*std::exchange(pendingPointSelection_, {}), std::nullopt);
        return;
    }
    for (; pointMovieRange_ && nextPointTask_ < pointMovieFrames_.size() && pointTasks_.size() < together; ++nextPointTask_) {
        if (pointMovieFrames_[nextPointTask_]) continue;   // solved for another number of frames
        auto point = *pointMovieRange_;
        point.parameter = pointMovieParameters_[nextPointTask_];
        start(std::move(point), nextPointTask_);
    }
}

}  // namespace dsl
