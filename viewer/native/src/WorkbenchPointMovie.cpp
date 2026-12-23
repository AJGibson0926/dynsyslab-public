// The movie of a swept range of the bifurcation diagram: its frames, equally spaced on the diagram's axis (in log-distance when
// that is on), their number, playing and saving (docs/architecture/TORUS_SECTIONS.md). A frame solved once is kept: another number
// of frames asks the solver only for the parameters it has not had yet.
#include "dynsyslab_viewer/Workbench.hpp"
#include "PointPane.hpp"
#include "SectionPlot.hpp"
#include "SweepPlot.hpp"
#include "TrajectoryGif.hpp"

#include <commdlg.h>

#include <algorithm>
#include <chrono>
#include <fstream>

namespace dsl {
namespace {

std::vector<std::size_t> frameChoices() {
    std::vector<std::size_t> out;
    for (const auto& n : dynsyslab::core::settings::value("torus-sections", "display.movie_frame_choices").array()) out.push_back(std::size_t(n.number()));
    return out;
}

}  // namespace

void Workbench::startPointMovie(SweepPointSelection range) {
    // Frames of the same orbit in the same sweep, whatever the range and their number.
    const auto same = [](const SweepPointSelection& a, const SweepPointSelection& b) {
        return a.source == b.source && a.slice == b.slice && a.archiveRoot == b.archiveRoot && a.ordinate == b.ordinate;
    };
    if (!pointSolvedFor_ || !same(*pointSolvedFor_, range)) pointSolved_.clear();
    pointSolvedFor_ = range;
    const auto count = std::max<std::size_t>(2, pointMovieCount_ ? pointMovieCount_ : std::size_t(pointSetting("display.movie_frames")));
    pointMovieCount_ = count;
    pointMovieRange_ = range;
    pointMovieFrames_.assign(count, nullptr);
    pointMovieParameters_.clear();
    const auto* sweep = plots_.shownSweepPlot();
    for (std::size_t i = 0; i < count; ++i) {
        const double fraction = double(i) / double(count - 1);
        const double at = sweep ? sweep->between(*range.rangeStart, range.parameter, fraction)
                                : *range.rangeStart + fraction * (range.parameter - *range.rangeStart);
        pointMovieParameters_.push_back(at);
        if (const auto known = pointSolved_.find(at); known != pointSolved_.end() && pointDataEnough(*known->second)) pointMovieFrames_[i] = known->second;
    }
    pointColourKey_.clear();   // the diagram's colours may have changed since a kept frame was solved
    nextPointTask_ = 0;
    nextPointFrame_ = 0;
    pointMovieProgress();
}

// After the start and every solved frame: how far it is, or the movie itself.
void Workbench::pointMovieProgress() {
    const auto total = pointMovieFrames_.size();
    const auto done = std::size_t(std::count_if(pointMovieFrames_.begin(), pointMovieFrames_.end(), [](const auto& f) { return f != nullptr; }));
    if (done == total) {   // only now: frames shown as they are solved would stutter where the solver takes longer
        pointMovieFrame_ = 0;
        nextPointFrame_ = GetTickCount64();
        ++pointGifRevision_;
        updatePointMovieRange();
    } else {
        status_.progress("point-animation", L"Computing trajectory frames", double(done) / double(total));
        messagePointPane(L"Computing the movie: " + std::to_wstring(done) + L" of " + std::to_wstring(total) + L" frames");
    }
    updatePointMovieButtons();
}

// The time between frames: the movie lasts as long with more of them, until they would follow too fast to be drawn.
unsigned Workbench::pointMovieStep() const {
    const double count = double(std::max<std::size_t>(1, pointMovieFrames_.size()));
    return unsigned(std::max(pointSetting("display.movie_frame_milliseconds"), 1000 * pointSetting("display.movie_seconds") / count));
}

void Workbench::choosePointMovieFrames() {
    if (!pointMovieRange_) return;
    const auto choices = frameChoices();
    const HMENU menu = CreatePopupMenu();
    for (std::size_t i = 0; i < choices.size(); ++i)
        AppendMenuW(menu, MF_STRING | (choices[i] == pointMovieCount_ ? MF_CHECKED : 0u), i + 1, (std::to_wstring(choices[i]) + L" frames").c_str());
    RECT at{};
    GetWindowRect(pointMovieFramesButton_, &at);
    const auto chosen = std::size_t(TrackPopupMenu(menu, TPM_RETURNCMD | TPM_NONOTIFY | TPM_LEFTALIGN | TPM_TOPALIGN, at.left, at.bottom, 0, window_, nullptr));
    DestroyMenu(menu);
    if (!chosen || choices[chosen - 1] == pointMovieCount_ || !displayedPointSelection_) return;
    pointMovieCount_ = choices[chosen - 1];
    startPointSelection(*displayedPointSelection_);
}

bool Workbench::pointMovieReady() const {
    return !pointMovieFrames_.empty()
        && std::all_of(pointMovieFrames_.begin(), pointMovieFrames_.end(), [](const auto& frame) { return frame != nullptr; });
}

// Play and Save come together once every frame is there; Save can be pressed as soon as the file has been encoded.
void Workbench::updatePointMovieButtons() {
    const bool play = pointTrajectoryPlot_ && pointMovieReady();
    SetWindowTextW(pointTrajectoryPlay_, pointMoviePaused_ ? L"Play" : L"Pause");
    InvalidateRect(pointTrajectoryPlay_, nullptr, FALSE);
    const auto frames = std::to_wstring(pointMovieCount_) + L" frames \u25BE";
    if (wchar_t now[64]{}; GetWindowTextW(pointMovieFramesButton_, now, 64) >= 0 && frames != now) SetWindowTextW(pointMovieFramesButton_, frames.c_str());
    const bool range = pointTrajectoryPlot_ && pointMovieRange_;
    EnableWindow(pointTrajectorySave_, play && !pointGif_.empty());
    if (play == pointTrajectoryPlayVisible_ && range == pointMovieFramesVisible_) return;
    pointTrajectoryPlayVisible_ = play;
    pointMovieFramesVisible_ = range;
    if (play) SetTimer(window_, kPointMovieTimer, 20, nullptr);   // the task timer alone is too coarse for even steps
    else KillTimer(window_, kPointMovieTimer);
    layout();
}

void Workbench::togglePointMovie() {
    if (!pointMovieReady()) return;
    pointMoviePaused_ = !pointMoviePaused_;
    nextPointFrame_ = GetTickCount64();
    updatePointMovieButtons();
}

// One ordinate range for all frames, so that the section moves and not its axis.
void Workbench::updatePointMovieRange() {
    if (!pointSectionPlot_) return;
    std::optional<std::pair<double, double>> range;
    if (pointMovieRange_)
        for (const auto& frame : pointMovieFrames_)
            if (const auto* torus = torusOf(frame); torus && torus->sections) {
                const auto [low, high] = torus->sections->rateRange();
                range = range ? std::pair{std::min(range->first, low), std::max(range->second, high)} : std::pair{low, high};
            }
    pointSectionPlot_->setRange(range);
}

void Workbench::startPointMovieEncoding() {
    if (pointGifTask_.valid() || !pointGif_.empty() || !pointMovieReady() || pointGifStarted_ == pointGifRevision_) return;
    pointGifStarted_ = pointGifRevision_;
    status_.progress("point-animation", L"Encoding trajectory GIF");
    const auto state = pointTrajectoryPlot_->captureState();
    pointGifTask_ = std::async(std::launch::async, [frames = pointMovieFrames_, cameras = state.cameras3D, step = pointMovieStep()] {
        SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
        return renderTrajectoryGif(frames, cameras, step);
    });
}

void Workbench::savePointTrajectory() {
    if (pointGif_.empty()) return;
    wchar_t path[MAX_PATH] = L"dynsyslab-trajectories.gif";
    OPENFILENAMEW dialog{};
    dialog.lStructSize = sizeof(dialog);
    dialog.hwndOwner = window_;
    dialog.lpstrFilter = L"GIF animation (*.gif)\0*.gif\0\0";
    dialog.lpstrFile = path;
    dialog.nMaxFile = MAX_PATH;
    dialog.lpstrDefExt = L"gif";
    dialog.Flags = OFN_OVERWRITEPROMPT | OFN_PATHMUSTEXIST | OFN_NOCHANGEDIR;
    // The dialog runs its own message loop. Keep the selected movie stable while it is open.
    const auto gif = pointGif_;
    if (!GetSaveFileNameW(&dialog)) return;
    std::ofstream file(std::filesystem::path(path), std::ios::binary | std::ios::trunc);
    file.write(reinterpret_cast<const char*>(gif.data()), static_cast<std::streamsize>(gif.size()));
    file.close();
    if (!file) MessageBoxW(window_, L"Could not write the GIF.", L"Save animation", MB_OK | MB_ICONERROR);
}

}  // namespace dsl
