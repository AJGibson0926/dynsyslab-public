#include "dynsyslab_viewer/Workbench.hpp"
#include "dynsyslab_viewer/ComparisonPayload.hpp"
#include "dynsyslab_viewer/PlotExport.hpp"
#include "dynsyslab_viewer/Process.hpp"
#include "ComparisonDialog.hpp"
#include "DocumentPayload.hpp"
#include "PhaseContext.hpp"
#include "SweepPlot.hpp"
#include "dynsyslab_viewer/SweepLabels.hpp"
#include "TrajectoryGif.hpp"
#include <commdlg.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cwchar>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <sstream>

namespace dsl {
namespace {

constexpr int kPoints = 401, kTarget = 402, kOrder = 403, kOrderNote = 404;
constexpr const wchar_t* kTargets[]{L"Fill parameter gaps", L"Search for coexisting attractors",
    L"Increase density with longer sampling", L"Trace a cascade with longer settling",
    L"Follow the branch in the opposite direction"};
constexpr const char* kStrategyNames[]{"grid", "attractors", "density", "cascade", "reverse"};

struct SweepDialogSelection {
    std::wstring range;
    HFONT font;
    int count = 201;
    int target = 0;
    bool progressive = false;
};

HWND sweepControl(HWND dialog, const wchar_t* type, const wchar_t* label, DWORD style,
                  int id, int x, int y, int width, int height, HFONT font, DWORD extended = 0) {
    RECT bounds{x, y, x + width, y + height};
    MapDialogRect(dialog, &bounds);
    const auto child = CreateWindowExW(extended, type, label, WS_CHILD | WS_VISIBLE | style,
        bounds.left, bounds.top, bounds.right - bounds.left, bounds.bottom - bounds.top,
        dialog, reinterpret_cast<HMENU>(static_cast<INT_PTR>(id)), GetModuleHandleW(nullptr), nullptr);
    theme::styleControl(child, font);
    return child;
}

void updateSweepOrder(HWND dialog) {
    const auto target = SendDlgItemMessageW(dialog, kTarget, CB_GETCURSEL, 0, 0);
    const bool continuation = target >= 3;
    if (continuation) SendDlgItemMessageW(dialog, kOrder, CB_SETCURSEL, 0, 0);
    EnableWindow(GetDlgItem(dialog, kOrder), !continuation);
    const bool progressive = SendDlgItemMessageW(dialog, kOrder, CB_GETCURSEL, 0, 0) == 1;
    SetDlgItemTextW(dialog, kOrderNote, continuation
        ? L"This target follows a continuation chain and needs sequential sampling."
        : progressive
            ? L"Covers the range lightly first, then fills between samples in up to three passes. Each parameter starts independently."
            : L"Queues points in order along the range, using the target's continuation settings.");
}

INT_PTR CALLBACK sweepDialogProc(HWND dialog, UINT message, WPARAM wparam, LPARAM lparam) {
    auto* state = reinterpret_cast<SweepDialogSelection*>(GetWindowLongPtrW(dialog, DWLP_USER));
    if (message == WM_INITDIALOG) {
        state = reinterpret_cast<SweepDialogSelection*>(lparam);
        SetWindowLongPtrW(dialog, DWLP_USER, reinterpret_cast<LONG_PTR>(state));
        SetWindowTextW(dialog, L"Select sweep");
        const auto add = [&](const wchar_t* type, const wchar_t* text, DWORD style, int id,
                             int x, int y, int width, int height, DWORD extended = 0) {
            return sweepControl(dialog, type, text, style, id, x, y, width, height, state->font, extended);
        };
        add(L"STATIC", state->range.c_str(), 0, -1, 10, 10, 280, 23);
        add(L"STATIC", L"&Target", 0, -1, 10, 37, 98, 13);
        const auto target = add(L"COMBOBOX", L"", WS_TABSTOP | CBS_DROPDOWNLIST, kTarget, 110, 34, 180, 105);
        for (const auto* label : kTargets) SendMessageW(target, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(label));
        SendMessageW(target, CB_SETCURSEL, 0, 0);
        add(L"STATIC", L"&Parameter values", 0, -1, 10, 59, 98, 13);
        const auto points = add(L"EDIT", L"201", WS_TABSTOP | ES_AUTOHSCROLL | ES_NUMBER, kPoints,
            110, 56, 65, 15, WS_EX_CLIENTEDGE);
        SendMessageW(points, EM_SETLIMITTEXT, 6, 0);
        add(L"STATIC", L"2 to 100,000", 0, -1, 182, 59, 106, 13);
        add(L"STATIC", L"Sampling &order", 0, -1, 10, 81, 98, 13);
        const auto order = add(L"COMBOBOX", L"", WS_TABSTOP | CBS_DROPDOWNLIST, kOrder, 110, 78, 180, 65);
        SendMessageW(order, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(L"Sequential across the range"));
        SendMessageW(order, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(L"Progressive coarse to fine"));
        SendMessageW(order, CB_SETCURSEL, 0, 0);
        add(L"STATIC", L"", 0, kOrderNote, 10, 103, 280, 32);
        add(L"BUTTON", L"&Queue sweep", WS_TABSTOP | BS_DEFPUSHBUTTON, IDOK, 148, 141, 76, 17);
        add(L"BUTTON", L"Cancel", WS_TABSTOP, IDCANCEL, 232, 141, 58, 17);
        updateSweepOrder(dialog);
        SetFocus(points);
        SendMessageW(points, EM_SETSEL, 0, -1);
        return FALSE;
    }
    if (message == WM_CLOSE || (message == WM_COMMAND && LOWORD(wparam) == IDCANCEL)) {
        EndDialog(dialog, IDCANCEL);
        return TRUE;
    }
    if (message != WM_COMMAND || !state) return FALSE;
    switch (LOWORD(wparam)) {
    case kTarget: case kOrder:
        if (HIWORD(wparam) == CBN_SELCHANGE) updateSweepOrder(dialog);
        return TRUE;
    case IDOK: {
        BOOL valid = FALSE;
        const auto count = GetDlgItemInt(dialog, kPoints, &valid, FALSE);
        wchar_t entered[7]{};
        const auto length = GetDlgItemTextW(dialog, kPoints, entered, static_cast<int>(std::size(entered)));
        if (!valid || count < 2 || count > 100000
            || !std::all_of(entered, entered + length, [](wchar_t c) { return c >= L'0' && c <= L'9'; })) {
            MessageBoxW(dialog, L"Enter a whole number from 2 to 100,000.", L"Parameter values", MB_OK | MB_ICONINFORMATION);
            SetFocus(GetDlgItem(dialog, kPoints));
            return TRUE;
        }
        state->count = static_cast<int>(count);
        state->target = static_cast<int>(SendDlgItemMessageW(dialog, kTarget, CB_GETCURSEL, 0, 0));
        state->progressive = SendDlgItemMessageW(dialog, kOrder, CB_GETCURSEL, 0, 0) == 1;
        EndDialog(dialog, IDOK);
        return TRUE;
    }
    default: return FALSE;
    }
}

bool showSweepDialog(HWND owner, SweepDialogSelection& selection) {
    #pragma pack(push, 2)
    struct Template {
        DLGTEMPLATE dialog;
        WORD menu, windowClass, title;
    };
    #pragma pack(pop)
    alignas(DWORD) const Template view{
        {WS_POPUP | WS_CAPTION | WS_SYSMENU | DS_MODALFRAME | DS_CENTER, WS_EX_CONTROLPARENT, 0, 0, 0, 301, 169},
        0, 0, 0};
    return DialogBoxIndirectParamW(GetModuleHandleW(nullptr), &view.dialog, owner, sweepDialogProc,
        reinterpret_cast<LPARAM>(&selection)) == IDOK;
}

}  // namespace

void Workbench::refreshSweepWorkers() {
    auto* sweep = plots_.shownSweepPlot();
    if (!sweep) return;
    const auto now = GetTickCount64();
    if (!sweepWorkers_.empty() && now < nextWorkerRefresh_) {
        sweep->setBoardWorker(boardWorker_);
        return;
    }
    nextWorkerRefresh_ = now + 3000;
    const auto root = arguments_.backend.archiveRoot;
    std::vector<std::string> workers{"all", "local"};
    try {
        const auto known = json::load((root / "job_manager" / "remote" / "hosts.json").wstring());
        for (const auto& [name, info] : known.at("hosts").object())
            if (name != "local" && name != "all" && !info.at("last_seen_utc").string().empty())
                workers.push_back(name);
    } catch (const std::exception&) {}
    if (workers != sweepWorkers_) {
        sweepWorkers_ = std::move(workers);
        if (std::find(sweepWorkers_.begin(), sweepWorkers_.end(), boardWorker_) == sweepWorkers_.end())
            boardWorker_ = "all";
        updateWorkerSelector();
    }
    sweep->setBoardWorker(boardWorker_);
}

void Workbench::chooseSweepWorkers() {
    refreshSweepWorkers();
    const auto folder = arguments_.backend.archiveRoot / "job_manager";
    const auto file = folder / "sweep-workers.json";
    try {
        if (arguments_.backend.archiveRoot.empty() || !std::filesystem::is_regular_file(folder / "state.sqlite"))
            throw std::runtime_error("No scheduler archive is open.");
        std::vector<std::string> defaults{"local"};
        if (std::filesystem::is_regular_file(file)) {
            defaults.clear();
            const auto settings = json::load(file.wstring());
            for (const auto& item : settings.at("default_workers").array()) defaults.push_back(item.string());
        }
        const auto menu = CreatePopupMenu();
        if (!menu) return;
        AppendMenuW(menu, MF_STRING | MF_GRAYED, 0, L"Run new sweeps on");
        for (std::size_t i = 0; i < sweepWorkers_.size(); ++i) {
            const auto& worker = sweepWorkers_[i];
            const bool checked = std::find(defaults.begin(), defaults.end(), worker) != defaults.end();
            AppendMenuW(menu, MF_STRING | (checked ? MF_CHECKED : 0), i + 1, wide(worker).c_str());
        }
        RECT rect{};
        GetWindowRect(workerDefaults_, &rect);
        const auto choice = TrackPopupMenu(menu, TPM_RETURNCMD | TPM_NONOTIFY, rect.left, rect.bottom, 0, window_, nullptr);
        DestroyMenu(menu);
        if (choice == 0 || choice > sweepWorkers_.size()) return;
        const auto& worker = sweepWorkers_[choice - 1];
        if (worker == "all") defaults = {worker};
        else {
            defaults.erase(std::remove(defaults.begin(), defaults.end(), "all"), defaults.end());
            const auto position = std::find(defaults.begin(), defaults.end(), worker);
            if (position == defaults.end()) defaults.push_back(worker);
            else if (defaults.size() > 1) defaults.erase(position);
        }
        json::Value::Array values;
        for (const auto& target : defaults) values.emplace_back(target);
        const auto temp = folder / ("sweep-workers-" + std::to_string(GetCurrentProcessId()) + ".tmp");
        {
            std::ofstream output(temp, std::ios::binary | std::ios::trunc);
            output << json::dump(json::Value::Object{{"schema", "dynsyslab.sweep-workers/v1"},
                {"default_workers", std::move(values)}}) << '\n';
            if (!output) throw std::runtime_error("Could not save the sweep worker preferences.");
        }
        if (!MoveFileExW(temp.c_str(), file.c_str(), MOVEFILE_REPLACE_EXISTING | MOVEFILE_WRITE_THROUGH))
            throw std::runtime_error("Could not replace the sweep worker preferences.");
    } catch (const std::exception& error) {
        MessageBoxW(window_, wide(error.what()).c_str(), L"Default sweep workers", MB_OK | MB_ICONERROR);
    }
}

void Workbench::findSweepCurves() {
    auto* plot = selected_ >= 0 ? plots_.shownSweepPlot() : nullptr;
    if (!plot) return;
    if (sweepCurveTask_.valid()) {
        status_.event(L"A curve search is already running");
        return;
    }
    const auto item = activeItem();
    const auto status = backend_.resolveSource(item);
    const auto root = status.parent_path().parent_path().parent_path();
    const auto id = status.parent_path().filename().u8string();
    curveSearchSource_ = item.source;
    const json::Value input = json::Value::Object{{"source", id}};
    curveSearchMailbox_ = std::make_shared<CurveSearchMailbox>();
    status_.progress("find-curves", L"Preparing archived curve search");
    if (plot->setCurveSearchBusy(true)) InvalidateRect(plots_.handle(), nullptr, FALSE);
    try {
        sweepCurveTask_ = std::async(std::launch::async, [input, root, mailbox = curveSearchMailbox_] {
            SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
            return callSweepCurvesSidecar(input, root, [mailbox](const std::string& message, std::size_t done, std::size_t total) {
                std::atomic_store(&mailbox->latest, std::make_shared<CurveSearchProgress>(CurveSearchProgress{message, done, total}));
            });
        });
    } catch (const std::exception& error) {
        curveSearchMailbox_.reset();
        status_.finish("find-curves", L"Curve search failed · " + wide(error.what()));
        if (plot->setCurveSearchBusy(false)) InvalidateRect(plots_.handle(), nullptr, FALSE);
    }
}

void Workbench::pollSweepCurves() {
    if (!sweepCurveTask_.valid()) return;
    const bool visible = selected_ >= 0 && activeItem().source == curveSearchSource_;
    const bool running = sweepCurveTask_.wait_for(std::chrono::milliseconds(0)) != std::future_status::ready;
    if (auto* plot = plots_.shownSweepPlot()) {
        if (plot->setCurveSearchBusy(running && visible)) InvalidateRect(plots_.handle(), nullptr, FALSE);
        else if (const auto bounds = plot->curveSearchClockBounds()) InvalidateRect(plots_.handle(), &*bounds, FALSE);
    }
    if (running) {
        if (const auto progress = std::atomic_exchange(&curveSearchMailbox_->latest, std::shared_ptr<CurveSearchProgress>{})) {
            auto message = wide(progress->message);
            std::optional<double> fraction;
            if (progress->planned) {
                fraction = double(progress->completed) / double(progress->planned);
                message += L" · " + sweepCountText(progress->completed) + L"/" + sweepCountText(progress->planned) + L" positions";
            }
            status_.progress("find-curves", std::move(message), fraction);
        }
        return;
    }
    curveSearchMailbox_.reset();
    try {
        const auto result = sweepCurveTask_.get();
        const auto p = static_cast<std::size_t>(result.at("p_series").number());
        const auto q = static_cast<std::size_t>(result.at("q_series").number());
        status_.finish("find-curves", sweepCountText(p) + L" P-curve traces · " + sweepCountText(q)
            + L" validated Q-curve segments");
        if (!visible) return;
        if (auto* plot = plots_.shownSweepPlot()) plot->showFoundCurves();
        retrySweepRefresh_ = true;
        InvalidateRect(plots_.handle(), nullptr, FALSE);
    } catch (const std::exception& error) {
        status_.finish("find-curves", L"Curve search failed · " + wide(error.what()));
    }
}

void Workbench::selectSweepRange() {
    auto range = plots_.takeSweepSelection();
    if (!range) return;
    std::wostringstream description;
    description << (range->axis == "gamma" ? L"Normalized driving amplitude (\u03b3)" : wide(range->axis))
                << L" from " << std::setprecision(12) << range->first << L" to " << range->last;
    SweepDialogSelection dialog{description.str(), fonts_.body};
    if (!showSweepDialog(window_, dialog)) return;
    json::Value request = json::Value::Object{{"schema", "dynsyslab.sweep-refinement/v1"},
        {"source", range->source}, {"first", range->first}, {"last", range->last}, {"points", double(dialog.count)},
        {"strategy", kStrategyNames[dialog.target]}, {"order", dialog.progressive ? "progressive" : "sequential"}};
    if (range->slice) request.at("slice") = *range->slice;
    pendingSweepSubmissions_.push_back(std::move(request));
    if (sweepSubmitTask_.valid())
        status_.progress("submit-sweep", L"Submitting sweep · Another sweep is waiting to be sent");
    else
        startSweepSubmission();
}

void Workbench::startSweepSubmission() {
    if (sweepSubmitTask_.valid() || pendingSweepSubmissions_.empty()) return;
    const auto archives = arguments_.backend.archiveRoot;
    status_.progress("submit-sweep", L"Submitting range to the scheduler…");
    while (!pendingSweepSubmissions_.empty()) {
        auto request = std::move(pendingSweepSubmissions_.front());
        pendingSweepSubmissions_.pop_front();
        try {
            sweepSubmitTask_ = std::async(std::launch::async, [request = std::move(request), archives] {
                SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
                return callSweepSidecar(request, archives);
            });
            return;
        } catch (const std::exception& error) {
            MessageBoxW(window_, wide(error.what()).c_str(), L"Sweep submission failed", MB_OK | MB_ICONERROR);
        }
    }
    status_.finish("submit-sweep");
}

void Workbench::pollSweepSubmission() {
    if (!sweepSubmitTask_.valid() ||
        sweepSubmitTask_.wait_for(std::chrono::milliseconds(0)) != std::future_status::ready) return;
    try {
        const auto result = sweepSubmitTask_.get();
        const auto count = static_cast<std::size_t>(result.at("orbits_to_compute").number());
        status_.finish("submit-sweep", count ? L"Queued " + sweepCountText(count) + L" new orbits"
                                            : L"The archive already covers this range");
        retrySweepRefresh_ = true;
    } catch (const std::exception& error) {
        status_.finish("submit-sweep", L"Sweep submission failed");
        MessageBoxW(window_, wide(error.what()).c_str(), L"Sweep submission failed", MB_OK | MB_ICONERROR);
    }
    startSweepSubmission();
}

bool Workbench::ensurePointTrajectoryPane() {
    if (pointTrajectoryPlot_) return true;
    auto pane = std::make_unique<PlotCanvas>();
    if (!pane->create(window_, plotFonts_)) return false;
    pointTrajectoryPlot_ = std::move(pane);
    layout();
    return true;
}

void Workbench::setPointTrajectorySaveVisible(bool visible) {
    if (pointTrajectorySaveVisible_ == visible) return;
    pointTrajectorySaveVisible_ = visible;
    layout();
}

void Workbench::closePointTrajectoryPane() {
    ++pointGeneration_;
    (void)plots_.takePointSelection();
    pendingPointSelection_.reset();
    pointMovieRange_.reset();
    displayedPointSelection_.reset();
    pointMovieFrames_.clear();
    pointGif_.clear();
    status_.finish("point-animation");
    pointTrajectorySaveVisible_ = false;
    if (pointTrajectoryPlot_) {
        const auto focus = GetFocus();
        const bool restoreFocus = focus == pointTrajectoryPlot_->handle()
            || focus == pointTrajectoryClose_ || focus == pointTrajectorySave_;
        DestroyWindow(pointTrajectoryPlot_->handle());
        pointTrajectoryPlot_.reset();
        layout();
        if (restoreFocus) SetFocus(plots_.handle());
    }
    if (auto* sweep = plots_.shownSweepPlot()) sweep->clearPointMarker();
    InvalidateRect(plots_.handle(), nullptr, FALSE);
}

namespace {
constexpr std::size_t kPointMovieFrames = 24;
constexpr std::size_t kMovieSamplesPerTrajectory = 1024;

Payload pointTrajectoryPayload(const SweepPointSelection& selection, const std::filesystem::path& archive, bool compact) {
    json::Value request = json::Value::Object{{"source", selection.source}, {"parameter", selection.parameter},
        {"ordinate", selection.ordinate}};
    if (selection.slice) request.at("slice") = *selection.slice;
    const auto trajectory = callSweepTrajectorySidecar(request, archive);
    Payload payload{trajectory.at("archive").string(), "three_d", "Driven trajectory", 1};
    Figure figure{"three_d"};
    figure.legendPlacement = "none";
    figure.cameraAzimuthDegrees = 40;
    figure.cameraElevationDegrees = 30;
    auto& torus = figure.trajectoryTorus.emplace();
    torus.majorRadius = trajectory.at("major_radius").number();
    torus.minorRadius = trajectory.at("minor_radius").number();
    torus.sweepParameter = selection.parameter;
    torus.sweepAxis = selection.axis;
    if (!trajectory.at("section_phase").isNull()) torus.sectionPhase = trajectory.at("section_phase").number();
    for (const auto& sample : trajectory.at("section_points").array()) {
        const auto& crossing = sample.array();
        if (crossing.size() == 3)
            torus.intersections.push_back({crossing[0].number(), crossing[1].number(), crossing[2].number()});
    }
    Trace trace;
    trace.label = "Continuous trajectory";
    trace.color = "#000000";
    const auto& samples = trajectory.at("torus").array();
    const auto count = compact ? std::min(kMovieSamplesPerTrajectory, samples.size()) : samples.size();
    for (std::size_t i = 0; i < count; ++i) {
        // Take an evenly spaced sample of the entire recorded interval, including both ends.
        const auto index = count > 1 ? i * (samples.size() - 1) / (count - 1) : 0;
        const auto& point = samples[index].array();
        if (point.size() != 3) continue;
        trace.x.push_back(point[0].number());
        trace.y.push_back(point[1].number());
        trace.z.push_back(point[2].number());
    }
    if (trace.x.size() < 2) throw std::runtime_error("The solution has too few continuous trajectory samples.");
    figure.traces.push_back(std::move(trace));
    payload.figures.push_back(std::move(figure));
    return payload;
}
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
    ++pointGeneration_;
    pointMovieFrames_.clear();
    displayedPointSelection_ = *selection;
    pointMovieRange_.reset();
    pointGif_.clear();
    setPointTrajectorySaveVisible(false);
    pendingPointSelection_.reset();
    if (selection->rangeStart) {
        pointMovieRange_ = std::move(selection);
        status_.progress("point-animation", L"Computing trajectory frames", 0.0);
        pointMovieFrame_ = 0;
        nextPointFrame_ = 0;
    } else {
        status_.progress("point-animation", L"Loading selected trajectory");
        pendingPointSelection_ = std::move(selection);
    }
    if (opening) pointTrajectoryPlot_->setMessage(L"Trajectory",
        pointMovieRange_ ? L"Computing the selected range" : L"Looking for a matching archived solution");
    pollPointTrajectory();
}

void Workbench::showTrajectoryFrame(const std::shared_ptr<Payload>& payload) {
    pointTrajectoryPlot_->updateTrajectoryFrame(payload);
    if (auto* sweep = plots_.shownSweepPlot(); sweep && pointMovieRange_ && !payload->figures.empty())
        if (const auto& torus = payload->figures.front().trajectoryTorus) {
            sweep->restorePointSelection(*pointMovieRange_);
            sweep->setPointPlayback(*torus);
            InvalidateRect(plots_.handle(), nullptr, FALSE);
        }
}

void Workbench::startPointMovieEncoding() {
    if (pointGifTask_.valid() || pointMovieFrames_.size() != kPointMovieFrames || pointGifGeneration_ == pointGeneration_)
        return;
    pointGifGeneration_ = pointGeneration_;
    status_.progress("point-animation", L"Encoding trajectory GIF");
    const auto state = pointTrajectoryPlot_->captureState();
    pointGifTask_ = std::async(std::launch::async, [frames = pointMovieFrames_, cameras = state.cameras3D] {
        SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
        return renderTrajectoryGif(frames, cameras);
    });
}

void Workbench::pollPointTrajectory() {
    if (displayedPointSelection_)
        if (auto* sweep = plots_.shownSweepPlot(); sweep && sweep->restorePointSelection(*displayedPointSelection_))
            InvalidateRect(plots_.handle(), nullptr, FALSE);
    if (pointGifTask_.valid() &&
        pointGifTask_.wait_for(std::chrono::seconds(0)) == std::future_status::ready) {
        try {
            auto gif = pointGifTask_.get();
            if (pointTrajectoryPlot_ && pointGifGeneration_ == pointGeneration_) {
                pointGif_ = std::move(gif);
                setPointTrajectorySaveVisible(true);
                status_.finish("point-animation", L"Trajectory GIF is ready to save");
            }
        } catch (const std::exception& error) {
            if (pointTrajectoryPlot_ && pointGifGeneration_ == pointGeneration_)
                status_.finish("point-animation", L"Could not create GIF. " + wide(error.what()));
        }
    }
    if (pointTrajectoryTask_.valid() &&
        pointTrajectoryTask_.wait_for(std::chrono::seconds(0)) == std::future_status::ready) {
        try {
            auto frame = std::make_shared<Payload>(pointTrajectoryTask_.get());
            if (pointTrajectoryPlot_ && pointTaskGeneration_ == pointGeneration_) {
                if (pointTaskMovie_) {
                    pointMovieFrames_.push_back(frame);
                    status_.progress("point-animation", L"Computing trajectory frames",
                        double(pointMovieFrames_.size()) / double(kPointMovieFrames));
                } else {
                    if (!pendingPointSelection_) status_.finish("point-animation", L"Selected trajectory ready");
                    showTrajectoryFrame(frame);
                }
                if (pointMovieFrames_.size() == kPointMovieFrames) {
                    pointMovieFrame_ = 0;
                    nextPointFrame_ = GetTickCount64();
                }
            }
        } catch (const std::exception& error) {
            if (pointTrajectoryPlot_ && pointTaskGeneration_ == pointGeneration_ && !pendingPointSelection_) {
                pointMovieRange_.reset();
                pointMovieFrames_.clear();
                status_.finish("point-animation", L"Trajectory unavailable. " + wide(error.what()));
                pointTrajectoryPlot_->setMessage(L"Trajectory unavailable", wide(error.what()));
            }
        }
    }
    if (!pointTrajectoryPlot_ || pointTrajectoryTask_.valid()) return;
    if (pointMovieFrames_.size() == kPointMovieFrames) {
        if (const auto* sweep = plots_.shownSweepPlot(); sweep && sweep->pointDragging()) return;
        startPointMovieEncoding();
        const auto now = GetTickCount64();
        if (now >= nextPointFrame_) {
            showTrajectoryFrame(pointMovieFrames_[pointMovieFrame_]);
            pointMovieFrame_ = (pointMovieFrame_ + 1) % kPointMovieFrames;
            nextPointFrame_ = now + kTrajectoryFrameMilliseconds;
        }
        return;
    }
    auto point = std::exchange(pendingPointSelection_, {});
    const bool movie = !point && pointMovieRange_.has_value();
    if (movie) {
        point = *pointMovieRange_;
        const auto start = *point->rangeStart;
        const auto fraction = double(pointMovieFrames_.size()) / double(kPointMovieFrames - 1);
        if (pointMovieFrames_.size() + 1 < kPointMovieFrames)
            point->parameter = start + fraction * (point->parameter - start);
    }
    if (!point) return;
    const auto archive = arguments_.backend.archiveRoot;
    pointTaskGeneration_ = pointGeneration_;
    pointTaskMovie_ = movie;
    pointTrajectoryTask_ = std::async(std::launch::async, [selection = std::move(*point), archive, movie] {
        SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
        return pointTrajectoryPayload(selection, archive, movie);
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

void Workbench::copyPlots() {
    (void)copyPlotToClipboard(window_, plots_);
}

void Workbench::saveSystemGraphics() {
    if (systemGraphicsExport_.valid()) return;
    const auto snapshot = plots_.captureState();
    if (!snapshot.payload || !snapshot.payload->animation) return;
    wchar_t path[MAX_PATH] = L"dynsyslab-system-graphics.gif";
    OPENFILENAMEW dialog{};
    dialog.lStructSize = sizeof(dialog);
    dialog.hwndOwner = window_;
    dialog.lpstrFilter = L"GIF animation (*.gif)\0*.gif\0\0";
    dialog.lpstrFile = path;
    dialog.nMaxFile = MAX_PATH;
    dialog.lpstrDefExt = L"gif";
    dialog.Flags = OFN_OVERWRITEPROMPT | OFN_PATHMUSTEXIST | OFN_NOCHANGEDIR;
    if (!GetSaveFileNameW(&dialog)) return;
    status_.progress("system-graphics-export", L"Rendering system graphics to GIF");
    systemGraphicsExport_ = std::async(std::launch::async,
        [snapshot, target = std::filesystem::path(path)] {
        const HRESULT apartment = CoInitializeEx(nullptr, COINIT_APARTMENTTHREADED);
        struct Apartment { HRESULT state; ~Apartment() { if (SUCCEEDED(state)) CoUninitialize(); } };
        const Apartment com{apartment};
        try {
            std::vector<std::shared_ptr<Payload>> frames;
            for (const auto& figure : snapshot.payload->figures) {
                auto frame = std::make_shared<Payload>();
                frame->view = snapshot.payload->view;
                frame->figures = {figure};
                frame->figures.front().dashboardPage = -1;
                frames.push_back(std::move(frame));
            }
            std::map<std::size_t, Plot3DCameraState> camera;
            const auto shown = snapshot.cameras3D.find(0);
            if (shown != snapshot.cameras3D.end()) camera.emplace(0, shown->second);
            const auto delay = static_cast<unsigned>(snapshot.payload->animation->frameSeconds * 1000);
            const auto gif = renderTrajectoryGif(frames, camera, delay);
            std::ofstream file(target, std::ios::binary | std::ios::trunc);
            file.write(reinterpret_cast<const char*>(gif.data()), static_cast<std::streamsize>(gif.size()));
            file.close();
            if (!file) throw std::runtime_error("Could not write the GIF file.");
            return std::wstring(L"Saved animation to ") + target.wstring();
        } catch (const std::exception& error) {
            return std::wstring(L"Animation export failed. ") + wide(error.what());
        }
    });
}

void Workbench::savePlots() {
    if (activeView_ == "system_graphics" && plots_.payloadIdentity()
        && plots_.payloadIdentity()->animation) {
        saveSystemGraphics();
        return;
    }
    std::wstring stem = L"dynsyslab-plot";
    if (selected_ >= 0) stem = wide(catalog_.items[static_cast<std::size_t>(selected_)].label);
    if (observablesActive_) stem += L"-observables";
    else if (!activeView_.empty()) stem += L"-" + wide(activeView_);
    (void)savePlotToDisk(window_, plots_, stem);
}

void Workbench::openPostprocessor() {
    if (selected_<0) return;
    if (postprocess_) { postprocess_(backend_.resolveSource(activeItem())); return; }
    wchar_t executableBuffer[32768]{};
    const DWORD count=GetModuleFileNameW(nullptr,executableBuffer,32768);
    const auto executable=std::filesystem::path(
        std::wstring(executableBuffer,count)).parent_path()/L"DynSysLab.exe";
    const auto source=backend_.resolveSource(
        catalog_.items[static_cast<std::size_t>(selected_)]);
    const std::vector<std::wstring> command{executable.wstring(),L"--project-root",
        arguments_.backend.projectRoot.wstring(),L"--archive-root",
        arguments_.backend.archiveRoot.wstring(),L"--cache",
        (arguments_.backend.cache.parent_path()/L"Compute").wstring(),L"--source",source.wstring(),
        L"--postprocessor"};
    const auto result=launchDetached(command,arguments_.backend.projectRoot.wstring());
    if(result.exitCode) plots_.setMessage(L"Unable to open Post-processor",result.error);
}

void Workbench::startAddPanel() {
    if (selected_ < 0 || taskActive_) return;
    const int requestedIndex = selected_;
    const CatalogItem item = catalog_.items[static_cast<std::size_t>(selected_)];
    std::optional<json::Value> resolvent;
    const auto settings = resolventSettings_.find(item.id);
    if (settings != resolventSettings_.end()) resolvent = settings->second;
    taskActive_ = true; updateExportButtons();
    task_ = std::async(std::launch::async, [this, item, requestedIndex, resolvent = std::move(resolvent)]() {
        AsyncResult result; result.kind = AsyncResult::Kind::PanelChoices;
        result.itemIndex = requestedIndex;
        try {
            if (resolvent) {
                std::vector<std::pair<std::string, Payload>> panels;
                panels.emplace_back("resolvent_plot", buildDocumentPayload(*resolvent, "resolvent_plot", item.source));
                result.panelChoices = composePanelChoices(std::move(panels));
            } else result.panelChoices = backend_.loadPanelChoices(item);
        }
        catch (const std::exception& error) { result.error = wide(error.what()); }
        return result;
    });
}

void Workbench::startComparison() {
    if (selected_ < 0 || activeView_.empty() || taskActive_ || observablesActive_) return;
    const auto selected = showComparisonDialog(
        window_, catalog_, selected_, activeView_, fonts_);
    if (!selected) return;
    const int firstIndex = selected_;
    const CatalogItem first = catalog_.items[static_cast<std::size_t>(firstIndex)];
    const CatalogItem second = catalog_.items[static_cast<std::size_t>(*selected)];
    const std::string view = activeView_;
    plots_.setMessage(L"Building synchronized comparison",
        wide(first.label) + L"  ↔  " + wide(second.label));
    updateExportButtons(); updatePageSelector();
    taskActive_ = true;
    task_ = std::async(std::launch::async, [this, first, second, firstIndex, view]() {
        AsyncResult result; result.itemIndex = firstIndex; result.view = view + " comparison"; result.sources = {first, second};
        try {
            const auto left = backend_.loadPayload(first, view);
            const auto right = backend_.loadPayload(second, view);
            result.payload = std::make_shared<Payload>(
                comparePayload(left, first.label, right, second.label));
        } catch (const std::exception& error) { result.error = wide(error.what()); }
        return result;
    });
}

}  // namespace dsl
