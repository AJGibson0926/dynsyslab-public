#include "dynsyslab_viewer/Workbench.hpp"
#include "dynsyslab_viewer/ComparisonPayload.hpp"
#include "dynsyslab_viewer/PlotExport.hpp"
#include "dynsyslab_viewer/Process.hpp"
#include "ComparisonDialog.hpp"
#include "DocumentPayload.hpp"
#include "PhaseContext.hpp"
#include "SweepPlot.hpp"
#include "dynsyslab_viewer/SweepLabels.hpp"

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
        auto current = std::find(sweepWorkers_.begin(), sweepWorkers_.end(), boardWorker_);
        if (current == sweepWorkers_.end()) { current = sweepWorkers_.begin(); boardWorker_ = "all"; }
        SendMessageW(workerSelect_, CB_RESETCONTENT, 0, 0);
        for (const auto& worker : sweepWorkers_)
            SendMessageW(workerSelect_, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(wide(worker).c_str()));
        SendMessageW(workerSelect_, CB_SETCURSEL, std::distance(sweepWorkers_.begin(), current), 0);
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

void Workbench::selectSweepRange() {
    auto range = plots_.takeSweepSelection();
    if (!range) return;
    if (sweepSubmitTask_.valid()) {
        plots_.setSweepNotice(L"A sweep submission is already in progress");
        return;
    }
    std::wostringstream description;
    description << (range->axis == "gamma" ? L"Normalized driving amplitude (\u03b3)" : wide(range->axis))
                << L" from " << std::setprecision(12) << range->first << L" to " << range->last;
    SweepDialogSelection dialog{description.str(), fonts_.body};
    if (!showSweepDialog(window_, dialog)) return;
    json::Value request = json::Value::Object{{"schema", "dynsyslab.sweep-refinement/v1"},
        {"source", range->source}, {"first", range->first}, {"last", range->last}, {"points", double(dialog.count)},
        {"strategy", kStrategyNames[dialog.target]}, {"order", dialog.progressive ? "progressive" : "sequential"}};
    if (range->slice) request.at("slice") = *range->slice;
    const auto archives = arguments_.backend.archiveRoot;
    plots_.setSweepNotice(L"Submitting range to the scheduler…");
    sweepSubmitTask_ = std::async(std::launch::async, [request = std::move(request), archives] {
        SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
        return callSweepSidecar(request, archives);
    });
}

void Workbench::pollSweepSubmission() {
    if (!sweepSubmitTask_.valid() ||
        sweepSubmitTask_.wait_for(std::chrono::milliseconds(0)) != std::future_status::ready) return;
    try {
        const auto result = sweepSubmitTask_.get();
        const auto count = static_cast<std::size_t>(result.at("orbits_to_compute").number());
        plots_.setSweepNotice(count ? L"Queued " + sweepCountText(count) + L" new orbits"
                                    : L"The archive already covers this range");
        retrySweepRefresh_ = true;
    } catch (const std::exception& error) {
        plots_.setSweepNotice({});
        MessageBoxW(window_, wide(error.what()).c_str(), L"Sweep submission failed", MB_OK | MB_ICONERROR);
    }
}

LRESULT CALLBACK Workbench::pointTrajectoryProcedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    auto* workbench = reinterpret_cast<Workbench*>(GetWindowLongPtrW(window, GWLP_USERDATA));
    if (message == WM_NCCREATE) {
        const auto* create = reinterpret_cast<const CREATESTRUCTW*>(lparam);
        workbench = static_cast<Workbench*>(create->lpCreateParams);
        SetWindowLongPtrW(window, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(workbench));
    }
    if (workbench && message == WM_SIZE && workbench->pointTrajectoryPlot_) {
        RECT client{};
        GetClientRect(window, &client);
        MoveWindow(workbench->pointTrajectoryPlot_->handle(), 0, 0, client.right, client.bottom, TRUE);
        return 0;
    }
    if (workbench && message == WM_NCDESTROY) {
        workbench->pointTrajectoryWindow_ = nullptr;
        workbench->pointTrajectoryPlot_.reset();
        workbench->pendingPointSelection_.reset();
        if (auto* sweep = workbench->plots_.shownSweepPlot()) sweep->clearPointMarker();
        InvalidateRect(workbench->plots_.handle(), nullptr, FALSE);
        SetWindowLongPtrW(window, GWLP_USERDATA, 0);
    }
    return DefWindowProcW(window, message, wparam, lparam);
}

void Workbench::selectSweepPoint() {
    pendingPointSelection_ = plots_.takePointSelection();
    if (!pendingPointSelection_) return;
    if (!pointTrajectoryWindow_) {
        const auto instance = GetModuleHandleW(nullptr);
        constexpr wchar_t windowClass[] = L"DynSysLabSweepTrajectory";
        WNDCLASSW specification{};
        specification.lpfnWndProc = pointTrajectoryProcedure;
        specification.hInstance = instance;
        specification.lpszClassName = windowClass;
        specification.hCursor = LoadCursorW(nullptr, IDC_ARROW);
        RegisterClassW(&specification);
        pointTrajectoryWindow_ = CreateWindowExW(0, windowClass, L"Trajectory at selected parameter",
            WS_OVERLAPPEDWINDOW | WS_CLIPCHILDREN, CW_USEDEFAULT, CW_USEDEFAULT, 850, 680,
            window_, nullptr, instance, this);
        if (!pointTrajectoryWindow_) {
            pendingPointSelection_.reset();
            if (auto* sweep = plots_.shownSweepPlot()) sweep->clearPointMarker();
            InvalidateRect(plots_.handle(), nullptr, FALSE);
            return;
        }
        pointTrajectoryPlot_ = std::make_unique<PlotCanvas>();
        if (!pointTrajectoryPlot_->create(pointTrajectoryWindow_, plotFonts_)) {
            DestroyWindow(pointTrajectoryWindow_);
            return;
        }
    }
    pointTrajectoryPlot_->setMessage(L"Preparing trajectory", L"Looking for a matching archived solution");
    ShowWindow(pointTrajectoryWindow_, SW_SHOWNORMAL);
    RECT client{};
    GetClientRect(pointTrajectoryWindow_, &client);
    MoveWindow(pointTrajectoryPlot_->handle(), 0, 0, client.right, client.bottom, TRUE);
    pollPointTrajectory();
}

void Workbench::pollPointTrajectory() {
    if (pointTrajectoryTask_.valid()) {
        if (pointTrajectoryTask_.wait_for(std::chrono::seconds(0)) != std::future_status::ready) return;
        try {
            auto result = pointTrajectoryTask_.get();
            if (pointTrajectoryPlot_ && !pendingPointSelection_)
                pointTrajectoryPlot_->setPayload(std::make_shared<Payload>(std::move(result)));
        } catch (const std::exception& error) {
            if (pointTrajectoryPlot_ && !pendingPointSelection_)
                pointTrajectoryPlot_->setMessage(L"Trajectory unavailable", wide(error.what()));
        }
    }
    if (!pendingPointSelection_ || !pointTrajectoryPlot_) return;
    auto point = std::move(*pendingPointSelection_);
    pendingPointSelection_.reset();
    const auto archive = arguments_.backend.archiveRoot;
    pointTrajectoryTask_ = std::async(std::launch::async, [point = std::move(point), archive] {
        SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
        json::Value request = json::Value::Object{{"source", point.source}, {"parameter", point.parameter},
            {"ordinate", point.ordinate}};
        if (point.slice) request.at("slice") = *point.slice;
        const auto trajectory = callSweepTrajectorySidecar(request, archive);
        Payload payload{trajectory.at("archive").string(), "three_d", "Driven trajectory", 1};
        Figure figure{"three_d"};
        figure.title = point.axis + " = " + narrow(sweepNumberText(point.parameter, 8))
            + (trajectory.at("reused").boolean(false) ? " (archived trajectory)" : " (new trajectory)");
        figure.xLabel = "Torus x"; figure.yLabel = "Torus y"; figure.zLabel = "Torus z";
        figure.legendPlacement = "none";
        constexpr double tau = 6.28318530717958647693;
        const double major = trajectory.at("major_radius").number(), minor = trajectory.at("minor_radius").number();
        const auto guide = [&](double fixed, bool meridian) {
            Trace wire;
            wire.color = "#b8c7d7";
            wire.opacity = .55;
            wire.lineWidthPoints = .65;
            for (int i = 0; i <= 96; ++i) {
                const double variable = tau * i / 96;
                const double angle = meridian ? variable : fixed;
                const double phase = meridian ? fixed : variable;
                const double r = major + minor * std::cos(angle);
                wire.x.push_back(r * std::cos(phase));
                wire.y.push_back(r * std::sin(phase));
                wire.z.push_back(minor * std::sin(angle));
            }
            figure.traces.push_back(std::move(wire));
        };
        for (int i = 0; i < 4; ++i) {
            guide(tau * i / 4, false);
            guide(tau * i / 4, true);
        }
        Trace trace;
        trace.label = "Continuous trajectory";
        trace.color = "#2466b2";
        for (const auto& sample : trajectory.at("torus").array()) {
            const auto& point = sample.array();
            if (point.size() != 3) continue;
            trace.x.push_back(point[0].number());
            trace.y.push_back(point[1].number());
            trace.z.push_back(point[2].number());
        }
        if (trace.x.size() < 2) throw std::runtime_error("The solution has too few continuous trajectory samples.");
        figure.traces.push_back(std::move(trace));
        payload.figures.push_back(std::move(figure));
        return payload;
    });
}

void Workbench::copyPlots() {
    (void)copyPlotToClipboard(window_, plots_);
}

void Workbench::savePlots() {
    std::wstring stem = L"dynsyslab-plot";
    if (selected_ >= 0) stem = wide(catalog_.items[static_cast<std::size_t>(selected_)].label);
    if (observablesActive_) stem += L"-observables";
    else if (!activeView_.empty()) stem += L"-" + wide(activeView_);
    (void)savePlotToDisk(window_, plots_, stem);
}

void Workbench::openPostprocessor() {
    if (selected_<0) return;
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
