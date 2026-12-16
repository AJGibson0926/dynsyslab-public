#include "SystemTray.hpp"

#include "dynsyslab_compute/Backend.hpp"
#include "dynsyslab_compute/PanelCommon.hpp"
#include "dynsyslab_viewer/ArchiveView.hpp"
#include "dynsyslab_viewer/DocumentView.hpp"
#include "dynsyslab_viewer/FolderTab.hpp"

#include <dynsyslab/core/Execution.hpp>
#include <dynsyslab/workflow/CurveCluster.hpp>

#include <algorithm>
#include <chrono>
#include <stdexcept>
#include <utility>

namespace dsl::compute {
namespace {

constexpr wchar_t kClassName[] = L"DynSysLabSystemTray";
constexpr UINT_PTR kPollTimer = 1;
constexpr int kFirstTab = 90, kOpen = 92;
constexpr std::chrono::seconds kPreviewTime{4};   // what is there by then is shown

std::filesystem::path temporaryFolder() {
    static std::atomic<unsigned> count{0};
    return std::filesystem::temp_directory_path() / (L"dynsyslab-preview-" + std::to_wstring(GetCurrentProcessId()) + L"-" + std::to_wstring(++count));
}

// Runs the job through the pipeline into a folder of its own, and takes the same plots as the Viewer's live solve.
std::shared_ptr<dsl::Payload> integrate(const std::string& job, const std::shared_ptr<std::atomic_bool>& stop) {
    const auto folder = temporaryFolder();
    struct Remove { std::filesystem::path path; ~Remove() { std::error_code ignored; std::filesystem::remove_all(path, ignored); } } remove{folder};
    BackendConfig config;
    config.archiveRoot = config.cache = folder;
    const auto source = folder / L"progress.json";
    const auto end = std::chrono::steady_clock::now() + kPreviewTime;
    std::filesystem::create_directories(folder);
    try { (void)Backend(std::move(config)).execute("run", job, {}, [&] { return stop->load() || std::chrono::steady_clock::now() > end; }, source); }
    catch (const dynsyslab::core::ExecutionCancelled&) { if (stop->load()) return {}; }
    auto payload = std::make_shared<dsl::Payload>(dsl::documentPayload(source, "document"));
    auto& figures = payload->figures;
    figures.erase(std::remove_if(figures.begin(), figures.end(), [](const auto& f) { return f.kind == "fourier"; }), figures.end());
    if (figures.size() > 3) figures.resize(3);
    for (auto& figure : figures) figure.gridSpan = 1;
    if (figures.size() == 3) figures.front().gridSpan = 2;   // the phase plane over the two states in time
    payload->defaultFontScale = 1.15;
    payload->timeSlider = true;   // a time along the bottom: the state then on the phase plane, a line through the time series
    return payload;
}

}  // namespace

std::string previewJob(const std::string& text, std::size_t most) {
    auto job = dsl::json::parse(text);
    using Object = dsl::json::Value::Object;
    job.at("archive") = Object{{"enabled", false}};
    job.at("campaign") = Object{{"enabled", false}};
    job.at("preflight") = Object{{"enabled", false}};
    auto& initial = job.at("initial_conditions");
    const auto count = static_cast<std::size_t>(std::max(1.0, initial.at("count").number(1)));
    if (count <= most) return dsl::json::dump(job);
    const auto sizes = dynsyslab::workflow::clusterSizes(initial, count);
    const auto& rows = std::as_const(initial).at("values").array();
    if (initial.at("mode").string() == "explicit" && rows.size() == count) {
        dsl::json::Value::Array kept, keptSizes;
        std::vector<std::size_t> perCluster(sizes.size());
        for (std::size_t k = 0; k < most; ++k) {
            const auto row = k * count / most;
            kept.push_back(rows[row]);
            ++perCluster[dynsyslab::workflow::clusterOf(sizes, row)];
        }
        for (const auto size : perCluster) if (size) keptSizes.emplace_back(static_cast<double>(size));
        initial.at("clusters") = static_cast<double>(keptSizes.size());
        initial.at("values") = std::move(kept);
        initial.at("cluster_sizes") = std::move(keptSizes);
    } else {
        initial.at("clusters") = static_cast<double>(std::min(sizes.size(), most));
        initial.object().erase("cluster_sizes");
    }
    initial.object().erase("cluster_specs");
    initial.at("count") = static_cast<double>(most);
    return dsl::json::dump(job);
}

SystemTray::~SystemTray() { if (stop_) stop_->store(true); }

bool SystemTray::create(HWND parent, const dsl::theme::Fonts& fonts) {
    const auto instance = GetModuleHandleW(nullptr);
    fonts_ = &fonts;
    WNDCLASSEXW type{sizeof(type)};
    type.lpfnWndProc = procedure;
    type.hInstance = instance;
    type.hCursor = LoadCursorW(nullptr, IDC_ARROW);
    type.lpszClassName = kClassName;
    if (!RegisterClassExW(&type) && GetLastError() != ERROR_CLASS_ALREADY_EXISTS) return false;
    if (!dsl::PlotCanvas::registerClass(instance)) return false;
    window_ = CreateWindowExW(WS_EX_CONTROLPARENT, kClassName, L"Preview and bifurcations", WS_CHILD | WS_CLIPCHILDREN | WS_CLIPSIBLINGS,
        0, 0, 0, 0, parent, nullptr, instance, this);
    if (!window_ || !canvas_.create(window_, fonts)) return false;
    tabs_ = {makeButton(window_, kFirstTab, L"Preview", fonts.body), makeButton(window_, kFirstTab + 1, L"Bifurcations", fonts.body)};
    open_ = makeButton(window_, kOpen, L"Open in Viewer", fonts.body);
    return tabs_[0] && tabs_[1] && open_;
}

void SystemTray::setActions(std::filesystem::path archiveRoot, std::function<void(const std::filesystem::path&)> open) {
    archiveRoot_ = std::move(archiveRoot);
    opened_ = std::move(open);
}

void SystemTray::select(Tab tab) {
    if (tab == tab_) return;
    tab_ = tab;
    for (const HWND button : tabs_) InvalidateRect(button, nullptr, FALSE);
    refresh();
}

void SystemTray::show(const std::string& system, const std::string& job, const std::wstring& why) {
    if (system == system_ && job == job_ && why == why_) return;
    system_ = system;
    job_ = job;
    why_ = why;
    refresh();
}

// Asks for what the tab needs. A preview under way stops for a newer one; its picture stays until the next is there.
void SystemTray::refresh() {
    const bool preview = tab_ == Tab::preview;
    const auto key = preview ? "p" + job_ : "b" + system_;
    if (key == wanted_) return;
    wanted_ = key;
    if (shown_.empty() || shown_.front() != key.front() || !canvas_.hasPayload())
        canvas_.setMessage(preview ? L"Preview" : L"Bifurcation diagram", preview ? L"Integrating…" : L"Reading the sweep…");
    layout();
    if (preview && job_.empty()) {
        if (stop_) stop_->store(true);
        shown_ = key;
        canvas_.setMessage(L"Preview", why_);
        return;
    }
    if (task_.valid()) { if (stop_) stop_->store(true); return; }   // poll() starts the new one
    stop_ = std::make_shared<std::atomic_bool>(false);
    task_ = std::async(std::launch::async, [key, preview, job = job_, system = system_, root = archiveRoot_, stop = stop_] {
        SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
        Result out{key, {}, {}, {}};
        try {
            if (preview) out.payload = integrate(job, stop);
            else {
                const auto all = dsl::bifurcationDiagrams(root);
                const auto found = all.find(system);
                if (found == all.end()) out.message = L"No parameter sweep of this system yet. The Assistant can submit one; \"Add sweeps…\" looks in another archive.";
                else {
                    out.diagram = found->second;
                    // Every sweep of the system, as the Viewer's "All sweeps of this problem" shows them.
                    out.payload = std::make_shared<dsl::Payload>(dsl::documentPayload(found->second, "sweep_composite"));
                    auto& figures = out.payload->figures;
                    figures.erase(std::remove_if(figures.begin(), figures.end(), [](const auto& f) { return f.kind != "sweep_bifurcation"; }), figures.end());
                    if (figures.empty()) throw std::runtime_error("This sweep has no points yet");
                    figures.resize(1);
                    figures.front().interaction = "view";   // pans and zooms as in the Viewer, with no modes or buttons
                }
            }
        } catch (const std::exception& error) { out.payload.reset(); out.message = dsl::wide(error.what()); }
        return out;
    });
    SetTimer(window_, kPollTimer, 40, nullptr);
}

void SystemTray::poll() {
    if (!task_.valid() || task_.wait_for(std::chrono::seconds(0)) != std::future_status::ready) return;
    KillTimer(window_, kPollTimer);
    auto result = task_.get();
    if (result.key != wanted_) {
        if (wanted_ != shown_) { wanted_.clear(); refresh(); }
        return;
    }
    shown_ = result.key;
    if (tab_ == Tab::bifurcations) diagram_ = result.diagram;
    RECT area{};
    GetClientRect(canvas_.handle(), &area);
    if (result.payload) result.payload->columns = area.right > area.bottom || result.payload->figures.size() > 2 ? 2 : 1;
    if (result.payload) canvas_.setPayload(result.payload);
    else if (!result.message.empty()) canvas_.setMessage(tab_ == Tab::preview ? L"No preview" : L"No bifurcation diagram", result.message);
    layout();
}

void SystemTray::layout() {
    RECT area{};
    GetClientRect(window_, &area);
    const auto px = [&](int v) { return scalePixels(window_, v); };
    const int side = px(dsl::kSideTabWidth);
    int y = 0;
    for (const auto& [tab, tall] : {std::pair{tabs_[0], px(84)}, {tabs_[1], px(108)}}) { MoveWindow(tab, 0, y, side, tall, TRUE); y += tall + px(3); }
    const int left = side + px(4), width = std::max(1, int(area.right) - left);
    const bool button = tab_ == Tab::bifurcations && shown_ == wanted_;
    const int row = button ? px(27) : 0, plot = std::max(1, int(area.bottom) - (row ? row + px(4) : 0));
    MoveWindow(canvas_.handle(), left, 0, width, plot, TRUE);
    if (button) MoveWindow(open_, left, int(area.bottom) - row, px(120), row, TRUE);
    if (button) SetWindowTextW(open_, diagram_.empty() ? L"Add sweeps…" : L"Open in Viewer");
    ShowWindow(open_, button ? SW_SHOWNA : SW_HIDE);
}

LRESULT SystemTray::message(UINT messageValue, WPARAM wparam, LPARAM lparam) {
    const bool diagram = tab_ == Tab::bifurcations && shown_ == wanted_ && !diagram_.empty();
    switch (messageValue) {
    case WM_SIZE: if (open_) layout(); return 0;
    case WM_TIMER: if (wparam == kPollTimer) { poll(); return 0; } break;
    case WM_COMMAND:
        if (HIWORD(wparam) != BN_CLICKED) break;
        if (const int tab = LOWORD(wparam) - kFirstTab; tab == 0 || tab == 1) { select(Tab(tab)); return 0; }
        if (LOWORD(wparam) == kOpen && diagram && opened_) { opened_(diagram_); return 0; }
        if (LOWORD(wparam) == kOpen) {
            const auto folder = dsl::chooseFolder(GetAncestor(window_, GA_ROOT), L"Add sweeps: an archive with a \"sweeps\" folder");
            if (folder.empty()) return 0;
            try { dsl::addSweepArchive(archiveRoot_, folder); wanted_.clear(); refresh(); }
            catch (const std::exception& error) { canvas_.setMessage(L"No sweeps added", dsl::wide(error.what())); }
            return 0;
        }
        break;
    case WM_DRAWITEM: {
        const auto& item = *reinterpret_cast<const DRAWITEMSTRUCT*>(lparam);
        if (item.CtlID == UINT(kOpen)) return SendMessageW(GetParent(window_), messageValue, wparam, lparam);   // drawn as the window's own
        dsl::drawFolderTab(item, int(item.CtlID) - kFirstTab == int(tab_), fonts_->body);
        return TRUE;
    }
    case WM_ERASEBKGND: {
        RECT area{};
        GetClientRect(window_, &area);
        const auto brush = CreateSolidBrush(dsl::theme::background);
        FillRect(reinterpret_cast<HDC>(wparam), &area, brush);
        DeleteObject(brush);
        return 1;
    }
    default: break;
    }
    return DefWindowProcW(window_, messageValue, wparam, lparam);
}

LRESULT CALLBACK SystemTray::procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    auto* self = reinterpret_cast<SystemTray*>(GetWindowLongPtrW(window, GWLP_USERDATA));
    if (message == WM_NCCREATE) {
        self = static_cast<SystemTray*>(reinterpret_cast<CREATESTRUCTW*>(lparam)->lpCreateParams);
        self->window_ = window;
        SetWindowLongPtrW(window, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(self));
    }
    if (message == WM_NCDESTROY) SetWindowLongPtrW(window, GWLP_USERDATA, 0);
    return self ? self->message(message, wparam, lparam) : DefWindowProcW(window, message, wparam, lparam);
}

}  // namespace dsl::compute
