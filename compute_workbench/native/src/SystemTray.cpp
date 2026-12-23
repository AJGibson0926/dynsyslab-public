#include "SystemTray.hpp"

#include "dynsyslab_compute/Backend.hpp"
#include "dynsyslab_compute/PanelCommon.hpp"
#include "dynsyslab_viewer/ArchiveView.hpp"
#include "dynsyslab_viewer/DocumentView.hpp"
#include "dynsyslab_viewer/FolderTab.hpp"

#include <mutex>
#include <dynsyslab/core/Execution.hpp>
#include <dynsyslab/workflow/CurveCluster.hpp>

#include <algorithm>
#include <chrono>
#include <stdexcept>
#include <thread>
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

SystemTray::~SystemTray() {
    for (auto& slot : slots_) if (slot.stop) slot.stop->store(true);
    // A preview stops at its next step and then removes its folder; a diagram's load cannot be stopped and is not waited for.
    if (auto& preview = slots_[0].task; preview.valid()) preview.wait_for(std::chrono::seconds(2));
}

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
    dsl::setSweepColoursInBackground(true);   // a window never waits for the colours of a sweep
    window_ = CreateWindowExW(WS_EX_CONTROLPARENT, kClassName, L"Preview and bifurcations", WS_CHILD | WS_CLIPCHILDREN | WS_CLIPSIBLINGS,
        0, 0, 0, 0, parent, nullptr, instance, this);
    if (!window_) return false;
    for (auto& slot : slots_) if (!slot.canvas.create(window_, fonts)) return false;
    ShowWindow(slots_[1].canvas.handle(), SW_HIDE);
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

void SystemTray::restore(Tab tab) {
    if (tab == tab_) return;
    tab_ = tab;
    restored_ = true;
    for (const HWND button : tabs_) InvalidateRect(button, nullptr, FALSE);
    layout();
}

void SystemTray::show(const dynsyslab::core::SystemConfiguration& system, const std::string& job, const std::wstring& why) {
    std::string key = system.identifier + '\n' + system.preset;
    for (const auto& [name, value] : system.parameters) key += '\n' + name + '=' + dsl::json::dump(value);
    if (!std::exchange(restored_, false) && key == systemKey_ && job == job_ && why == why_) return;
    system_ = system;
    systemKey_ = std::move(key);
    job_ = job;
    why_ = why;
    refresh();
}

// Asks for what the shown tab needs. A load under way stops for a newer one; its picture stays until the next is there.
void SystemTray::refresh() {
    const bool preview = tab_ == Tab::preview;
    auto& now = slot();
    const auto key = preview ? "p" + job_ : "b" + systemKey_;
    if (key != now.wanted) {
        now.wanted = key;
        if (now.stop) now.stop->store(true);
        if (preview && job_.empty()) {
            now.task = {};
            now.shown = key;
            now.canvas.setMessage(L"Preview", why_);
        } else {
            if (!now.canvas.hasPayload() || (!preview && drawn_ != system_.identifier))   // the last system's diagram would pass for this one's
                now.canvas.setMessage(preview ? L"Preview" : L"Bifurcation diagram", preview ? L"Integrating…" : L"Reading the sweep…");
            start(tab_, !preview);
        }
    }
    layout();
}

// A diagram comes in two steps: at once the stored overview with the curves and constants (the Viewer's first frame), then the
// colour modes, which read every label sidecar the first time and come from the colour cache afterwards.
void SystemTray::start(Tab tab, bool startup) {
    const bool preview = tab == Tab::preview;
    auto& now = slots_[std::size_t(tab)];
    const auto key = now.wanted;
    now.stop = std::make_shared<std::atomic_bool>(false);
    // A detached thread: std::async's future would make a newer request, or closing the window, wait for this one.
    std::packaged_task<Result()> work([key, preview, startup, job = job_, system = system_, root = archiveRoot_, stop = now.stop,
            whole = whole_ && drawn_ == system_.identifier ? diagram_ : std::filesystem::path{}] {
        SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
        // Never destroyed: a detached load may outlive the program's statics.
        static auto& known = *new std::mutex;
        static auto& lately = *new std::map<std::filesystem::path, std::map<std::string, std::filesystem::path>>;
        static auto& full = *new std::mutex;   // full loads are heavy: one at a time, and an abandoned one never starts
        std::unique_lock<std::mutex> turn(full, std::defer_lock);
        if (!preview && !startup) turn.lock();
        Result out{key, {}, {}, {}};
        out.partial = startup;
        if (stop->load()) return out;
        try {
            if (preview) out.payload = integrate(job, stop);
            else {
                // The sweep catalogue is busy while sweeps run, and a lookup then comes back short: the last full answer stands in.
                std::map<std::string, double> parameters = system.parameters;
                try { parameters = dynsyslab::core::createSystem(system)->configuration().parameters; } catch (const std::exception&) {}
                auto all = dsl::bifurcationDiagrams(root, system.identifier, parameters);
                {
                    const std::lock_guard lock(known);
                    auto& before = lately[root];
                    for (const auto& [name, source] : before) all.emplace(name, source);
                    before = all;
                }
                const auto found = all.find(system.identifier);
                if (found == all.end()) out.message = L"No parameter sweep of this system yet. The Assistant can submit one; \"Add sweeps…\" looks in another archive.";
                else if (found->second == whole) out.same = true;   // other parameters, the same sweep: its picture stays
                else {
                    out.diagram = found->second;
                    // Every sweep of the system, as the Viewer's "All sweeps of this problem" shows them.
                    out.payload = std::make_shared<dsl::Payload>(dsl::documentPayload(found->second, startup ? "sweep_composite:startup" : "sweep_composite"));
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
    now.task = work.get_future();
    std::thread(std::move(work)).detach();
    SetTimer(window_, kPollTimer, 40, nullptr);
}

void SystemTray::poll(Tab tab) {
    auto& now = slots_[std::size_t(tab)];
    if (!now.task.valid() || now.task.wait_for(std::chrono::seconds(0)) != std::future_status::ready) return;
    auto result = now.task.get();
    const bool preview = tab == Tab::preview;
    if (result.key != now.wanted) return;   // refresh() started the newer one
    // A preview that was stopped comes back empty: ask again, or the tray stays blank with nothing in it to say why.
    if (!result.payload && result.message.empty() && !result.same) { start(tab, !preview); return; }
    now.shown = result.key;
    if (result.same) { layout(); return; }
    if (!preview) { diagram_ = result.diagram; drawn_ = system_.identifier; whole_ = result.payload && !result.partial; }
    if (result.payload) {
        RECT area{};
        GetClientRect(now.canvas.handle(), &area);
        result.payload->columns = area.right > area.bottom || result.payload->figures.size() > 2 ? 2 : 1;
        if (!preview && !result.partial && now.canvas.hasPayload()) now.canvas.updateSweepPayload(result.payload);
        else now.canvas.setPayload(result.payload);
    } else if (preview || !now.canvas.hasPayload())   // a full load that fails leaves the stored overview in place
        now.canvas.setMessage(preview ? L"No preview" : L"No bifurcation diagram", result.message);
    layout();
    if (result.partial && result.payload) start(tab, false);   // the colour modes follow
}

void SystemTray::layout() {
    RECT area{};
    GetClientRect(window_, &area);
    const auto px = [&](int v) { return scalePixels(window_, v); };
    const int side = px(dsl::kSideTabWidth);
    int y = 0;
    for (const auto& [tab, tall] : {std::pair{tabs_[0], px(84)}, {tabs_[1], px(108)}}) { MoveWindow(tab, 0, y, side, tall, TRUE); y += tall + px(3); }
    const int left = side + px(4), width = std::max(1, int(area.right) - left);
    const bool button = tab_ == Tab::bifurcations && slot().shown == slot().wanted;
    const int row = button ? px(27) : 0, plot = std::max(1, int(area.bottom) - (row ? row + px(4) : 0));
    MoveWindow(slot().canvas.handle(), left, 0, width, plot, TRUE);
    for (auto& other : slots_) ShowWindow(other.canvas.handle(), &other == &slot() ? SW_SHOWNA : SW_HIDE);
    if (button) MoveWindow(open_, left, int(area.bottom) - row, px(120), row, TRUE);
    if (button) SetWindowTextW(open_, diagram_.empty() ? L"Add sweeps…" : L"Open in Viewer");
    ShowWindow(open_, button ? SW_SHOWNA : SW_HIDE);
}

LRESULT SystemTray::message(UINT messageValue, WPARAM wparam, LPARAM lparam) {
    const bool diagram = tab_ == Tab::bifurcations && slot().shown == slot().wanted && !diagram_.empty();
    switch (messageValue) {
    case WM_SIZE: if (open_) layout(); return 0;
    case WM_TIMER: 
        if (wparam != kPollTimer) break;
        poll(Tab::preview);
        poll(Tab::bifurcations);
        if (!slots_[0].task.valid() && !slots_[1].task.valid()) KillTimer(window_, kPollTimer);
        return 0;
    case WM_COMMAND:
        if (HIWORD(wparam) != BN_CLICKED) break;
        if (const int tab = LOWORD(wparam) - kFirstTab; tab == 0 || tab == 1) { select(Tab(tab)); return 0; }
        if (LOWORD(wparam) == kOpen && diagram && opened_) { opened_(diagram_); return 0; }
        if (LOWORD(wparam) == kOpen) {
            const auto folder = dsl::chooseFolder(GetAncestor(window_, GA_ROOT), L"Add sweeps: an archive with a \"sweeps\" folder");
            if (folder.empty()) return 0;
            try { dsl::addSweepArchive(archiveRoot_, folder); slot().wanted.clear(); refresh(); }
            catch (const std::exception& error) { slot().canvas.setMessage(L"No sweeps added", dsl::wide(error.what())); }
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
