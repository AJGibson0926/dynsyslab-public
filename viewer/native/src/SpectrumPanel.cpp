#include "dynsyslab_viewer/SpectrumPanel.hpp"

#include "ControllerJob.hpp"
#include "PhaseContext.hpp"
#include "SpectrumView.hpp"

#include <algorithm>
#include <chrono>
#include <utility>

namespace dsl {
namespace {
constexpr wchar_t kClassName[] = L"DynSysLabSpectrumPanel";
constexpr UINT_PTR kPollTimer = 1, kExtractTimer = 2;
constexpr int kExtractId = 80, kControlId = 81, kEstimationId = 82;

std::shared_ptr<Payload> build(const std::filesystem::path& source, const KromWorkspaceOptions& options, bool still) {
    auto payload = std::make_shared<Payload>(buildSpectrumPayload(source, options));
    if (still) {   // one plain plot
        payload->layout.clear();
        payload->figures.resize(1);
        payload->figures.front().interaction = "none";
    }
    return payload;
}
}

bool SpectrumPanel::create(HWND parent, const theme::Fonts& fonts) {
    const auto instance = GetModuleHandleW(nullptr);
    WNDCLASSEXW type{sizeof(type)};
    type.lpfnWndProc = procedure;
    type.hInstance = instance;
    type.hCursor = LoadCursorW(nullptr, IDC_ARROW);
    type.lpszClassName = kClassName;
    if (!RegisterClassExW(&type) && GetLastError() != ERROR_CLASS_ALREADY_EXISTS) return false;
    if (!PlotCanvas::registerClass(instance)) return false;
    window_ = CreateWindowExW(WS_EX_CONTROLPARENT, kClassName, L"Koopman spectrum", WS_CHILD | WS_CLIPCHILDREN | WS_CLIPSIBLINGS,
                              0, 0, 0, 0, parent, nullptr, instance, this);
    if (!window_ || !canvas_.create(window_, fonts) || !toolbar_.create(window_, canvas_, fonts)) return false;
    return true;
}

void SpectrumPanel::setActions(SpectrumActions actions) {
    actions_ = std::move(actions);
    if (!actions_.extracted || extract_) return;
    extract_ = toolbar_.addAction(kExtractId, L"Extract K-ROM");
    control_ = toolbar_.addAction(kControlId, L"Use in control");
    estimation_ = toolbar_.addAction(kEstimationId, L"Use in estimation");
    updateActions();
}

void SpectrumPanel::updateActions() {
    if (!extract_) return;
    const auto* payload = canvas_.payloadIdentity();
    const bool chosen = payload && !payload->selectedModes.empty() && !source_.empty() && !extraction_.valid();
    EnableWindow(extract_, chosen);
    EnableWindow(control_, chosen || (!last_.krom.empty() && last_.use != SpectrumUse::estimation && !extraction_.valid()));
    EnableWindow(estimation_, chosen || (!last_.krom.empty() && last_.use == SpectrumUse::estimation && !extraction_.valid()));
}

void SpectrumPanel::extract(SpectrumUse use) {
    const auto* payload = canvas_.payloadIdentity();
    if (extraction_.valid() || !payload || !actions_.extracted) return;
    const bool estimation = use == SpectrumUse::estimation;
    if (payload->selectedModes.empty()) {
        if (use != SpectrumUse::keep && !last_.krom.empty() && (last_.use == SpectrumUse::estimation) == estimation) actions_.extracted(last_.krom, use);
        return;
    }
    Payload chosen;
    chosen.source = payload->source;
    chosen.selectedModes = payload->selectedModes;
    chosen.spectralChoices = payload->spectralChoices;
    std::string wanted;
    try { wanted = key_ + json::dump(kromExtractJob(chosen)) + (estimation ? "\nestimation" : ""); }
    catch (const std::exception& error) { MessageBoxW(window_, wide(error.what()).c_str(), L"Extract K-ROM", MB_OK | MB_ICONINFORMATION); return; }
    if (wanted == last_.job && std::filesystem::exists(last_.krom)) { if (use != SpectrumUse::keep) actions_.extracted(last_.krom, use); return; }
    extraction_ = std::async(std::launch::async, [chosen = std::move(chosen), wanted, use, estimation, key = key_, kept = kept_[key_], keep = keep_, archives = actions_.archives]() mutable {
        Extracted out{key, wanted, {}, kept, {}, use};
        try {
            if (keep) {
                if (!std::filesystem::exists(out.kept)) out.kept = keep(archives);
                const auto lasting = out.kept.u8string();
                for (auto& choice : chosen.spectralChoices) if (choice.source == chosen.source) choice.source = lasting;
                chosen.source = lasting;
            }
            const auto result = callWorkflowJob(kromExtractJob(chosen), archives);
            const auto& written = result.at("archives").array();
            if (written.empty()) throw std::runtime_error("The extraction wrote no archive");
            out.krom = std::filesystem::u8path(written.front().string());
            if (estimation)   // the echo and the state, fitted to the eigenpairs, for the estimator to measure and decode
                if (const auto readouts = kromEstimatorReadoutJob(out.krom); !readouts.isNull()) {
                    const auto fitted = callWorkflowJob(readouts, archives).at("archives").array();
                    if (fitted.empty()) throw std::runtime_error("Fitting the estimator's readouts wrote no archive");
                    out.krom = std::filesystem::u8path(fitted.front().string());
                }
        } catch (const std::exception& error) { out.error = wide(error.what()); }
        return out;
    });
    SetWindowTextW(use == SpectrumUse::control ? control_ : estimation ? estimation_ : extract_, L"Extracting\x2026");
    updateActions();
    SetTimer(window_, kExtractTimer, 40, nullptr);
}

void SpectrumPanel::finishExtraction() {
    if (!extraction_.valid() || extraction_.wait_for(std::chrono::seconds(0)) != std::future_status::ready) return;
    KillTimer(window_, kExtractTimer);
    auto result = extraction_.get();
    SetWindowTextW(extract_, L"Extract K-ROM");
    SetWindowTextW(control_, L"Use in control");
    SetWindowTextW(estimation_, L"Use in estimation");
    if (!result.kept.empty()) kept_[result.key] = result.kept;
    if (result.error.empty() && result.key == key_) last_ = result;
    updateActions();
    if (!result.error.empty()) MessageBoxW(window_, result.error.c_str(), L"Extract K-ROM", MB_OK | MB_ICONINFORMATION);
    else actions_.extracted(result.krom, result.use);
}

void SpectrumPanel::show(const std::string& key, std::function<std::filesystem::path()> source, Keep keep) {
    if (key == key_) return;
    key_ = key;
    keep_ = std::move(keep);
    last_ = {};
    source_.clear();
    canvas_.setMessage(L"Koopman spectrum", L"Computing the known eigenfunctions with the current parameters\x2026");
    toolbar_.updateCoordinates();
    layout();
    start([key, source = std::move(source), still = still_] {
        Result result{key, {}, {}, {}};
        try {
            KromWorkspaceOptions options;
            options.eigenpairs = true;
            result.source = source();
            result.payload = build(result.source, options, still);
        } catch (const std::exception& error) { result.error = error.what(); }
        return result;
    });
}

void SpectrumPanel::start(std::function<Result()> work) {
    if (task_.valid()) { next_ = std::move(work); return; }
    task_ = std::async(std::launch::async, std::move(work));
    SetTimer(window_, kPollTimer, 40, nullptr);
}

void SpectrumPanel::poll() {
    if (!task_.valid() || task_.wait_for(std::chrono::seconds(0)) != std::future_status::ready) return;
    KillTimer(window_, kPollTimer);
    const auto result = task_.get();
    const bool superseded = bool(next_);
    if (superseded) start(std::exchange(next_, {}));
    if (result.key != key_) return;
    if (!result.source.empty()) source_ = result.source;
    if (superseded) return;
    if (!result.payload) canvas_.setMessage(L"No spectrum to show", wide(result.error));
    else {
        const auto previous = canvas_.captureState();
        canvas_.setPayload(result.payload);
        if (previous.payload) {   // the same spectrum with other settings: its zoom and the scroll position stay
            auto state = canvas_.captureState();
            state.scrollY = previous.scrollY;
            if (const auto kept = previous.axisLimits.find(0); kept != previous.axisLimits.end()) state.axisLimits[0] = kept->second;
            canvas_.restoreState(std::move(state));
        }
    }
    updateActions();
    toolbar_.updateCoordinates();
    layout();
}

void SpectrumPanel::layout() {
    RECT area{};
    GetClientRect(window_, &area);
    const int gap = theme::metrics(window_).compactGap;
    const int tools = canvas_.hasPayload() && !still_ ? toolbar_.preferredHeight(area.right) : 0;
    const int plots = std::max(0, int(area.bottom) - (tools ? tools + gap : 0));
    MoveWindow(canvas_.handle(), 0, 0, area.right, plots, TRUE);
    ShowWindow(toolbar_.handle(), tools ? SW_SHOWNA : SW_HIDE);
    MoveWindow(toolbar_.handle(), 0, plots + gap, area.right, tools, TRUE);
}

LRESULT SpectrumPanel::message(UINT messageValue, WPARAM wparam, LPARAM lparam) {
    switch (messageValue) {
    case WM_SIZE: if (canvas_.handle() && toolbar_.handle()) layout(); return 0;
    case WM_TIMER:
        if (wparam == kPollTimer) { poll(); return 0; }
        if (wparam == kExtractTimer) { finishExtraction(); return 0; }
        break;
    case WM_COMMAND:
        if (LOWORD(wparam) == kExtractId || LOWORD(wparam) == kControlId || LOWORD(wparam) == kEstimationId) {
            extract(LOWORD(wparam) == kControlId ? SpectrumUse::control : LOWORD(wparam) == kEstimationId ? SpectrumUse::estimation : SpectrumUse::keep);
            return 0;
        }
        break;
    case WM_ERASEBKGND: {
        RECT area{};
        GetClientRect(window_, &area);
        const auto brush = CreateSolidBrush(theme::background);
        FillRect(reinterpret_cast<HDC>(wparam), &area, brush);
        DeleteObject(brush);
        return 1;
    }
    case kPlotSettingsChangedMessage: {
        const auto state = canvas_.captureState();
        if (!state.payload || source_.empty() || (!still_ && state.payload->layout != "eigenpairs")) return 0;
        auto shown = *state.payload;
        shown.layout = "eigenpairs";
        start([key = key_, source = source_, options = workspaceOptions(shown), still = still_] {
            Result result{key, {}, source, {}};
            try { result.payload = build(source, options, still); }
            catch (const std::exception& error) { result.error = error.what(); }
            return result;
        });
        return 0;
    }
    default: break;
    }
    return DefWindowProcW(window_, messageValue, wparam, lparam);
}

LRESULT CALLBACK SpectrumPanel::procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    auto* self = reinterpret_cast<SpectrumPanel*>(GetWindowLongPtrW(window, GWLP_USERDATA));
    if (message == WM_NCCREATE) {
        self = static_cast<SpectrumPanel*>(reinterpret_cast<CREATESTRUCTW*>(lparam)->lpCreateParams);
        self->window_ = window;
        SetWindowLongPtrW(window, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(self));
    }
    if (message == WM_NCDESTROY) SetWindowLongPtrW(window, GWLP_USERDATA, 0);
    return self ? self->message(message, wparam, lparam) : DefWindowProcW(window, message, wparam, lparam);
}

}  // namespace dsl
