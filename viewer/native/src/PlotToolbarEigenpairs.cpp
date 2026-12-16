// The controls of a spectrum plot (Payload::eigenpairView), each over the plot it changes: over the eigenvalues whether they
// are rates lambda or multipliers mu = e^{lambda dt}, the order the lattice is drawn to and All / None; over the
// eigenfunctions what is drawn of them. A choice that this K-ROM cannot give is disabled, with a tooltip that says why.
// Also the rows every plot's controls are set in (arrange).
#include "dynsyslab_viewer/PlotDragToolbar.hpp"
#include "dynsyslab_viewer/InlineValue.hpp"

#include <commctrl.h>

#include <algorithm>
#include <iterator>
#include <cmath>
#include <cwchar>
#include <string>
#include <vector>

namespace dsl {
namespace {
constexpr int kMeasureId = 40, kContinuousId = 50, kDiscreteId = 51, kDeltaId = 52, kOrderId = 53, kPseudospectrumId = 54;

LRESULT CALLBACK enterKey(HWND window, UINT message, WPARAM wparam, LPARAM lparam, UINT_PTR, DWORD_PTR) {
    if (message == WM_KEYDOWN && wparam == VK_RETURN) {
        SendMessageW(GetParent(window), WM_COMMAND, MAKEWPARAM(kDeltaId, EN_KILLFOCUS), reinterpret_cast<LPARAM>(window));
        return 0;
    }
    if (message == WM_CHAR && wparam == VK_RETURN) return 0;   // no beep
    return DefSubclassProc(window, message, wparam, lparam);
}

std::wstring shortNumber(double v) {
    wchar_t text[32];
    std::swprintf(text, 32, L"%.6g", v);
    return text;
}

// Width of a radio button that shows its whole label.
int labelWidth(HWND button, HFONT font) {
    wchar_t text[64]{};
    const int length = GetWindowTextW(button, text, 64);
    const auto dc = GetDC(button);
    const auto old = SelectObject(dc, font);
    SIZE size{};
    GetTextExtentPoint32W(dc, text, length, &size);
    SelectObject(dc, old);
    ReleaseDC(button, dc);
    return size.cx + theme::scalePixels(button, 26);
}
}  // namespace

void PlotDragToolbar::createEigenpairs() {
    const auto make = [&](const wchar_t* type, int id, const wchar_t* label, DWORD style) {
        const auto h = CreateWindowExW(0, type, label, WS_CHILD | WS_TABSTOP | style, 0, 0, 0, 0, window_,
            reinterpret_cast<HMENU>(static_cast<INT_PTR>(id)), GetModuleHandleW(nullptr), nullptr);
        theme::styleControl(h, fonts_->body);
        return h;
    };
    for (int i = 0; i < 7; ++i) measures_[i] = make(L"BUTTON", kMeasureId + i, L"", BS_AUTORADIOBUTTON | (i ? 0 : WS_GROUP));
    continuous_ = make(L"BUTTON", kContinuousId, L"Continuous λ", BS_AUTORADIOBUTTON | WS_GROUP);
    discrete_ = make(L"BUTTON", kDiscreteId, L"Discrete μ, Δt =", BS_AUTORADIOBUTTON);
    deltaT_ = make(L"EDIT", kDeltaId, L"", WS_BORDER | ES_AUTOHSCROLL | WS_GROUP);
    SetWindowSubclass(deltaT_, enterKey, 1, 0);
    pseudospectrum_ = make(L"BUTTON", kPseudospectrumId, L"Pseudospectrum", BS_AUTOCHECKBOX | WS_GROUP);
    InlineValueFormat order;
    order.accept = [](std::wstring& value) {
        wchar_t* end = nullptr;
        const auto typed = std::wcstol(value.c_str(), &end, 10);
        if (end == value.c_str() || *end || typed < 1 || typed > 64) return false;
        value = std::to_wstring(typed);
        return true;
    };
    // One line of mathematics with the number in it, so that they share a baseline; a click edits the number.
    order.tex = [](const std::wstring& value) { return L"\\mathrm{Lattice\\;order}\\;\\sum_{j} n_{j} \\leq " + value; };
    order_ = createInlineValue(window_, kOrderId, L"4", fonts_->body, std::move(order));
    // The toolbar itself owns the tips: a disabled button passes the mouse on to it.
    tips_ = CreateWindowExW(WS_EX_TOPMOST, TOOLTIPS_CLASSW, nullptr, WS_POPUP | TTS_ALWAYSTIP | TTS_NOPREFIX, 0, 0, 0, 0, window_,
                            nullptr, GetModuleHandleW(nullptr), nullptr);
}

void PlotDragToolbar::updateEigenpairs() {
    if (!deltaT_) return;
    const auto view = canvas_->splitWorkspace() ? canvas_->eigenpairView() : std::nullopt;
    for (const auto h : {continuous_, discrete_, deltaT_, pseudospectrum_}) ShowWindow(h, view ? SW_SHOWNA : SW_HIDE);
    for (std::size_t i = 0; i < 7; ++i) {
        const bool used = view && i < view->measures.size() && showsEigenfunctions();
        ShowWindow(measures_[i], used ? SW_SHOWNA : SW_HIDE);
        if (!used) continue;
        const auto& m = view->measures[i];
        SetWindowTextW(measures_[i], wide(m.label).c_str());
        EnableWindow(measures_[i], m.available);
        SendMessageW(measures_[i], BM_SETCHECK, m.id == view->measure ? BST_CHECKED : BST_UNCHECKED, 0);
    }
    ShowWindow(order_, view && view->latticeOrder ? SW_SHOWNA : SW_HIDE);
    if (!view) return;
    if (view->latticeOrder && GetParent(GetFocus()) != order_) SetWindowTextW(order_, std::to_wstring(view->latticeOrder).c_str());
    EnableWindow(pseudospectrum_, view->hasPseudospectrum);
    SendMessageW(pseudospectrum_, BM_SETCHECK, view->pseudospectrum ? BST_CHECKED : BST_UNCHECKED, 0);
    EnableWindow(continuous_, view->hasContinuous);
    EnableWindow(discrete_, view->hasDiscrete);
    EnableWindow(deltaT_, view->hasDiscrete && view->hasContinuous);
    SendMessageW(continuous_, BM_SETCHECK, view->discrete ? BST_UNCHECKED : BST_CHECKED, 0);
    SendMessageW(discrete_, BM_SETCHECK, view->discrete ? BST_CHECKED : BST_UNCHECKED, 0);
    if (GetFocus() != deltaT_) SetWindowTextW(deltaT_, view->deltaT > 0 ? shortNumber(view->deltaT).c_str() : L"");
}

bool PlotDragToolbar::showsEigenfunctions() const {
    const auto* payload = canvas_ && canvas_->splitWorkspace() ? canvas_->payloadIdentity() : nullptr;
    return payload && std::any_of(payload->figures.begin(), payload->figures.end(), [](const auto& f) { return !spectrumPanel(f); });
}

int PlotDragToolbar::arrange(int width, const std::function<void(HWND, int, int, int)>& place) const {
    if (!canvas_ || !deltaT_ || canvas_->shownSweepPlot()) return 1;
    const int gap = theme::metrics(window_).compactGap;
    const auto shown = [](HWND h) { return (GetWindowLongPtrW(h, GWL_STYLE) & WS_VISIBLE) != 0; };
    const auto widthOf = [&](HWND h) {
        if (h == deltaT_) return theme::scalePixels(window_, 74);
        if (h == order_) return theme::scalePixels(window_, 142);
        return labelWidth(h, fonts_->body);
    };
    using Group = std::vector<HWND>;
    // Groups one after another between two edges; one that does not fit in what is left of a row begins the next.
    const auto flow = [&](int left, int right, const std::vector<Group>& groups) {
        int row = 0, x = left;
        bool any = false;
        for (const auto& group : groups) {
            int total = 0;
            for (const auto h : group) if (shown(h)) total += widthOf(h) + gap;
            if (!total) continue;
            if (x > left && x + 2 * gap + total - gap > right) { ++row; x = left; }
            else if (x > left) x += 2 * gap;
            for (const auto h : group) {
                if (!shown(h)) continue;
                const int w = std::min(widthOf(h), std::max(1, right - left));
                if (x > left && x + w > right) { ++row; x = left; }
                if (place) place(h, row, x, w);
                x += w + gap;
                any = true;
            }
        }
        return any ? row + 1 : 0;
    };
    const Group scales(std::begin(scales_), std::end(scales_)), display{phaseContours_, realImaginary_, magnitudePhase_, domainColoring_};
    if (canvas_->splitWorkspace()) {
        const int pane = canvas_->spectrumPaneWidth(width), edge = theme::scalePixels(window_, 8);
        const bool functions = pane < width;
        const int right = functions ? pane - gap : width;
        // Rates and multipliers stand together where they fit; else the checkbox fills the row of the first.
        const bool wide = widthOf(continuous_) + widthOf(discrete_) + widthOf(deltaT_) + 2 * gap <= right - edge;
        const auto groups = wide ? std::vector<Group>{{continuous_, discrete_, deltaT_}, {pseudospectrum_}, {order_}, {allModes_, noModes_}, actions_}
                                 : std::vector<Group>{{continuous_}, {pseudospectrum_}, {discrete_, deltaT_}, {order_}, {allModes_, noModes_}, actions_};
        const int eigenvalues = flow(edge, right, groups);
        return std::max(eigenvalues, functions ? flow(pane + edge, width, {Group(std::begin(measures_), std::end(measures_)), display, scales}) : 0);
    }
    return flow(0, width, {{dimensionless_, dimensional_}, {first_, back_, play_, forward_, stop_},
                           Group(std::begin(fourier_), std::end(fourier_)), display, {allModes_, noModes_}, scales});
}

void PlotDragToolbar::placeTips() {
    const auto view = canvas_ && canvas_->splitWorkspace() ? canvas_->eigenpairView() : std::nullopt;
    if (!tips_ || !view) return;
    SendMessageW(tips_, TTM_SETMAXTIPWIDTH, 0, theme::scalePixels(window_, 420));
    // What each choice shows, or what it lacks.
    static const wchar_t* shows[7] = {L"The eigenfunction ψ itself", L"How fast ψ varies with the state",
        L"The input's authority over the eigenpair: dψ/dt = λψ + (∇ψ·B) u", L"The share of ∇ψ that the input reaches, 0 to 1",
        L"The rate at which the tracking error decays at high gain. Negative: no gain stabilizes the loop there",
        L"Orientation and distortion of the map from the state to ψ, -1 to 1. Zero: the map folds",
        L"Input error that an inexact eigenfunction makes in the feedforward"};
    const auto tip = [&](HWND h, UINT_PTR id, std::wstring text) {
        TOOLINFOW tool{};
        tool.cbSize = TTTOOLINFOW_V1_SIZE;
        tool.hwnd = window_;
        for (const bool own : {false, true}) {   // an enabled button takes the mouse itself
            tool.uFlags = TTF_SUBCLASS | (own ? TTF_IDISHWND : 0);
            tool.uId = own ? reinterpret_cast<UINT_PTR>(h) : id;
            GetWindowRect(h, &tool.rect);
            MapWindowPoints(HWND_DESKTOP, window_, reinterpret_cast<POINT*>(&tool.rect), 2);
            tool.lpszText = text.data();
            SendMessageW(tips_, TTM_DELTOOLW, 0, reinterpret_cast<LPARAM>(&tool));
            if (own == (IsWindowEnabled(h) != FALSE)) SendMessageW(tips_, TTM_ADDTOOLW, 0, reinterpret_cast<LPARAM>(&tool));
        }
    };
    for (std::size_t i = 0; i < 7 && i < view->measures.size(); ++i)
        tip(measures_[i], i + 1, view->measures[i].available ? shows[i] : std::wstring(shows[i]) + L". Not available: " + wide(view->measures[i].reason));
    tip(order_, 22, L"Every sum of at most this many eigenvalues is an eigenvalue of a product of the eigenfunctions. Click to change");
    tip(pseudospectrum_, 23, wide(view->pseudospectrumNote));
    tip(discrete_, 20, L"Multipliers μ = exp(λ Δt)");
    tip(continuous_, 21, view->hasContinuous ? L"Rates λ" : L"Not available: this spectrum has multipliers only");
}

HWND PlotDragToolbar::addAction(int id, const wchar_t* label) {
    const auto button = CreateWindowExW(0, L"BUTTON", label, WS_CHILD | WS_VISIBLE | WS_TABSTOP | WS_GROUP | BS_PUSHBUTTON, 0, 0, 0, 0, window_,
                                        reinterpret_cast<HMENU>(static_cast<INT_PTR>(id)), GetModuleHandleW(nullptr), nullptr);
    theme::styleControl(button, fonts_->body);
    actions_.push_back(button);
    return button;
}

bool PlotDragToolbar::eigenpairCommand(int id, int code) {
    if (code == BN_CLICKED && std::any_of(actions_.begin(), actions_.end(), [&](HWND h) { return GetDlgCtrlID(h) == id; })) {
        SendMessageW(GetParent(window_), WM_COMMAND, MAKEWPARAM(id, code), 0);
        return true;
    }
    const auto view = canvas_ ? canvas_->eigenpairView() : std::nullopt;
    if (!view) return false;
    const auto typed = [&] {
        wchar_t text[64]{};
        GetWindowTextW(deltaT_, text, 64);
        wchar_t* end = nullptr;
        const double value = std::wcstod(text, &end);
        return end != text && std::isfinite(value) && value > 0 ? value : view->deltaT;
    };
    if (code == BN_CLICKED && id >= kMeasureId && id < kMeasureId + 7) {
        if (const auto i = std::size_t(id - kMeasureId); i < view->measures.size()) canvas_->setEigenpairMeasure(view->measures[i].id);
    } else if (code == BN_CLICKED && (id == kContinuousId || id == kDiscreteId)) canvas_->setEigenvaluePlane(id == kDiscreteId, typed());
    else if (code == BN_CLICKED && id == kPseudospectrumId) canvas_->showPseudospectrum(SendMessageW(pseudospectrum_, BM_GETCHECK, 0, 0) == BST_CHECKED);
    else if (code == EN_KILLFOCUS && id == kDeltaId) {
        if (view->discrete && shortNumber(view->deltaT) != shortNumber(typed())) canvas_->setEigenvaluePlane(true, typed());
        return true;
    } else if (code == EN_CHANGE && id == kOrderId) {
        wchar_t text[16]{};
        GetWindowTextW(order_, text, 16);
        canvas_->setLatticeOrder(std::size_t(std::wcstol(text, nullptr, 10)));
        return true;
    } else return false;
    updateCoordinates();
    return true;
}

}  // namespace dsl
