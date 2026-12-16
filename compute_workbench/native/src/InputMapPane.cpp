#include "InputMapPane.hpp"

#include "dynsyslab_compute/InlineSettings.hpp"
#include "dynsyslab_compute/PanelCommon.hpp"
#include "dynsyslab_viewer/Model.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/workflow/InputMapDatasets.hpp>
#include <dynsyslab/workflow/Postprocess.hpp>

#include <commctrl.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <stdexcept>
#include <utility>
#include <variant>

namespace dsl::compute {
namespace {
using J = dsl::json::Value;
constexpr wchar_t kClassName[] = L"DynSysLabInputMap";
constexpr int kExtract = 5270, kTimer = 1;

std::wstring number(double value) {
    wchar_t out[40];
    std::swprintf(out, 40, L"%.4g", value);
    return out;
}
std::wstring inputName(const J& run) {
    const auto law = run.at("controller").string();
    if (law == "random_pulse") return L"Random pulses";
    if (law == "waveform") return L"Waveform";
    if (law.empty()) return L"Recorded input";
    auto name = dsl::wide(law);
    std::transform(name.begin(), name.end(), name.begin(), ::towupper);
    return run.at("feedback").boolean(true) ? name + L" feedback" : name;
}
HWND makeList(HWND parent, HFONT font, bool ticks, std::initializer_list<const wchar_t*> columns) {
    const HWND list = CreateWindowExW(0, WC_LISTVIEWW, L"Controlled runs", WS_CHILD | WS_VISIBLE | WS_BORDER | WS_TABSTOP
        | LVS_REPORT | LVS_SHOWSELALWAYS | LVS_NOSORTHEADER, 0, 0, 0, 0, parent, nullptr, GetModuleHandleW(nullptr), nullptr);
    if (!list) return nullptr;
    SendMessageW(list, WM_SETFONT, reinterpret_cast<WPARAM>(font), TRUE);
    ListView_SetExtendedListViewStyle(list, LVS_EX_FULLROWSELECT | LVS_EX_DOUBLEBUFFER | LVS_EX_INFOTIP | (ticks ? LVS_EX_CHECKBOXES : 0));
    ListView_SetBkColor(list, dsl::theme::panelRaised);
    ListView_SetTextBkColor(list, dsl::theme::panelRaised);
    ListView_SetTextColor(list, ticks ? dsl::theme::text : dsl::theme::muted);
    int at = 0;
    for (const auto* title : columns) {
        LVCOLUMNW column{};
        column.mask = LVCF_TEXT | LVCF_WIDTH; column.pszText = const_cast<wchar_t*>(title); column.cx = 100;
        ListView_InsertColumn(list, at++, &column);
    }
    return list;
}
void addRow(HWND list, int row, const std::vector<std::wstring>& cells) {
    for (std::size_t k = 0; k < cells.size(); ++k) {
        LVITEMW item{};
        item.mask = LVIF_TEXT; item.iItem = row; item.iSubItem = int(k); item.pszText = const_cast<wchar_t*>(cells[k].c_str());
        if (k == 0) SendMessageW(list, LVM_INSERTITEMW, 0, reinterpret_cast<LPARAM>(&item));
        else SendMessageW(list, LVM_SETITEMW, 0, reinterpret_cast<LPARAM>(&item));
    }
}
void widths(HWND list, int width, std::initializer_list<int> shares) {
    int at = 0;
    for (const int share : shares) ListView_SetColumnWidth(list, at++, width * share / 100);
}
InlineSetting setting(const wchar_t* label, HWND source, const wchar_t* blank = L"") {
    InlineSetting out;
    out.label = label; out.source = source; out.blank = blank;
    return out;
}
std::wstring math(std::complex<double> z) {   // as a factor: parentheses only where it has both parts
    const auto one = [](double v) {
        auto text = number(v);
        const auto e = text.find(L'e');
        return e == std::wstring::npos ? text : text.substr(0, e) + L"\\times 10^{" + std::to_wstring(std::stoi(text.substr(e + 1))) + L"}";
    };
    const double size = std::abs(z);
    if (std::abs(z.imag()) <= 1e-10 * size) return one(z.real());
    if (std::abs(z.real()) <= 1e-10 * size) return one(z.imag()) + L"\\,i";
    return L"(" + one(z.real()) + (z.imag() < 0 ? L"-" : L"+") + one(std::abs(z.imag())) + L"\\,i)";
}
// The K-ROM's stored maps for one input, a row for each eigenfunction: b_j, or b_j(psi) = c_j + sum_k C_jk psi_k.
std::vector<InlineSetting> written(const dynsyslab::core::KoopmanModel& model) {
    namespace c = dynsyslab::core;
    constexpr std::size_t kRows = 6, kTerms = 5;
    std::vector<InlineSetting> out;
    const auto id = [&](std::size_t j) { return std::to_wstring(model.spectrum().modeId(j)); };
    for (const auto& [name, map] : model.controlMaps()) {
        const auto add = [&](std::size_t j, const wchar_t* of, std::wstring value) {
            InlineSetting row;
            row.label = L"b_{" + id(j) + L"}" + of; row.value = std::move(value); row.math = true;
            out.push_back(std::move(row));
        };
        if (const auto* constant = std::get_if<c::ConstantControlMap>(&map)) {
            if (constant->inputs != 1 || constant->matrix.size() != constant->modes) continue;
            for (std::size_t j = 0; j < std::min(constant->modes, kRows); ++j) add(j, L"", math(constant->matrix[j]));
        } else if (const auto* bilinear = std::get_if<c::BilinearControlMap>(&map)) {
            const auto m = bilinear->modes;
            if (bilinear->inputs != 1 || bilinear->offsets.size() != m) continue;
            for (std::size_t j = 0; j < std::min(m, kRows); ++j) {
                std::wstring value = math(bilinear->offsets[j]);
                std::size_t terms = 0;
                const auto take = [&](const std::vector<std::complex<double>>& of, const wchar_t* left, const wchar_t* right) {
                    if (of.size() != m * m) return;
                    for (std::size_t k = 0; k < m; ++k)
                        if (of[j * m + k] != std::complex<double>{} && ++terms <= kTerms) value += L" + " + math(of[j * m + k]) + left + id(k) + right;
                };
                take(bilinear->operators, L"\\,\\psi_{", L"}"); take(bilinear->conjugateOperators, L"\\,\\overline{\\psi}_{", L"}");
                if (terms > kTerms) value += L" + \\cdots";
                add(j, L"(\\psi)", std::move(value));
            }
        }
    }
    return out;
}
}  // namespace

InputMapPane::~InputMapPane() {
    if (window_) { KillTimer(window_, kTimer); SetWindowLongPtrW(window_, GWLP_USERDATA, 0); }
}

bool InputMapPane::create(HWND parent, const dsl::theme::Fonts& fonts) {
    WNDCLASSEXW type{sizeof(type)};
    type.lpfnWndProc = procedure;
    type.hInstance = GetModuleHandleW(nullptr);
    type.hCursor = LoadCursorW(nullptr, IDC_ARROW);
    type.lpszClassName = kClassName;
    if (!RegisterClassExW(&type) && GetLastError() != ERROR_CLASS_ALREADY_EXISTS) return false;
    window_ = CreateWindowExW(WS_EX_CONTROLPARENT, kClassName, L"Input map from controlled runs", WS_CHILD | WS_CLIPCHILDREN, 0, 0, 0, 0,
                              parent, nullptr, type.hInstance, nullptr);
    if (!window_) return false;
    settings_ = makeInlineSettings(window_, fonts);
    form_ = makeCombo(window_, 0, fonts.body);
    setComboItems(form_, {"constant", "bilinear"});
    from_ = makeInlineValue(window_, 0, L"", fonts.mono);
    within_ = makeInlineValue(window_, 0, L"", fonts.mono);
    for (const HWND hidden : {form_, from_, within_}) ShowWindow(hidden, SW_HIDE);
    showSettings({});
    heading_ = makeLabel(window_, L"Controlled runs of the same system with the same parameters", fonts.heading);
    runs_ = makeList(window_, fonts.body, true, {L"Run", L"Input", L"Time step", L"Length", L"Samples"});
    button_ = makeButton(window_, kExtract, L"Extract the input map", fonts.body);
    status_ = makeLabel(window_, L"", fonts.body);
    leftOut_ = makeLabel(window_, L"Left out", fonts.heading);
    others_ = makeList(window_, fonts.body, false, {L"Run", L"Why"});
    if (!settings_ || !runs_ || !button_ || !others_) return false;
    SetWindowLongPtrW(window_, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(this));
    SetTimer(window_, kTimer, 100, nullptr);
    say(L"");
    return true;
}

void InputMapPane::showSettings(std::vector<InlineSetting> maps) {
    std::vector<InlineSettingGroup> groups{{L"", {setting(L"Form of the map", form_), setting(L"Use each run from time", from_, L"its start"),
        setting(L"Use states within", within_, L"any range")}}};
    if (!maps.empty()) groups.push_back({L"Input map of this K-ROM", std::move(maps)});
    setInlineSettings(settings_, std::move(groups));
}

std::wstring InputMapPane::status() const { return windowText(status_); }
void InputMapPane::say(const std::wstring& text) {
    if (windowText(status_) != text) SetWindowTextW(status_, text.c_str());
    EnableWindow(button_, !busy() && !usable_.empty());
    InvalidateRect(status_, nullptr, TRUE);
}

void InputMapPane::show(const std::string& krom) {
    krom_ = krom;
    if (krom.empty()) {
        listed_.clear(); usable_.clear(); showSettings({});
        ListView_DeleteAllItems(runs_); ListView_DeleteAllItems(others_);
        say(L"Choose the K-ROM of this controller first, in the Controller tab.");
        return;
    }
    if (listed_ == krom || listing_.valid() || fitting_.valid()) return;   // poll() reads a K-ROM chosen meanwhile
    reading_ = krom;
    listing_ = std::async(std::launch::async, [krom, root = actions_.read] {
        const auto path = std::filesystem::u8path(krom);
        // The workflow's and the Viewer's JSON are different types with one text.
        const auto model = dynsyslab::core::loadKoopmanModel(path);
        return Listing{dsl::json::parse(dynsyslab::core::json::dump(dynsyslab::workflow::inputMapDatasets(model, path, root))), written(model)};
    });
    say(L"Looking for controlled runs of this system…");
}

void InputMapPane::list(const Listing& listing) {
    const auto& found = listing.runs;
    showSettings(listing.maps);
    usable_ = found.at("datasets").array();
    SendMessageW(runs_, WM_SETREDRAW, FALSE, 0); SendMessageW(others_, WM_SETREDRAW, FALSE, 0);
    ListView_DeleteAllItems(runs_); ListView_DeleteAllItems(others_);
    int row = 0;
    for (const auto& run : usable_) {
        const auto shown = [&](const char* key) { const double v = run.at(key).number(NAN); return std::isfinite(v) ? number(v) : std::wstring(L"not recorded"); };
        const auto samples = run.at("samples").number(NAN);
        addRow(runs_, row++, {dsl::wide(run.at("label").string()), inputName(run), shown("step"), shown("duration"),
            std::isfinite(samples) ? std::to_wstring(static_cast<long long>(samples)) : L""});
    }
    if (row > 0) ListView_SetCheckState(runs_, 0, TRUE);   // the newest with a prescribed input, where there is one
    row = 0;
    for (const auto& run : found.at("excluded").array()) {
        std::string why;
        for (const auto& reason : run.at("reasons").array()) why += (why.empty() ? "" : "; ") + reason.string();
        addRow(others_, row++, {dsl::wide(run.at("label").string()), dsl::wide(why)});
    }
    SendMessageW(runs_, WM_SETREDRAW, TRUE, 0); SendMessageW(others_, WM_SETREDRAW, TRUE, 0);
    std::wstring text = L"Left out";
    const auto more = [&](const char* key, const wchar_t* what) {
        if (const auto count = static_cast<long long>(found.at(key).number(0)); count > 0) text += L"  •  " + std::to_wstring(count) + what;
    };
    more("other_systems", L" of other systems"); more("on_other_storage", L" on other storage");
    SetWindowTextW(leftOut_, text.c_str());
    if (fitted_.first == krom_) say(fitted_.second);
    else if (usable_.empty()) say(dsl::wide(found.at("message").string()));
    else say(usable_.front().at("feedback").boolean(false)
        ? L"These runs are all under feedback, where the input follows the state. A run with random pulses determines the map better."
        : L"Tick the runs to fit together. Random pulses and waveforms determine the map best.");
    layout();
}

void InputMapPane::extract() {
    if (busy() || usable_.empty() || krom_.empty() || !actions_.fitted) return;
    J::Array sources;
    double step = NAN;
    for (std::size_t k = 0; k < usable_.size(); ++k) {
        if (!ListView_GetCheckState(runs_, int(k))) continue;
        const double its = usable_[k].at("step").number(NAN);
        if (std::isfinite(step) && std::isfinite(its) && std::abs(its - step) > 1e-8 * step) {
            say(L"Tick runs with one time step: these have " + number(step) + L" and " + number(its) + L".");
            return;
        }
        if (std::isfinite(its)) step = its;
        sources.emplace_back(usable_[k].at("path").string());
    }
    if (sources.empty()) { say(L"Tick at least one run."); return; }
    const auto form = selectedText(form_);
    J::Object settings{{"krom", krom_}, {"representation", form}};
    if (const auto from = utf8Text(from_); from.find_first_not_of(" \t") != std::string::npos) {
        double value = NAN;
        try { value = dsl::json::parse(from).number(NAN); } catch (const std::exception&) {}
        if (!std::isfinite(value)) { say(L"The time to use each run from is not a number."); return; }
        settings["fit_start"] = value;
    }
    if (const auto within = utf8Text(within_); within.find_first_not_of(" \t") != std::string::npos) {
        J box;   // a range for each state: "0.5, 1.8; -8, 8"
        std::string text = "[[" + within + "]]";
        for (std::size_t at = 0; (at = text.find(';', at)) != std::string::npos; at += 3) text.replace(at, 1, "],[");
        try { box = dsl::json::parse(text); } catch (const std::exception&) {}
        const bool ranges = std::holds_alternative<J::Array>(box.storage()) && std::all_of(box.array().begin(), box.array().end(), [](const J& one) {
            return std::holds_alternative<J::Array>(one.storage()) && one.array().size() == 2
                && one.array()[0].number(NAN) < one.array()[1].number(NAN); });
        if (!ranges) { say(L"Write the states to use as a range for each state, for example  0.5, 1.8; -8, 8"); return; }
        settings["state_window"] = std::move(box);
    }
    const J job(J::Object{{"schema", "dynsyslab.compute-job/v1"}, {"kind", "postprocess"}, {"label", "Input map from controlled runs"},
        {"sources", J(std::move(sources))},
        {"methods", J(J::Array{J(J::Object{{"name", "input_map"}, {"settings", J(std::move(settings))}})})}});
    fitting_ = std::async(std::launch::async, [job = dsl::json::dump(job), root = actions_.write, form] {
        Result out;
        out.map = form;
        try {
            const auto made = dynsyslab::workflow::executePostprocess(dynsyslab::workflow::json::parse(job), root);
            if (made.archives.empty()) throw std::runtime_error("no archive was written");
            out.krom = made.archives.front();
            const auto meta = dsl::json::parse(dynsyslab::core::readNpzIndex(out.krom).metadataJson).at("input_map");
            out.map = meta.at("map_name").string(form);
            out.residual = meta.at("diagnostics").at("relative_residual").number(NAN);
        } catch (const std::exception& error) { out.error = error.what(); }
        return out;
    });
    say(L"Fitting the input map…");
}

void InputMapPane::poll() {
    using namespace std::chrono_literals;
    if (listing_.valid() && listing_.wait_for(0ms) == std::future_status::ready) {
        try {
            const auto found = listing_.get();
            listed_ = reading_;
            if (listed_ == krom_) list(found);
        } catch (const std::exception& error) {
            listed_ = reading_;
            usable_.clear(); ListView_DeleteAllItems(runs_);
            say(L"The runs could not be listed: " + dsl::wide(error.what()));
        }
        if (listed_ != krom_ && (GetWindowLongPtrW(window_, GWL_STYLE) & WS_VISIBLE)) show(krom_);
    }
    if (fitting_.valid() && fitting_.wait_for(0ms) == std::future_status::ready) {
        const auto result = fitting_.get();
        if (!result.error.empty()) { say(L"The map could not be fitted: " + dsl::wide(result.error)); return; }
        fitted_ = {result.krom.u8string(), L"Fitted: the map leaves " + number(100 * result.residual)
            + L"% of the input's effect on the eigenfunctions in these runs unexplained. The controller now uses it."};
        say(fitted_.second);
        actions_.fitted(result.krom, result.map);   // the controller's new K-ROM, which comes back through show()
    }
}

void InputMapPane::layout() {
    if (!window_ || !others_) return;
    RECT area{};
    GetClientRect(window_, &area);
    const auto px = [&](int v) { return scalePixels(window_, v); };
    const int width = area.right, gap = px(8), line = px(22), row = px(30);
    const bool more = ListView_GetItemCount(others_) > 0;
    int y = 0;
    const int strip = std::min(inlineSettingsHeight(settings_, width), std::max(1, int(area.bottom)));
    MoveWindow(settings_, 0, y, width, strip, TRUE); y += strip + gap;
    MoveWindow(heading_, 0, y, width, line, TRUE); y += line + px(2);
    const int rest = std::max(px(60), int(area.bottom) - y - row - 2 * gap);
    // As tall as its rows; the button and what it did stand right under them.
    const int held = ListView_GetItemCount(runs_);
    RECT one{0, 0, 0, px(20)};
    if (held > 0) ListView_GetItemRect(runs_, 0, &one, LVIR_BOUNDS);
    const int upper = std::min(more ? std::max(px(60), rest * 55 / 100 - line) : rest, px(34) + held * int(one.bottom - one.top));
    ShowWindow(runs_, held > 0 ? SW_SHOWNA : SW_HIDE);
    if (held > 0) { MoveWindow(runs_, 0, y, width, upper, TRUE); y += upper + gap; }
    MoveWindow(button_, 0, y, px(170), row, TRUE);
    MoveWindow(status_, px(182), y, std::max(1, width - px(182)), row + gap, TRUE); y += row + gap;
    ShowWindow(leftOut_, more ? SW_SHOWNA : SW_HIDE); ShowWindow(others_, more ? SW_SHOWNA : SW_HIDE);
    if (more) {
        MoveWindow(leftOut_, 0, y, width, line, TRUE); y += line + px(2);
        MoveWindow(others_, 0, y, width, std::max(px(30), int(area.bottom) - y), TRUE);
    }
    const int inside = std::max(1, width - GetSystemMetrics(SM_CXVSCROLL) - px(4));
    widths(runs_, inside, {46, 20, 12, 10, 12});
    widths(others_, inside, {40, 60});
}

LRESULT CALLBACK InputMapPane::procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    auto* self = reinterpret_cast<InputMapPane*>(GetWindowLongPtrW(window, GWLP_USERDATA));
    switch (message) {
    case WM_SIZE: if (self) self->layout(); return 0;
    case WM_TIMER: if (self) self->poll(); return 0;
    case WM_COMMAND: if (self && LOWORD(wparam) == kExtract && HIWORD(wparam) == BN_CLICKED) self->extract(); return 0;
    case WM_ERASEBKGND: {
        RECT area{};
        GetClientRect(window, &area);
        const auto brush = CreateSolidBrush(dsl::theme::background);
        FillRect(reinterpret_cast<HDC>(wparam), &area, brush);
        DeleteObject(brush);
        return 1;
    }
    case WM_CTLCOLORSTATIC: case WM_CTLCOLORBTN:
        SetTextColor(reinterpret_cast<HDC>(wparam), dsl::theme::text);
        SetBkColor(reinterpret_cast<HDC>(wparam), dsl::theme::background);
        SetDCBrushColor(reinterpret_cast<HDC>(wparam), dsl::theme::background);
        return reinterpret_cast<LRESULT>(GetStockObject(DC_BRUSH));
    case WM_DRAWITEM:   // the window draws the buttons, as it does its own
        return SendMessageW(GetParent(window), message, wparam, lparam);
    default: return DefWindowProcW(window, message, wparam, lparam);
    }
}

}  // namespace dsl::compute
