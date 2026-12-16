#include "dynsyslab_compute/SolverExecutionPane.hpp"

#include "SettingsMerge.hpp"
#include "dynsyslab_compute/InlineSettings.hpp"
#include "dynsyslab_compute/PanelCommon.hpp"
#include "dynsyslab_viewer/Json.hpp"

#include <dynsyslab/core/Text.hpp>

#include <algorithm>
#include <utility>

namespace dsl::compute {
namespace {

void selectText(HWND combo, const std::string& value) {
    const auto wanted = dynsyslab::core::wide(value);
    LRESULT index = SendMessageW(combo, CB_FINDSTRINGEXACT,
        static_cast<WPARAM>(-1), reinterpret_cast<LPARAM>(wanted.c_str()));
    if (index == CB_ERR) {
        SendMessageW(combo, CB_ADDSTRING, 0,
            reinterpret_cast<LPARAM>(wanted.c_str()));
        index = SendMessageW(combo, CB_FINDSTRINGEXACT,
            static_cast<WPARAM>(-1), reinterpret_cast<LPARAM>(wanted.c_str()));
    }
    if (index != CB_ERR) SendMessageW(combo, CB_SETCURSEL, index, 0);
}

void setValue(HWND window, const dsl::json::Value& value,
              const char* fallback) {
    const std::string rendered = value.isNull()
        ? fallback : dsl::json::dump(value);
    SetWindowTextW(window, dynsyslab::core::wide(rendered).c_str());
}

}  // namespace

bool SolverExecutionPane::create(HWND parent, const dsl::theme::Fonts& fonts, Time time) {
    parent_ = parent;
    time_ = time;
    strip_ = makeInlineSettings(parent, fonts);
    if (!strip_) return false;
    setTitlesBeside(strip_);
    method_ = makeCombo(parent, 0, fonts.body);
    backend_ = makeCombo(parent, 0, fonts.body);
    internalStep_ = makeInlineValue(parent, 0, L"0", fonts.body);
    relativeTolerance_ = makeInlineValue(parent, 0, L"1e-8", fonts.body);
    absoluteTolerance_ = makeInlineValue(parent, 0, L"1e-10", fonts.body);
    maximumStep_ = makeInlineValue(parent, 0, L"0", fonts.body);
    maximumInternalSteps_ = makeInlineValue(parent, 0, L"10000000", fonts.body);
    for (const HWND held : {method_, backend_, internalStep_, relativeTolerance_, absoluteTolerance_, maximumStep_, maximumInternalSteps_,
                            time_.start, time_.stop, time_.step})
        ShowWindow(held, SW_HIDE);   // the strip shows their values
    nameTime(false);
    setComboItems(method_, {"automatic", "RK45", "BDF", "RK4", "Euler",
                            "method_of_steps", "metropolis",
                            "RK23", "DOP853", "Radau", "Adams", "LSODA"});
    setComboItems(backend_, {"auto", "native"});
    resetForFamily("ode");
    return true;
}

void SolverExecutionPane::nameTime(bool dimensionless) {
    const auto item = [](const wchar_t* label, HWND source, const wchar_t* zero = nullptr) {
        InlineSetting out;
        out.label = label; out.source = source;
        if (zero) { out.blank = zero; out.zeroIsBlank = true; }
        return out;
    };
    const auto symbol = [&](const wchar_t* label, HWND source) { auto out = item(label, source); out.math = true; return out; };
    setInlineSettings(strip_, {
        {L"Time", {symbol(dimensionless ? L"\\tau_{0}" : L"t_{0}", time_.start), symbol(dimensionless ? L"\\tau_{f}" : L"t_{f}", time_.stop),
            symbol(dimensionless ? L"\\Delta\\tau" : L"\\Delta t", time_.step)}},
        {L"Solver", {item(L"Method", method_), item(L"Relative tolerance", relativeTolerance_), item(L"Absolute tolerance", absoluteTolerance_),
            item(L"Step", internalStep_, L"automatic"), item(L"Largest step", maximumStep_, L"no limit"), item(L"Most steps", maximumInternalSteps_),
            item(L"Backend", backend_)}}});
}

void SolverExecutionPane::show(bool visible, bool enabled) {
    ShowWindow(strip_, visible ? SW_SHOW : SW_HIDE);
    EnableWindow(strip_, enabled ? TRUE : FALSE);
}

int SolverExecutionPane::height(int width) const {
    return inlineSettingsHeight(strip_, width);
}

void SolverExecutionPane::layout(int x, int y, int width, int height) {
    MoveWindow(strip_, x, y, width, std::max(1, height), TRUE);
}

void SolverExecutionPane::resetForFamily(const std::string& family) {
    const std::string method = family == "pde" ? "RK4"
        : family == "dde" ? "method_of_steps"
        : family == "lattice" ? "metropolis" : "automatic";
    baseSettings_ = "{}";
    selectText(method_, method); selectText(backend_, "auto");
    SetWindowTextW(internalStep_, family == "pde" ? L"0.01"
        : family == "dde" ? L"0.05" : L"0");
    SetWindowTextW(relativeTolerance_, L"1e-8");
    SetWindowTextW(absoluteTolerance_, L"1e-10");
    SetWindowTextW(maximumStep_, L"0");
    SetWindowTextW(maximumInternalSteps_, L"10000000");
}

void SolverExecutionPane::load(const std::string& solverJson) {
    auto root = dsl::json::parse(jsonObject(solverJson));
    root.object().erase("control_evaluation");
    root.object().erase("control_sample_time");
    root.object().erase("parallel");
    baseSettings_ = dsl::json::dump(root);
    selectText(method_, root.at("method").string("automatic"));
    setValue(internalStep_, root.at("step_size"), "0");
    setValue(relativeTolerance_, root.at("rtol"), "1e-8");
    setValue(absoluteTolerance_, root.at("atol"), "1e-10");
    setValue(maximumStep_, root.at("max_step"), "0");
    setValue(maximumInternalSteps_, root.at("max_internal_steps"), "10000000");
    selectText(backend_, root.at("execution_backend").string("auto"));
}

std::string SolverExecutionPane::settings() const {
    std::vector<std::pair<std::string, std::string>> values{
        {"method", "\"" + jsonEscape(selectedText(method_)) + "\""},
        {"step_size", jsonObject(utf8Text(internalStep_), "0")},
        {"rtol", jsonObject(utf8Text(relativeTolerance_), "1e-8")},
        {"atol", jsonObject(utf8Text(absoluteTolerance_), "1e-10")},
        {"max_step", jsonObject(utf8Text(maximumStep_), "0")},
        {"max_internal_steps", jsonObject(utf8Text(maximumInternalSteps_), "10000000")},
        {"execution_backend", "\"" + jsonEscape(selectedText(backend_)) + "\""}};
    return mergeSettingsObject(baseSettings_, values);
}

void SolverExecutionPane::focus() {
    if (strip_) SetFocus(strip_);
}

}  // namespace dsl::compute
