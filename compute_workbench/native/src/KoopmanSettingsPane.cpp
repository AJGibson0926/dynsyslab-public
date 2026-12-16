#include "KoopmanSettingsPane.hpp"

#include "SettingsMerge.hpp"
#include "dynsyslab_compute/InlineSettings.hpp"
#include "dynsyslab_compute/PanelCommon.hpp"
#include "dynsyslab_viewer/Json.hpp"
#include "dynsyslab_viewer/Model.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

namespace dsl::compute {
namespace {
using J = dsl::json::Value;
constexpr wchar_t kClassName[] = L"DynSysLabKoopmanSettings";

enum class Entry { numbers, number, flag, text };
struct Spec {
    const char* key;        // "group.key" inside integral_action and pid_correction
    const wchar_t* label;   // words, or the LaTeX of a symbol
    Entry entry;
    const char* laws;       // which laws have it
    const wchar_t* initial;
};
struct Section { const wchar_t* title; std::vector<Spec> fields; };

const std::vector<Section>& sections() {
    static const std::vector<Section> all{
        {L"Law", {
            {"Kp", L"K_{p}", Entry::numbers, "kpid", L"10"},
            {"Ki", L"K_{i}", Entry::numbers, "kpid", L"5"},
            {"Kd", L"K_{d}", Entry::numbers, "kpid", L"0"},
            {"derivative_filter_time", L"\\tau_{d}", Entry::number, "kpid", L"0.01"},
            {"integrator_limit", L"Integrator limit", Entry::number, "kpid", L""},
            {"loop_rate", L"Loop rate or low, high", Entry::numbers, "klqr", L""},
            {"feedforward", L"Feedforward of the target", Entry::flag, "klqr kpid", L""},
            {"twist", L"Remove the K-ROM's twist", Entry::flag, "klqr kpid", L""},
            {"moving_target", L"Gain for the moving target", Entry::flag, "klqr", L""},
        }},
        {L"Integral action", {
            {"integral_action.", L"On", Entry::flag, "klqr", L""},
            {"integral_action.reconstruction", L"Readout", Entry::text, "klqr", L"state"},
            {"integral_action.components", L"Component", Entry::numbers, "klqr", L"1"},
            {"integral_action.penalty", L"Penalty", Entry::number, "klqr", L"50"},
        }},
        {L"PID correction", {
            {"pid_correction.", L"On", Entry::flag, "klqr", L""},
            {"pid_correction.reconstruction", L"Readout", Entry::text, "klqr", L"state"},
            {"pid_correction.components", L"Component", Entry::numbers, "klqr", L"1"},
            {"pid_correction.Kp", L"K_{p}", Entry::number, "klqr", L"1"},
            {"pid_correction.Ki", L"K_{i}", Entry::number, "klqr", L"0.5"},
            {"pid_correction.Kd", L"K_{d}", Entry::number, "klqr", L"0"},
            {"pid_correction.derivative_filter_time", L"\\tau_{d}", Entry::number, "klqr", L"0.01"},
        }},
        {L"K-ROM and time", {
            {"selected_modes", L"Modes used", Entry::numbers, "klqr kpid kmpc", L""},
            {"active_time_window", L"Active from, to", Entry::numbers, "klqr kpid kmpc", L""},
            {"control_map_archive", L"Input map archive", Entry::text, "klqr kpid kmpc", L""},
            {"control_map_prefix", L"Input map name", Entry::text, "klqr kpid kmpc", L""},
        }},
    };
    return all;
}

struct Field { const Spec* spec; HWND input; std::size_t section; };
struct State {
    std::string law = "klqr";
    HWND strip = nullptr;   // InlineSettings over the hidden inputs
    std::vector<Field> fields;
    bool applies(const Field& f) const { return std::string(f.spec->laws).find(law) != std::string::npos; }
};
State* stateOf(HWND window) { return reinterpret_cast<State*>(GetWindowLongPtrW(window, GWLP_USERDATA)); }

// "group" and "key" of a nested setting; an empty group for a plain one.
std::pair<std::string, std::string> path(const Spec& spec) {
    const std::string key = spec.key;
    const auto dot = key.find('.');
    return dot == std::string::npos ? std::pair{std::string{}, key} : std::pair{key.substr(0, dot), key.substr(dot + 1)};
}

bool symbol(const Spec& spec) { return std::wstring(spec.label).find(L'_') != std::wstring::npos; }

J entered(const Field& field) {
    const auto text = utf8Text(field.input);
    const auto first = text.find_first_not_of(" \t");
    if (first == std::string::npos) return J{};
    if (field.spec->entry == Entry::text) return J(text);
    auto values = J{};
    try { values = dsl::json::parse(text[first] == '[' ? text : "[" + text + "]"); } catch (const std::exception&) {}
    const bool list = std::holds_alternative<J::Array>(values.storage());
    if (!list || std::any_of(values.array().begin(), values.array().end(), [](const J& v) { return !std::isfinite(v.number(NAN)); })
        || (field.spec->entry == Entry::number && values.array().size() != 1))
        throw std::invalid_argument("Controller setting " + std::string(field.spec->key) + ": \"" + text + "\" is not "
                                    + (field.spec->entry == Entry::number ? "a number" : "a list of numbers"));
    return values.array().size() == 1 && std::string(field.spec->key) != "selected_modes" ? values.array().front() : values;
}

// The law's settings, in their sections; those of an augmentation only while it is on.
void showFields(State& state) {
    std::vector<InlineSettingGroup> groups;
    for (std::size_t s = 0; s < sections().size(); ++s) {
        InlineSettingGroup group{sections()[s].title, {}};
        HWND when = nullptr;
        for (const auto& field : state.fields) {
            if (field.section != s || !state.applies(field)) continue;
            const std::string key = field.spec->key;
            InlineSetting item;
            item.label = field.spec->label; item.math = symbol(*field.spec); item.source = field.input; item.when = when;
            item.blank = key == "selected_modes" ? L"all" : key == "active_time_window" ? L"always" : L"none";
            group.items.push_back(std::move(item));
            if (path(*field.spec).second.empty()) when = field.input;
        }
        if (!group.items.empty()) groups.push_back(std::move(group));
    }
    setInlineSettings(state.strip, std::move(groups));
}

LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    auto* state = stateOf(window);
    switch (message) {
    case WM_SIZE: if (state) MoveWindow(state->strip, 0, 0, LOWORD(lparam), HIWORD(lparam), TRUE); return 0;
    case WM_COMMAND:
        if (HIWORD(wparam) == BN_CLICKED) SendMessageW(GetParent(window), WM_COMMAND, MAKEWPARAM(GetDlgCtrlID(window), BN_CLICKED), 0);
        return 0;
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
    case WM_NCDESTROY: SetWindowLongPtrW(window, GWLP_USERDATA, 0); delete state; return 0;
    default: return DefWindowProcW(window, message, wparam, lparam);
    }
}
}  // namespace

HWND createKoopmanSettings(HWND parent, const dsl::theme::Fonts& fonts, int id) {
    WNDCLASSEXW type{sizeof(type)};
    type.lpfnWndProc = procedure;
    type.hInstance = GetModuleHandleW(nullptr);
    type.hCursor = LoadCursorW(nullptr, IDC_ARROW);
    type.lpszClassName = kClassName;
    if (!RegisterClassExW(&type) && GetLastError() != ERROR_CLASS_ALREADY_EXISTS) return nullptr;
    const auto window = CreateWindowExW(WS_EX_CONTROLPARENT, kClassName, L"Koopman controller settings", WS_CHILD | WS_CLIPCHILDREN, 0, 0, 0, 0,
                                        parent, reinterpret_cast<HMENU>(static_cast<INT_PTR>(id)), type.hInstance, nullptr);
    if (!window) return nullptr;
    auto* state = new State;
    state->strip = makeInlineSettings(window, fonts);
    setTitlesBeside(state->strip);
    for (std::size_t s = 0; s < sections().size(); ++s)
        for (const auto& spec : sections()[s].fields) {
            const auto input = spec.entry == Entry::flag ? makeCheck(window, 0, spec.label, fonts.body) : makeInlineValue(window, 0, spec.initial, fonts.mono);
            ShowWindow(input, SW_HIDE);
            state->fields.push_back({&spec, input, s});
        }
    SetWindowLongPtrW(window, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(state));
    showFields(*state);
    return window;
}

void setKoopmanLaw(HWND pane, const std::string& kind) {
    auto* state = stateOf(pane);
    if (!state || state->law == kind) return;
    state->law = kind;
    showFields(*state);
}

int koopmanSettingsHeight(HWND pane, int width) {
    const auto* state = stateOf(pane);
    return state ? inlineSettingsHeight(state->strip, width) : 0;
}

bool koopmanLawHasMemory(HWND pane) {
    const auto* state = stateOf(pane);
    return state && std::any_of(state->fields.begin(), state->fields.end(), [&](const Field& field) {
        return field.spec->entry == Entry::flag && path(*field.spec).second.empty() && state->applies(field) && checked(field.input);
    });
}

void loadKoopmanSettings(HWND pane, const std::string& settings) {
    auto* state = stateOf(pane);
    if (!state) return;
    J root;
    try { root = dsl::json::parse(jsonObject(settings)); } catch (const std::exception&) { return; }
    for (const auto& field : state->fields) {
        const auto [group, key] = path(*field.spec);
        const auto& from = group.empty() ? root : root.at(group);
        if (field.spec->entry == Entry::flag) {
            SendMessageW(field.input, BM_SETCHECK, (key.empty() ? !from.isNull() : from.at(key).boolean(false)) ? BST_CHECKED : BST_UNCHECKED, 0);
            continue;
        }
        auto value = from.at(key);
        if (key == "components" && std::holds_alternative<J::Array>(value.storage()))
            for (auto& index : value.array()) index = J(index.number() + 1);   // counted from 1 here
        std::string text;
        if (field.spec->entry == Entry::text) text = value.string();
        else if (!value.isNull()) {
            text = dsl::json::dump(value);
            if (text.size() > 1 && text.front() == '[') text = text.substr(1, text.size() - 2);
        }
        // A setting the job does not name: its starting value, but nothing where leaving it out means something.
        SetWindowTextW(field.input, text.empty() ? field.spec->initial : dsl::wide(text).c_str());
    }
}

std::string mergedKoopmanSettings(HWND pane, const std::string& settings) {
    auto* state = stateOf(pane);
    if (!state) return settings;
    std::vector<std::pair<std::string, std::string>> values;
    const auto before = dsl::json::parse(jsonObject(settings));
    const auto held = [&](const char* group) {   // settings inside a group that are not offered here stay
        const auto& value = before.at(group);
        return std::holds_alternative<J::Object>(value.storage()) ? value.object() : J::Object{};
    };
    auto integral = held("integral_action"), correction = held("pid_correction");
    bool withIntegral = false, withCorrection = false;
    for (const auto& field : state->fields) {
        const auto [group, key] = path(*field.spec);
        const bool shown = state->applies(field), flag = field.spec->entry == Entry::flag;
        const bool on = flag && checked(field.input);
        if (!group.empty()) {
            auto& target = group == "integral_action" ? integral : correction;
            auto& enabled = group == "integral_action" ? withIntegral : withCorrection;
            if (key.empty()) { enabled = shown && on; continue; }
            if (!enabled) continue;
            auto value = entered(field);
            if (key == "components") {
                if (!std::holds_alternative<J::Array>(value.storage())) value = J(J::Array{J(value.number(1))});
                for (auto& index : value.array()) index = J(index.number() - 1);
            }
            if (!value.isNull()) target[key] = std::move(value);
            continue;
        }
        if (!shown) values.push_back({key, "null"});
        else if (flag && on && std::holds_alternative<J::Object>(before.at(key).storage())) continue;   // a twist given by its formula
        else if (flag) values.push_back({key, on ? "true" : "null"});
        else values.push_back({key, dsl::json::dump(entered(field))});
    }
    values.push_back({"integral_action", withIntegral ? dsl::json::dump(J(std::move(integral))) : "null"});
    values.push_back({"pid_correction", withCorrection ? dsl::json::dump(J(std::move(correction))) : "null"});
    // Null means absent: leave such keys out, so a job reads as it did before they were offered.
    auto merged = dsl::json::parse(mergeSettingsObject(settings, values));
    if (std::holds_alternative<J::Object>(merged.storage()))
        for (const auto& [key, value] : values) if (value == "null") merged.object().erase(key);
    return dsl::json::dump(merged);
}

}  // namespace dsl::compute
