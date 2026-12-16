#include "TargetEditor.hpp"

#include "dynsyslab_compute/PanelCommon.hpp"

#include <dynsyslab/core/AnalyticExpression.hpp>

#include <algorithm>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <tuple>

namespace dsl::compute {
namespace {
using J = dsl::json::Value;
constexpr int kBoardId = 5604, kValueId = 5600, kChoiceId = 5601, kAddId = 5602, kRemoveId = 5603;   // a value or a choice of the editor changed
constexpr const char *kFixed = "fixed point", *kSines = "sine waves", *kFormula = "formula in t", *kTrajectory = "archived trajectory",
    *kNamed = "named target";
constexpr const char *kStates = "states", *kObservables = "observables of the states", *kLifted = "lifted coordinates";
constexpr const char *kFromRun = "the run's start", *kFromCentre = "its centre", *kFromState = "a state";
constexpr double kTurn = 6.283185307179586476925286766559;

void visible(HWND window, bool show) {
    if (((GetWindowLongPtrW(window, GWL_STYLE) & WS_VISIBLE) != 0) != show) ShowWindow(window, show ? SW_SHOW : SW_HIDE);
}
std::string shortest(double v) {   // 0.05, not its 17 digits
    char out[40];
    return std::string(out, std::to_chars(out, out + sizeof out, v).ptr);
}
void enter(HWND field, double v) { SetWindowTextW(field, dsl::wide(shortest(v)).c_str()); }
void choose(HWND combo, const std::string& text) {
    const auto at = SendMessageW(combo, CB_FINDSTRINGEXACT, WPARAM(-1), reinterpret_cast<LPARAM>(dsl::wide(text).c_str()));
    SendMessageW(combo, CB_SETCURSEL, at == CB_ERR ? 0 : WPARAM(at), 0);
}
// "0.5", or a constant formula such as "2*pi/3".
double value(HWND field, const std::string& name) {
    const auto text = utf8Text(field);
    double v = 0;
    const auto first = text.find_first_not_of(" +");
    if (first == std::string::npos) throw std::invalid_argument("Target: enter a value for " + name);
    const auto end = text.find_last_not_of(' ') + 1;
    const auto read = std::from_chars(text.data() + first, text.data() + end, v);
    if (read.ec != std::errc{} || read.ptr != text.data() + end) {
        const double none = 0;
        try { v = dynsyslab::core::AnalyticExpression::parse(text, {"t"}, {{"pi", kTurn / 2}}).evaluate(&none); }
        catch (const std::exception&) { v = NAN; }
    }
    if (!std::isfinite(v)) throw std::invalid_argument("Target: " + name + " = " + text + " is not a number");
    return v;
}
InlineSetting item(const std::wstring& label, HWND source, bool math = false, const wchar_t* blank = L"") {
    InlineSetting out;
    out.label = label; out.math = math; out.source = source; out.blank = blank;
    return out;
}
InlineSetting fact(std::wstring label, std::wstring text, bool math) {
    InlineSetting out;
    out.label = std::move(label); out.value = std::move(text); out.math = math;
    return out;
}
std::vector<double> list(const J& value) {
    std::vector<double> out;
    if (std::holds_alternative<double>(value.storage())) out.push_back(value.number());
    else for (const auto& v : value.array()) out.push_back(v.number());
    return out;
}
std::size_t choiceIndex(HWND combo) { return std::size_t(std::max<LRESULT>(0, SendMessageW(combo, CB_GETCURSEL, 0, 0))); }
}  // namespace

bool TargetEditor::create(HWND parent, const dsl::theme::Fonts& fonts, Context context) {
    parent_ = parent; fonts_ = &fonts; context_ = std::move(context);
    const auto combo = [&](const std::vector<std::string>& items) {
        const HWND out = makeCombo(parent, kChoiceId, fonts.body);
        setComboItems(out, items);
        visible(out, false);
        return out;
    };
    kind_ = combo({kFixed, kSines, kFormula, kTrajectory});
    space_ = combo({kStates, kObservables, kLifted});
    name_ = combo({});
    source_ = combo({});
    interpolation_ = combo({"linear", "pchip"});
    lifted_ = field(L"0");
    ramp_ = makeCheck(parent, kChoiceId, L"Gentle start", fonts.body);
    visible(ramp_, false);
    duration_ = field(L"10"); rampStart_ = field(L"0");
    rampShape_ = combo({"smooth", "cosine", "linear"});
    rampFrom_ = combo({kFromRun, kFromCentre, kFromState});
    placed_ = makeCheck(parent, kChoiceId, L"Moved by hand", fonts.body);
    visible(placed_, false);
    settings_ = makeInlineSettings(parent, fonts);
    facts_ = makeInlineSettings(parent, fonts);
    add_ = makeButton(parent, kAddId, L"+ sine", fonts.body);
    remove_ = makeButton(parent, kRemoveId, L"− last", fonts.body);
    board_ = dsl::createPointBoard(parent, fonts, [this](const dsl::PointSet& points) { context_.moveStarts(points); }, kBoardId, {},
        [this](const dsl::CurveMotion& motion) { move(motion); });
    if (settings_) setTitlesBeside(settings_);
    if (!settings_ || !facts_ || !board_ || !plot_.create(parent, fonts)) return false;
    show(false);
    setSystem({}, 1, {});
    return true;
}

HWND TargetEditor::field(const wchar_t* text) {
    const HWND out = makeInlineValue(parent_, kValueId, text, fonts_->mono);
    visible(out, false);
    return out;
}

void TargetEditor::setSystem(std::vector<std::string> states, std::size_t dimension, std::vector<std::string> named) {
    states_ = std::move(states); named_ = std::move(named);
    dimension_ = std::max<std::size_t>(1, dimension);
    trajectoriesListed_ = false;
    while (values_.size() < dimension_) { values_.push_back(field(L"0")); formulas_.push_back(field(L"")); from_.push_back(field(L"")); }
    std::vector<std::string> kinds{kFixed, kSines, kFormula, kTrajectory};
    if (!named_.empty()) kinds.push_back(kNamed);
    setComboItems(kind_, kinds);
    setComboItems(name_, named_);
    load(J());
}

std::string TargetEditor::kind() const { return fixed_ ? kFixed : selectedText(kind_); }
bool TargetEditor::lifted() const {
    return koopman_ && selectedText(space_) == kLifted && (kind() == kFixed || kind() == kSines);
}

void TargetEditor::setLaw(bool targeted, bool koopman, bool fixed) {
    if (targeted == targeted_ && koopman == koopman_ && fixed == fixed_) return;
    targeted_ = targeted; koopman_ = koopman; fixed_ = fixed;
    if (shown_) arrange();
    if (live()) draw();
    else if (!curve_.path.empty()) { curve_ = {}; pictureKey_.clear(); context_.drawn(); }
}

void TargetEditor::setTones(std::size_t count) {
    toneCount_ = std::clamp<std::size_t>(count, 1, 200);
    while (tones_.size() < toneCount_) tones_.push_back({field(L"0.1"), field(L"1"), field(L"0")});
}

void TargetEditor::listTrajectories() {
    if (std::exchange(trajectoriesListed_, true)) return;
    const auto chosen = choiceIndex(source_);
    const auto before = chosen ? sources_.at(chosen - 1) : std::string{};
    std::vector<std::string> labels{"choose one"};
    sources_.clear();
    for (auto& [label, source] : context_.trajectories()) { labels.push_back(std::move(label)); sources_.push_back(std::move(source)); }
    setComboItems(source_, labels);
    const auto at = std::find(sources_.begin(), sources_.end(), before);
    if (!before.empty() && at != sources_.end()) SendMessageW(source_, CB_SETCURSEL, WPARAM(at - sources_.begin() + 1), 0);
}

void TargetEditor::load(const J& spec) {
    filling_ = true;
    const bool wrapped = spec.at("kind").string() == "from_state";
    const bool observable = spec.at("space").string() == "observable";
    loaded_ = wrapped ? spec.at("state_target") : spec;
    const auto& target = loaded_;
    const auto stated = target.at("kind").string("constant");
    choose(space_, wrapped ? kObservables : observable ? kLifted : kStates);
    choose(kind_, stated == "waveform" ? kSines : stated == "expression" ? kFormula : stated == "trajectory" ? kTrajectory
        : stated == "rpe_canonical" ? kNamed : kFixed);
    const auto centre = list(target.at(stated == "waveform" && !target.at("offset").isNull() ? "offset" : "state"));
    std::string all;
    for (const double v : centre) all += (all.empty() ? "" : ", ") + shortest(v);
    SetWindowTextW(lifted_, dsl::wide(all.empty() ? "0" : all).c_str());
    for (std::size_t j = 0; j < values_.size(); ++j) enter(values_[j], j < centre.size() ? centre[j] : 0.0);
    const auto amplitudes = list(target.at("amplitudes")), phases = list(target.at("phases_rad"));
    auto rates = list(target.at("angular_frequencies"));
    if (rates.empty()) { rates = list(target.at("frequencies")); for (double& f : rates) f *= kTurn; }   // an older job: cycles per unit of time
    setTones(std::max<std::size_t>(1, amplitudes.size()));
    for (std::size_t k = 0; k < toneCount_; ++k) {
        enter(tones_[k].amplitude, k < amplitudes.size() ? amplitudes[k] : 0.1);
        enter(tones_[k].rate, k < rates.size() ? rates[k] : 1.0);
        enter(tones_[k].phase, k < phases.size() ? phases[k] : 0.0);
    }
    const auto& components = target.at("components").array();
    for (std::size_t j = 0; j < formulas_.size(); ++j) SetWindowTextW(formulas_[j], j < components.size() ? dsl::wide(components[j].string()).c_str() : L"");
    if (stated == "rpe_canonical") choose(name_, target.at("name").string());
    choose(interpolation_, target.at("interpolation").string("linear"));
    SendMessageW(source_, CB_SETCURSEL, 0, 0);
    if (stated == "trajectory") {
        listTrajectories();
        const auto wanted = target.at("source").string();
        auto at = std::find(sources_.begin(), sources_.end(), wanted);
        if (at == sources_.end() && !wanted.empty()) {   // not in the list: offered all the same
            sources_.push_back(wanted);
            at = std::prev(sources_.end());
            SendMessageW(source_, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(dsl::wide(wanted).c_str()));
        }
        if (!wanted.empty()) SendMessageW(source_, CB_SETCURSEL, WPARAM(at - sources_.begin() + 1), 0);
    }
    const auto& ramp = target.at("ramp");
    const bool ramped = std::holds_alternative<J::Object>(ramp.storage()) && ramp.at("enabled").boolean(true);
    SendMessageW(ramp_, BM_SETCHECK, ramped ? BST_CHECKED : BST_UNCHECKED, 0);
    if (ramped) enter(duration_, ramp.at("duration").number(10));
    enter(rampStart_, ramped ? ramp.at("start").number(0) : 0);
    choose(rampShape_, ramped ? ramp.at("shape").string("smooth") : "smooth");
    const auto from = list(ramp.at("from"));
    choose(rampFrom_, ramp.at("from").string() == "centre" ? kFromCentre : from.empty() ? kFromRun : kFromState);
    const auto& placement = target.at("placement");
    matrix_ = list(placement.at("matrix")); offset_ = list(placement.at("offset"));
    SendMessageW(placed_, BM_SETCHECK, placement.isNull() ? BST_UNCHECKED : BST_CHECKED, 0);
    for (std::size_t j = 0; j < from_.size(); ++j) { if (j < from.size()) enter(from_[j], from[j]); else SetWindowTextW(from_[j], L""); }
    shownKind_ = kind();
    filling_ = false;
    if (shown_) arrange();
    if (live()) draw();
}

// A formula starts as what was set before it, written out.
void TargetEditor::fillFormulas() {
    if (std::any_of(formulas_.begin(), formulas_.begin() + std::ptrdiff_t(dimension_), [](HWND f) { return GetWindowTextLengthW(f) > 0; })) return;
    for (std::size_t j = 0; j < dimension_; ++j) {
        auto text = utf8Text(values_[j]);
        if (shownKind_ == kSines && j < 2) for (std::size_t k = 0; k < toneCount_; ++k) {
            const auto a = utf8Text(tones_[k].amplitude), w = utf8Text(tones_[k].rate), p = utf8Text(tones_[k].phase);
            text += " + " + a + "*" + (j ? w + "*cos(" : "sin(") + w + "*t" + (p == "0" ? "" : " + " + p) + ")";
        }
        SetWindowTextW(formulas_[j], dsl::wide(text).c_str());
    }
}

J TargetEditor::target() const {
    const auto chosen = kind();
    const auto numbers = [&](const std::vector<HWND>& fields) {
        J::Array out;
        for (std::size_t j = 0; j < dimension_; ++j) out.emplace_back(value(fields[j], j < states_.size() ? states_[j] : "state " + std::to_string(j + 1)));
        return out;
    };
    const auto centre = [&] {
        if (!lifted()) return numbers(values_);
        auto text = utf8Text(lifted_);
        if (text.find('[') == std::string::npos) text = '[' + text + ']';
        return dsl::json::parse(text).array();
    };
    J::Object out;
    const auto begin = [&](const char* name) {   // what a job said beyond these settings stays, for the same kind
        if (loaded_.at("kind").string("constant") == name && std::holds_alternative<J::Object>(loaded_.storage())) out = loaded_.object();
        for (const char* key : {"space", "ramp", "placement", "frequencies"}) out.erase(key);
        out["kind"] = std::string(name);
    };
    if (chosen == kSines) {
        begin("waveform");
        J::Array amplitudes, rates, phases;
        for (std::size_t k = 0; k < toneCount_; ++k) {
            const auto name = " of sine " + std::to_string(k + 1);
            amplitudes.emplace_back(value(tones_[k].amplitude, "the amplitude" + name));
            rates.emplace_back(value(tones_[k].rate, "the frequency" + name));
            phases.emplace_back(value(tones_[k].phase, "the phase" + name));
        }
        out.erase("state");
        out["offset"] = J(centre());
        out["amplitudes"] = J(std::move(amplitudes)); out["angular_frequencies"] = J(std::move(rates)); out["phases_rad"] = J(std::move(phases));
    } else if (chosen == kFormula) {
        begin("expression");
        J::Array components;
        for (std::size_t j = 0; j < dimension_; ++j) components.emplace_back(utf8Text(formulas_[j]));
        out["components"] = J(std::move(components));
        if (out.count("parameters") == 0) out["parameters"] = J(J::Object{{"pi", kTurn / 2}});
    } else if (chosen == kTrajectory) {
        begin("trajectory");
        const auto at = choiceIndex(source_);
        out["source"] = at ? sources_.at(at - 1) : std::string{};
        if (selectedText(interpolation_) == "pchip") out["interpolation"] = std::string("pchip");
        else out.erase("interpolation");
    } else if (chosen == kNamed) {
        begin("rpe_canonical");
        out["name"] = selectedText(name_);
    } else {
        begin("constant");
        out["state"] = J(centre());
    }
    if (checked(placed_) && chosen != kFixed && !lifted()) {
        J::Object placement;
        if (!matrix_.empty()) placement["matrix"] = J(J::Array(matrix_.begin(), matrix_.end()));
        if (!offset_.empty()) placement["offset"] = J(J::Array(offset_.begin(), offset_.end()));
        out["placement"] = J(std::move(placement));
    }
    if (!fixed_ && !lifted() && checked(ramp_)) {
        const auto origin = selectedText(rampFrom_);
        const auto starts = origin == kFromRun || (origin == kFromCentre && chosen != kSines) ? context_.board().points : dsl::PointSet{};
        J from;
        if (origin == kFromCentre && chosen == kSines) from = J(std::string("centre"));
        else {
            J::Array state;
            for (std::size_t j = 0; j < dimension_; ++j)
                state.emplace_back(!starts.empty() && j < starts.front().size() ? starts.front()[j]
                    : GetWindowTextLengthW(from_[j]) ? value(from_[j], "the start of the ramp") : 0.0);
            from = J(std::move(state));
        }
        J::Object ramp;
        if (std::holds_alternative<J::Object>(loaded_.at("ramp").storage())) ramp = loaded_.at("ramp").object();
        ramp.erase("enabled");
        ramp["duration"] = value(duration_, "the duration of the gentle start");
        if (const double start = value(rampStart_, "the time the gentle start begins"); start != 0) ramp["start"] = start;
        else ramp.erase("start");
        if (const auto shape = selectedText(rampShape_); shape != "smooth") ramp["shape"] = shape;
        else ramp.erase("shape");
        ramp["from"] = std::move(from);
        out["ramp"] = J(std::move(ramp));
    }
    if (lifted()) { out["space"] = std::string("observable"); return J(std::move(out)); }
    if (!koopman_ || selectedText(space_) == kStates) return J(std::move(out));
    return J(J::Object{{"space", "observable"}, {"kind", "from_state"}, {"state_target", J(std::move(out))}});
}

void TargetEditor::arrange() {
    const auto chosen = kind();
    if (chosen == kTrajectory) listTrajectories();
    InlineSettingGroup what{L"", {}};
    what.items.push_back(fixed_ ? fact(L"Kind", L"fixed point", false) : item(L"Kind", kind_));
    if (koopman_) what.items.push_back(item(L"Given in", space_));
    if (chosen == kNamed) what.items.push_back(item(L"Target", name_));
    if (chosen == kTrajectory) { what.items.push_back(item(L"Trajectory", source_)); what.items.push_back(item(L"Between samples", interpolation_)); }
    std::vector<InlineSettingGroup> groups{std::move(what)};
    const auto perState = [&](const wchar_t* title, const std::vector<HWND>& fields, HWND when, const wchar_t* blank) {
        InlineSettingGroup group{title, {}};
        for (std::size_t j = 0; j < dimension_; ++j) {
            auto entry = item(stateSymbol(states_, j), fields[j], true, blank);
            entry.when = when;
            group.items.push_back(std::move(entry));
        }
        return group;
    };
    if (chosen == kFixed || chosen == kSines) {
        const wchar_t* title = chosen == kFixed ? L"Point" : L"Centre";
        if (lifted()) groups.push_back({title, {item(L"z^{*}", lifted_, true)}});
        else groups.push_back(perState(title, values_, nullptr, L""));
    }
    if (chosen == kSines) {
        for (std::size_t k = 0; k < toneCount_; ++k) {
            const auto& tone = tones_[k];
            InlineSettingGroup group{toneCount_ == 1 ? std::wstring(L"Sine wave") : L"Sine " + std::to_wstring(k + 1),
                {item(L"A", tone.amplitude, true), item(L"\\omega", tone.rate, true), item(L"\\varphi", tone.phase, true)}};
            try {
                if (const double rate = value(tone.rate, "it"); rate != 0) {
                    char text[40];
                    std::snprintf(text, sizeof text, "%.4g", kTurn / std::abs(rate));
                    group.items.push_back(fact(L"Period", dsl::wide(text), false));
                }
            } catch (const std::exception&) {}
            groups.push_back(std::move(group));
        }
        if (dimension_ > 1 && !lifted())
            groups.push_back({L"", {fact(stateSymbol(states_, 0), L"\\mathrm{centre} + \\sum A\\,\\sin(\\omega t + \\varphi)", true),
                                    fact(stateSymbol(states_, 1), L"\\mathrm{its\\;rate}", true)}});
    }
    if (chosen == kFormula) groups.push_back(perState(L"Each state as a formula in t", formulas_, nullptr, L"enter one"));
    if (!fixed_ && !lifted()) {   // the target leaves another state gradually, so the first moments ask for less input
        InlineSettingGroup start{L"Start", {item(L"Gentle start", ramp_)}};
        for (auto entry : {item(L"Over a time", duration_), item(L"Beginning at", rampStart_), item(L"Shape", rampShape_), item(L"From", rampFrom_)}) {
            entry.when = ramp_;
            start.items.push_back(std::move(entry));
        }
        if (checked(ramp_) && selectedText(rampFrom_) == kFromState)
            for (std::size_t j = 0; j < dimension_; ++j) start.items.push_back(item(stateSymbol(states_, j), from_[j], true, L"0"));
        groups.push_back(std::move(start));
    }
    if (checked(placed_) && chosen != kFixed && !lifted()) {
        InlineSettingGroup placement{L"Placement", {item(L"Moved by hand", placed_)}};
        if (matrix_.empty()) for (std::size_t j = 0; j < offset_.size() && j < 6; ++j) {
            char text[40];
            std::snprintf(text, sizeof text, "%.4g", offset_[j]);
            placement.items.push_back(fact(L"\\Delta " + stateSymbol(states_, j), dsl::wide(text), true));
        } else placement.items.push_back(fact(L"The curve above was", L"turned or sized, and moved", false));
        groups.push_back(std::move(placement));
    }
    setInlineSettings(settings_, std::move(groups));
    visible(add_, shown_ && chosen == kSines);
    visible(remove_, shown_ && chosen == kSines && toneCount_ > 1);
    place();
}

void TargetEditor::show(bool visibleNow) {
    const bool opened = visibleNow && !shown_;
    shown_ = visibleNow;
    for (const HWND window : {settings_, facts_, board_, plot_.handle()}) visible(window, visibleNow);
    if (!visibleNow) { visible(add_, false); visible(remove_, false); }
    if (opened) { arrange(); showBoard(); draw(); }
}

void TargetEditor::layout(int x, int y, int width, int height) {
    x_ = x; y_ = y; width_ = width; height_ = height;
    place();
}

void TargetEditor::place() {
    if (!shown_ || width_ <= 0) return;
    const auto px = [&](int v) { return scalePixels(parent_, v); };
    const int gap = px(10), row = px(27), bottom = y_ + height_;
    const bool sines = kind() == kSines;
    // Below: the settings, and at their right what they ask of the system. Above: the workspace, its first plot square.
    const int settings = std::max(px(260), width_ * 60 / 100), right = x_ + settings + 2 * gap, rest = std::max(1, width_ - settings - 2 * gap);
    const int buttons = sines ? row + px(6) : 0;
    const int wanted = std::max(inlineSettingsHeight(settings_, settings), buttons + inlineSettingsHeight(facts_, rest));
    const int below = std::clamp(wanted, px(50), std::max(px(50), height_ * 55 / 100));
    const int work = std::max(1, height_ - below - gap), top = bottom - below;
    const int square = std::min(dsl::pointBoardWidth(board_, work, width_ * 62 / 100), std::max(work + px(18), width_ * 40 / 100));
    MoveWindow(board_, x_, y_, square, work, TRUE);
    MoveWindow(plot_.handle(), x_ + square + gap, y_, std::max(1, width_ - square - gap), work, TRUE);
    MoveWindow(settings_, x_, top, settings, below, TRUE);
    if (sines) {
        MoveWindow(add_, right, top, px(84), row, TRUE);
        MoveWindow(remove_, right + px(90), top, px(84), row, TRUE);
    }
    MoveWindow(facts_, right, top + buttons, rest, std::max(1, below - buttons), TRUE);
}

bool TargetEditor::command(int id, int notification) {
    if (id < kValueId || id > kRemoveId) return false;
    if (filling_) return true;   // by the editor itself
    if (id == kValueId ? notification != EN_CHANGE : id == kChoiceId ? notification != CBN_SELCHANGE && notification != BN_CLICKED : notification != BN_CLICKED)
        return true;
    filling_ = true;
    if (id == kAddId && toneCount_ < 200) {   // the next one: weaker, twice as fast
        double rate = 1;
        try { rate = 2 * value(tones_[toneCount_ - 1].rate, "it"); } catch (const std::exception&) {}
        setTones(toneCount_ + 1);
        enter(tones_[toneCount_ - 1].amplitude, 0.05);
        enter(tones_[toneCount_ - 1].rate, rate);
        enter(tones_[toneCount_ - 1].phase, 0);
    }
    if (id == kRemoveId) setTones(toneCount_ - 1);
    if (id == kChoiceId) {
        if (kind() == kFormula && shownKind_ != kFormula) fillFormulas();
        if (kind() != shownKind_ || !checked(placed_)) {   // another motion starts where its own settings put it
            matrix_.clear(); offset_.clear();
            SendMessageW(placed_, BM_SETCHECK, BST_UNCHECKED, 0);
        }
        shownKind_ = kind();
    }
    filling_ = false;
    if (shown_) arrange();
    if (live()) draw();
    return true;
}

void TargetEditor::refresh() {
    if (shown_) showBoard();
    if (live()) draw();
}

// The target where the mouse puts it: in its own settings when they can say it, else as a placement of the whole motion.
void TargetEditor::move(const dsl::CurveMotion& motion) {
    const auto chosen = kind();
    const auto n = dimension_;
    const auto near4 = [](double v) { char text[40]; std::snprintf(text, sizeof text, "%.4g", v); return std::stod(text); };   // as many digits as a mouse has
    const bool plain = motion.matrix[1] == 0 && motion.matrix[2] == 0 && motion.matrix[0] == motion.scale && motion.matrix[3] == motion.scale;
    if (lifted() || motion.centre.size() != n) return;
    filling_ = true;
    try {
        if (chosen == kFixed || (chosen == kSines && plain && !checked(placed_))) {
            const auto centre = motion.apply(motion.centre);
            for (const auto j : {motion.x, motion.y}) if (centre[j] != motion.centre[j]) enter(values_[j], near4(centre[j]));
            if (chosen == kSines && motion.scale != 1)
                for (std::size_t k = 0; k < toneCount_; ++k) enter(tones_[k].amplitude, near4(motion.scale * value(tones_[k].amplitude, "the amplitude")));
        } else {
            std::vector<double> m(n * n, 0.0), o(n, 0.0);
            if (matrix_.size() == n * n) m = matrix_; else for (std::size_t j = 0; j < n; ++j) m[j * n + j] = 1;
            if (offset_.size() == n) o = offset_;
            // The columns of the composed matrix, and the image of the old offset.
            auto origin = motion.apply(o);
            std::vector<double> product(n * n);
            for (std::size_t c = 0; c < n; ++c) {
                auto column = o;
                for (std::size_t r = 0; r < n; ++r) column[r] += m[r * n + c];
                column = motion.apply(column);
                for (std::size_t r = 0; r < n; ++r) product[r * n + c] = std::round(1e9 * (column[r] - origin[r])) / 1e9;
            }
            bool identity = true;
            for (std::size_t r = 0; r < n; ++r) for (std::size_t c = 0; c < n; ++c) identity &= std::abs(product[r * n + c] - (r == c ? 1 : 0)) < 1e-8;
            for (double& v : origin) v = std::round(1e6 * v) / 1e6;
            matrix_ = identity ? std::vector<double>{} : std::move(product);
            offset_ = std::move(origin);
            SendMessageW(placed_, BM_SETCHECK, BST_CHECKED, 0);
        }
    } catch (const std::exception&) {}   // a value that is not a number: draw() says which
    filling_ = false;
    if (shown_) arrange();
    draw();
}

// Where the runs start and the path that was drawn last.
void TargetEditor::showBoard() {
    auto content = context_.board();
    content.allowAdd = false;
    content.starts = true;
    content.selected.clear();
    content.curve = curve_;
    content.curve.movable = true;
    dsl::setPointBoard(board_, std::move(content));
}

void TargetEditor::draw() {
    TargetView view;
    const auto say = [&](const std::wstring& text) {
        pictureKey_.clear();
        plot_.setMessage(L"Target", text);
        curve_ = {};
        context_.drawn();
        if (shown_) showBoard();
        setInlineSettings(facts_, {});
        place();
    };
    try {
        view.target = target();
        const auto& given = view.target.at("kind").string() == "from_state" ? view.target.at("state_target") : view.target;
        if (given.at("kind").string() == "trajectory" && given.at("source").string().empty()) { say(L"Choose the archived trajectory to follow"); return; }
        view.system = context_.system();
        std::tie(view.start, view.stop) = context_.span();
    } catch (const std::exception& error) { say(dsl::wide(error.what())); return; }
    view.labels = states_;
    const auto key = view.key();
    if (key == pictureKey_) return;
    pictureKey_ = key;
    if (task_.valid()) { next_ = std::move(view); return; }
    task_ = std::async(std::launch::async, [view = std::move(view)] { return targetPicture(view); });
}

void TargetEditor::poll() {
    using namespace std::chrono_literals;
    if (!task_.valid() || task_.wait_for(0ms) != std::future_status::ready) return;
    auto picture = task_.get();
    if (next_) {
        task_ = std::async(std::launch::async, [view = std::move(*next_)] { return targetPicture(view); });
        next_.reset();
        return;
    }
    if (picture.key != pictureKey_) return;
    if (picture.payload) plot_.setPayload(std::move(picture.payload));
    else plot_.setMessage(L"Target", picture.error);
    setInlineSettings(facts_, std::move(picture.facts));
    curve_ = std::move(picture.curve);
    if (shown_) showBoard();
    context_.drawn();
    place();
}

}  // namespace dsl::compute
