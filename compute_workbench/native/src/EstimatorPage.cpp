#include "EstimatorPage.hpp"

#include "EstimatorWork.hpp"
#include "dynsyslab_compute/InlineSettings.hpp"
#include "dynsyslab_compute/PanelCommon.hpp"
#include "dynsyslab_viewer/FolderTab.hpp"

#include <dynsyslab/core/EstimatorDefaults.hpp>

#include <algorithm>
#include <charconv>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <utility>

namespace dsl::compute {
namespace {
using J = dsl::json::Value;
constexpr const char* kPlant = "plant state";
constexpr const char* kEstimate = "estimate";
constexpr const char* kShadow = "estimate, in shadow";

bool shown(HWND window) { return (GetWindowLongPtrW(window, GWL_STYLE) & WS_VISIBLE) != 0; }
void visible(HWND window, bool show) { if (shown(window) != show) ShowWindow(window, show ? SW_SHOW : SW_HIDE); }
void choose(HWND combo, const std::string& text) {
    const auto wide = dsl::wide(text);
    auto at = SendMessageW(combo, CB_FINDSTRINGEXACT, static_cast<WPARAM>(-1), reinterpret_cast<LPARAM>(wide.c_str()));
    if (at == CB_ERR && !text.empty()) at = SendMessageW(combo, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(wide.c_str()));
    if (at != CB_ERR) SendMessageW(combo, CB_SETCURSEL, static_cast<WPARAM>(at), 0);
}
void refill(HWND combo, std::vector<std::string> items) {
    const auto current = selectedText(combo);
    setComboItems(combo, items);
    if (!current.empty()) choose(combo, current);
}
// A number, a list without its brackets, or JSON; empty when absent.
void enter(HWND field, const J& value) {
    const auto one = [](const J& v) {
        if (!std::holds_alternative<double>(v.storage())) return dsl::json::dump(v);
        char out[40];
        return std::string(out, std::to_chars(out, out + sizeof out, v.number()).ptr);
    };
    std::string text;
    if (std::holds_alternative<J::Array>(value.storage())) for (const auto& v : value.array()) text += (text.empty() ? "" : ", ") + one(v);
    else if (const auto* word = std::get_if<std::string>(&value.storage())) text = *word;
    else if (!value.isNull()) text = one(value);
    SetWindowTextW(field, dsl::wide(text).c_str());
}
// What a field holds: nothing, one number, a list, or JSON as typed.
J read(HWND field, const char* what) {
    auto text = utf8Text(field);
    const auto first = text.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return {};
    try {
        if (text[first] == '{') return dsl::json::parse(text);
        auto list = dsl::json::parse("[" + text + "]");
        if (list.array().size() == 1) return list.array().front();
        return list;
    } catch (const std::exception&) {
        throw std::invalid_argument(std::string("Estimator: ") + what + " is not a number, a list of numbers or JSON");
    }
}
J names(HWND field) {   // a list of words
    J::Array out;
    auto text = utf8Text(field);
    std::size_t at = 0;
    while (at < text.size()) {
        const auto end = std::min(text.find(',', at), text.size());
        auto word = text.substr(at, end - at);
        word.erase(0, word.find_first_not_of(" \t"));
        word.erase(word.find_last_not_of(" \t") + 1);
        if (!word.empty()) out.emplace_back(word);
        at = end + 1;
    }
    return out.empty() ? J{} : J(std::move(out));
}
InlineSetting item(const wchar_t* label, HWND source, bool math, const wchar_t* blank = L"") {
    InlineSetting out;
    out.label = label; out.source = source; out.math = math; out.blank = blank;
    return out;
}
InlineSetting fact(std::wstring label, std::wstring value) {
    InlineSetting out;
    out.label = std::move(label); out.value = std::move(value);
    return out;
}
}  // namespace

EstimatorPage::EstimatorPage() = default;
EstimatorPage::~EstimatorPage() { if (stop_) stop_->store(true); }

bool EstimatorPage::create(HWND parent, const dsl::theme::Fonts& fonts, const Registry* registry) {
    parent_ = parent; fonts_ = &fonts; registry_ = registry;
    settingsTab_ = makeButton(parent, kEstimatorSettingsTabId, L"Estimator", fonts.caption);
    estimateTab_ = makeButton(parent, kEstimateTabId, L"Estimate", fonts.caption);
    separator_ = CreateWindowExW(0, L"STATIC", L"", WS_CHILD | SS_ETCHEDVERT, 0, 0, 0, 0, parent, nullptr, GetModuleHandleW(nullptr), nullptr);
    strip_ = makeInlineSettings(parent, fonts);
    facts_ = makeInlineSettings(parent, fonts);
    eigenvalues_.setStill();
    if (!settingsTab_ || !estimateTab_ || !strip_ || !facts_ || !eigenvalues_.create(parent, fonts) || !canvas_.create(parent, fonts)) return false;
    setTitlesBeside(facts_);
    kind_ = makeCombo(parent, kEstimatorKindId, fonts.body);
    setComboItems(kind_, {"none", "klqe"});
    krom_ = makeCombo(parent, kEstimatorKromId, fonts.body);
    measurement_ = makeCombo(parent, kEstimatorFieldId, fonts.body);
    output_ = makeCombo(parent, kEstimatorFieldId, fonts.body);
    representation_ = makeCombo(parent, kEstimatorFieldId, fonts.body);
    noiseKind_ = makeCombo(parent, kEstimatorFieldId, fonts.body);
    setComboItems(noiseKind_, {"none", "white", "pink", "ar1", "uniform", "random_walk", "quantization", "impulse"});
    feedback_ = makeCombo(parent, kEstimatorFeedbackId, fonts.body);
    for (HWND* field : {&sensors_, &sampleTime_, &process_, &measurementNoise_, &inputWeight_, &modes_, &noiseLevel_, &derivatives_, &startControl_})
        *field = makeInlineValue(parent, kEstimatorFieldId, L"", fonts.mono);
    detectable_ = makeCheck(parent, kEstimatorFieldId, L"", fonts.body, true);
    for (const HWND window : {kind_, krom_, measurement_, output_, representation_, noiseKind_, feedback_, sensors_, sampleTime_, process_,
             measurementNoise_, inputWeight_, modes_, noiseLevel_, derivatives_, startControl_, detectable_}) ShowWindow(window, SW_HIDE);
    setController("none");
    return true;
}

std::vector<HWND> EstimatorPage::windows() const {
    return {settingsTab_, estimateTab_, separator_, strip_, facts_, eigenvalues_.handle(), canvas_.handle()};
}

void EstimatorPage::setSystem(const dynsyslab::core::SystemConfiguration& system) {
    const bool other = system.identifier != system_.identifier;
    system_ = system;
    if (other) refreshKroms();
}

void EstimatorPage::refreshKroms() {
    const auto current = kromSource();
    kroms_.clear();
    std::vector<std::string> labels{"choose a K-ROM"};
    if (registry_) for (const auto& krom : registry_->kroms)
        if (krom.system.empty() || krom.system == system_.identifier) { kroms_.push_back(krom.source); labels.push_back(krom.label); }
    setComboItems(krom_, labels);
    const auto at = std::find(kroms_.begin(), kroms_.end(), current);
    if (at != kroms_.end()) SendMessageW(krom_, CB_SETCURSEL, static_cast<WPARAM>(at - kroms_.begin() + 1), 0);
}

std::string EstimatorPage::kromSource() const {
    const auto at = SendMessageW(krom_, CB_GETCURSEL, 0, 0);
    return at > 0 && std::size_t(at - 1) < kroms_.size() ? kroms_[std::size_t(at - 1)] : std::string{};
}

void EstimatorPage::setController(const std::string& kind) {
    controllerKind_ = kind;
    const auto current = selectedText(feedback_);
    std::vector<std::string> items{kPlant};
    if (kind != "none" && kind != "waveform" && kind != "random_pulse") items.push_back(kEstimate);
    if (kind == "klqr") items.push_back(kShadow);
    setComboItems(feedback_, items);
    if (std::find(items.begin(), items.end(), current) != items.end()) choose(feedback_, current);
}

bool EstimatorPage::active() const { return kind_ && selectedText(kind_) != "none"; }

void EstimatorPage::add() {
    choose(kind_, "klqe");
    try { load(J(J::Object{{"estimator", dsl::json::parse(dynsyslab::core::json::dump(dynsyslab::core::estimatorDefaults("klqe", system_)))}})); }
    catch (const std::exception&) {}
    if (kromSource().empty() && !kroms_.empty()) SendMessageW(krom_, CB_SETCURSEL, 1, 0);
    defaultsWanted_ = true;
    tab_ = Tab::settings;
    updateStrip();
}

void EstimatorPage::useKrom(const std::string& source) {
    refreshKroms();
    if (std::find(kroms_.begin(), kroms_.end(), source) == kroms_.end()) {
        kroms_.push_back(source);
        SendMessageW(krom_, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(dsl::wide(std::filesystem::u8path(source).stem().u8string()).c_str()));
    }
    if (!active()) add();
    SendMessageW(krom_, CB_SETCURSEL, static_cast<WPARAM>(std::find(kroms_.begin(), kroms_.end(), source) - kroms_.begin() + 1), 0);
    SetWindowTextW(modes_, L"");   // the K-ROM holds just the eigenpairs chosen
    defaultsWanted_ = true;
    tab_ = Tab::settings;
    updateStrip();
}

J EstimatorPage::settings() const {
    if (!active()) return {};
    auto out = std::holds_alternative<J::Object>(loaded_.storage()) ? loaded_.object() : J::Object{};
    const auto put = [&](const char* key, J value) { if (value.isNull()) out.erase(key); else out[key] = std::move(value); };
    put("kind", J(selectedText(kind_)));
    put("krom", kromSource().empty() ? J{} : J(kromSource()));
    put("measurement", J(selectedText(measurement_)));
    put("measurement_observables", names(sensors_));
    put("output", selectedText(output_) == "none" ? J{} : J(selectedText(output_)));
    put("control_representation", J(selectedText(representation_).empty() ? std::string("none") : selectedText(representation_)));
    put("sample_time", read(sampleTime_, "the clock"));
    put("process_covariance", read(process_, "W"));
    put("measurement_covariance", read(measurementNoise_, "V"));
    put("process_covariance_input_weight", read(inputWeight_, "the input weight"));
    put("selected_modes", read(modes_, "the eigenpairs"));
    put("measurement_derivatives", read(derivatives_, "the differentiated outputs"));
    const auto noise = selectedText(noiseKind_);
    put("measurement_noise", noise == "none" || noise.empty() ? J{} : J(J::Object{{"kind", J(noise)}, {"level", read(noiseLevel_, "the sensor noise")}, {"relative", J(false)}}));
    put("require_detectable", J(checked(detectable_)));
    if (out.find("initial_lifted") == out.end()) out["initial_estimate"] = J("zero");
    return J(std::move(out));
}

std::string EstimatorPage::compose(const std::string& text) const {
    auto job = dsl::json::parse(text);
    if (!active()) { job.object().erase("estimator"); return dsl::json::dump(job); }
    job.object()["estimator"] = settings();
    auto& controller = job.at("controller");
    const auto kind = controller.at("kind").string("none");
    if (kind != "none" && std::holds_alternative<J::Object>(controller.at("settings").storage())) {
        auto& settings = controller.at("settings").object();
        settings.erase("feedback"); settings.erase("applied_controller");
        const auto acts = selectedText(feedback_);
        if (acts == kEstimate || acts == kShadow) {
            if (acts == kShadow) {   // the plant gets the same law on the true state; the KLQE predicts with that drive
                auto applied = settings;
                settings["applied_controller"] = J(J::Object{{"kind", J(kind)}, {"settings", J(std::move(applied))}, {"target", controller.at("target")}});
            }
            settings["feedback"] = J(kind == "klqr" ? "estimate" : "estimated_state");
        }
        const auto start = read(startControl_, "the start of control");
        if (!start.isNull()) settings["active_time_window"] = J(J::Array{start, job.at("time").at("stop")});
        else settings.erase("active_time_window");
    }
    return dsl::json::dump(job);
}

void EstimatorPage::load(const J& job) {
    const auto& estimator = job.at("estimator");
    loaded_ = estimator;
    if (estimator.isNull()) { choose(kind_, "none"); return; }
    choose(kind_, estimator.at("kind").string("klqe"));
    if (const auto source = estimator.at("krom").string(); !source.empty()) {
        refreshKroms();
        if (std::find(kroms_.begin(), kroms_.end(), source) == kroms_.end()) {
            kroms_.push_back(source);
            SendMessageW(krom_, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(dsl::wide(std::filesystem::u8path(source).stem().u8string()).c_str()));
        }
        SendMessageW(krom_, CB_SETCURSEL, static_cast<WPARAM>(std::find(kroms_.begin(), kroms_.end(), source) - kroms_.begin() + 1), 0);
    }
    choose(measurement_, estimator.at("measurement").string());
    enter(sensors_, estimator.at("measurement_observables"));
    choose(output_, estimator.at("output").string("none"));
    choose(representation_, estimator.at("control_representation").string("none"));
    for (const auto& [field, key] : {std::pair{sampleTime_, "sample_time"}, {process_, "process_covariance"}, {measurementNoise_, "measurement_covariance"},
             {inputWeight_, "process_covariance_input_weight"}, {modes_, "selected_modes"}, {derivatives_, "measurement_derivatives"}})
        enter(field, estimator.at(key));
    const auto& noise = estimator.at("measurement_noise");
    choose(noiseKind_, noise.isNull() ? "none" : noise.at("kind").string("none"));
    enter(noiseLevel_, noise.at("level"));
    SendMessageW(detectable_, BM_SETCHECK, estimator.at("require_detectable").boolean(true) ? BST_CHECKED : BST_UNCHECKED, 0);
    const auto& settings = job.at("controller").at("settings");
    if (job.at("controller").isNull()) return;
    setController(job.at("controller").at("kind").string("none"));
    const auto feedback = settings.at("feedback").string();
    choose(feedback_, feedback == "estimate" ? (settings.at("applied_controller").isNull() ? kEstimate : kShadow)
                    : feedback == "estimated_state" ? kEstimate : kPlant);
    const auto& window = settings.at("active_time_window").array();
    enter(startControl_, window.empty() ? J{} : window.front());
}

void EstimatorPage::fillReadouts(const std::vector<std::string>& readouts, const std::vector<std::string>& maps) {
    refill(measurement_, readouts);
    auto outputs = readouts;
    outputs.insert(outputs.begin(), "none");
    refill(output_, outputs);
    auto inputs = maps;
    inputs.insert(inputs.begin(), "none");
    refill(representation_, inputs);
}

bool EstimatorPage::command(int id, int notification) {
    if (notification == BN_CLICKED && (id == kEstimatorSettingsTabId || id == kEstimateTabId)) {
        showTab(id == kEstimatorSettingsTabId ? Tab::settings : Tab::estimate);
        return true;
    }
    if (id == kEstimatorKromId && notification == CBN_SELCHANGE) { defaultsWanted_ = true; updateStrip(); return true; }
    if (id == kEstimatorKindId && notification == CBN_SELCHANGE) { updateStrip(); return true; }   // the panel shows its page again
    if ((id == kEstimatorFieldId || id == kEstimatorFeedbackId) && (notification == CBN_SELCHANGE || notification == EN_CHANGE || notification == BN_CLICKED)) {
        updateStrip();
        return true;
    }
    return false;
}

void EstimatorPage::showTab(Tab tab) {
    tab_ = tab;
    show(visible_);
}

void EstimatorPage::show(bool visibleNow) {
    visible_ = visibleNow;
    for (const HWND window : windows()) visible(window, false);
    if (!visible_) return;
    for (const HWND window : {settingsTab_, estimateTab_, separator_}) visible(window, true);
    InvalidateRect(settingsTab_, nullptr, FALSE); InvalidateRect(estimateTab_, nullptr, FALSE);
    if (tab_ == Tab::estimate) { visible(canvas_.handle(), true); updateRun(); }
    else updateStrip();
    relayout();
}

// The settings as inline text; the K-ROM's eigenvalues and the design follow them.
void EstimatorPage::updateStrip() {
    if (!visible_ || tab_ != Tab::settings) return;
    const bool noise = selectedText(noiseKind_) != "none" && !selectedText(noiseKind_).empty();
    InlineSettingGroup model{L"Estimator", {item(L"Kind", kind_, false), item(L"K-ROM", krom_, false), item(L"Measurement", measurement_, false),
        item(L"Sensors", sensors_, false, L"the measurement"), item(L"Decoded output", output_, false), item(L"B_{\\psi}", representation_, true),
        item(L"\\Delta t_{e}", sampleTime_, true, L"the control clock"), item(L"Eigenpairs", modes_, false, L"all")}};
    InlineSettingGroup covariance{L"Noise", {item(L"W", process_, true), item(L"V", measurementNoise_, true), item(L"q_{u}", inputWeight_, true, L"none"),
        item(L"Sensor noise", noiseKind_, false)}};
    if (noise) covariance.items.push_back(item(L"\\sigma_{y}", noiseLevel_, true));
    covariance.items.push_back(item(L"Differentiated outputs", derivatives_, false, L"none"));
    covariance.items.push_back(item(L"Require detectable", detectable_, false));
    InlineSettingGroup loop{L"Loop", {}};
    if (controllerKind_ == "none") loop.items.push_back(fact(L"Controller", L"none: the estimator watches the free plant"));
    else if (controllerKind_ == "waveform" || controllerKind_ == "random_pulse") loop.items.push_back(fact(L"Input", L"prescribed: the estimator sees it"));
    else {
        loop.items.push_back(item(L"Controller acts on the", feedback_, false));
        loop.items.push_back(item(L"Control starts at", startControl_, false, L"once"));
        const auto acts = selectedText(feedback_);
        if (controllerKind_ == "klqr" && (acts == kEstimate || acts == kShadow) && job_) try {   // what output feedback needs
            const auto settings = dsl::json::parse(job_()).at("controller").at("settings");
            if (settings.at("krom").string() != kromSource())
                loop.items.push_back(fact(L"Needs", L"the controller's K-ROM here too: KLQE -> KLQR shares one K-ROM"));
            const auto map = settings.at("control_representation").string("exact");
            if (map == "exact" || map.empty())
                loop.items.push_back(fact(L"Needs", L"a fitted input map for the controller (its Input map tab): the estimator predicts with it"));
        } catch (const std::exception&) {}
    }
    if (!active()) setInlineSettings(strip_, {{L"", {item(L"Kind", kind_, false), fact(L"", L"choose klqe to add an estimator")}}});
    else setInlineSettings(strip_, {std::move(model), std::move(covariance), std::move(loop)});
    visible(strip_, true);
    const auto source = kromSource();
    visible(eigenvalues_.handle(), active() && !source.empty());
    if (active() && !source.empty()) eigenvalues_.show(source, [source] { return std::filesystem::u8path(source); });
    updateDesign();
    relayout();
}

void EstimatorPage::updateDesign() {
    std::string key;
    J spec;
    try { spec = settings(); key = dsl::json::dump(spec); } catch (const std::exception& error) {
        setInlineSettings(facts_, {{L"", {fact(L"Not designed", dsl::wide(error.what()))}}});
        visible(facts_, active());
        return;
    }
    const auto source = spec.at("krom").string();
    visible(facts_, active());
    if (!active()) return;
    if (source.empty()) {
        setInlineSettings(facts_, {{L"", {fact(L"K-ROM", L"choose one, or select eigenvalues in the Koopman spectrum tab and press Use in estimation")}}});
        return;
    }
    if (design_ && design_->key == key) {
        if (!design_->error.empty()) setInlineSettings(facts_, {{L"", {fact(L"This K-ROM cannot be read", dsl::wide(design_->error))}}});
        else setInlineSettings(facts_, design_->groups);
        return;
    }
    if (!design_ || design_->source != source) setInlineSettings(facts_, {{L"", {fact(L"Design", L"reading the K-ROM\x2026")}}});
    designKey_ = key;
    if (!designTask_.valid()) designTask_ = std::async(std::launch::async, [key, spec] { return designEstimator(key, spec); });
}

void EstimatorPage::updateRun() {
    if (!visible_ || tab_ != Tab::estimate) return;
    std::string job;
    try { job = job_ ? compose(job_()) : std::string{}; } catch (const std::exception& error) {
        canvas_.setMessage(L"Estimate", dsl::wide(error.what()));
        return;
    }
    if (!active()) { canvas_.setMessage(L"Estimate", L"Add an estimator first."); return; }
    if (job == runKey_) return;
    runKey_ = job;
    canvas_.setMessage(L"Estimate", L"Running the job's first trajectory with its estimator\x2026");
    if (runTask_.valid()) { if (stop_) stop_->store(true); return; }   // poll() starts the newer one
    stop_ = std::make_shared<std::atomic_bool>(false);
    runTask_ = std::async(std::launch::async, [job, stop = stop_] {
        SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
        return runEstimator(job, job, stop);
    });
}

bool EstimatorPage::busy() const { return designTask_.valid() || runTask_.valid(); }

void EstimatorPage::poll() {
    using namespace std::chrono_literals;
    if (designTask_.valid() && designTask_.wait_for(0ms) == std::future_status::ready) {
        design_ = designTask_.get();
        fillReadouts(design_->readouts, design_->maps);
        if (std::exchange(defaultsWanted_, false) && !design_->defaults.isNull()) {
            const auto& d = design_->defaults;
            choose(measurement_, d.at("measurement").string());
            choose(output_, d.at("output").string("none"));
            choose(representation_, d.at("control_representation").string("none"));
            enter(process_, d.at("process_covariance"));
            enter(measurementNoise_, d.at("measurement_covariance"));
            enter(sampleTime_, d.at("sample_time"));
        }
        if (visible_ && tab_ == Tab::settings) updateStrip();   // the design of what is now set
    }
    if (runTask_.valid() && runTask_.wait_for(0ms) == std::future_status::ready) {
        const auto run = runTask_.get();
        if (run->key != runKey_) { runKey_.clear(); updateRun(); return; }   // the form changed while it ran
        if (run->payload) canvas_.setPayload(run->payload);
        else canvas_.setMessage(L"No estimate", run->message.empty() ? L"The run was stopped." : run->message);
    }
}

void EstimatorPage::layout(int x, int y, int width, int height) {
    x_ = x; y_ = y; width_ = width; height_ = height;
    relayout();
}

void EstimatorPage::relayout() {
    if (!visible_ || width_ <= 0) return;
    const auto px = [&](int v) { return scalePixels(parent_, v); };
    const int side = px(dsl::kSideTabWidth), gap = px(10);
    MoveWindow(settingsTab_, x_, y_, side, px(92), TRUE);
    MoveWindow(estimateTab_, x_, y_ + px(95), side, px(92), TRUE);
    MoveWindow(separator_, x_ + side - 1, y_, 1, height_, TRUE);
    const int x = x_ + side + gap, width = std::max(1, width_ - side - gap), bottom = y_ + height_;
    if (tab_ == Tab::estimate) { MoveWindow(canvas_.handle(), x, y_, width, height_, TRUE); return; }
    // The eigenvalues in the middle at the top; the settings below them, and the design beside them when that is shorter.
    int top = y_;
    const int half = (width - 2 * gap) / 2;
    const int stacked = inlineSettingsHeight(strip_, width) + px(8) + (shown(facts_) ? inlineSettingsHeight(facts_, width) : 0);
    const int beside = std::max(inlineSettingsHeight(strip_, half), shown(facts_) ? inlineSettingsHeight(facts_, half) : 0);
    const bool columns = beside < stacked;
    const bool plot = shown(eigenvalues_.handle());
    const int settingsH = std::min(columns ? beside : stacked, plot ? height_ * 3 / 5 : height_);
    if (plot) {
        const int plotH = std::max(1, height_ - settingsH - gap), wide = std::min(width, plotH * 19 / 10);
        MoveWindow(eigenvalues_.handle(), x + (width - wide) / 2, top, wide, plotH, TRUE);
        top += plotH + gap;
    }
    const int stripW = columns ? half : width;
    const int stripH = std::min(inlineSettingsHeight(strip_, stripW), std::max(1, bottom - top));
    MoveWindow(strip_, x, top, stripW, std::max(1, stripH), TRUE);
    if (columns) MoveWindow(facts_, x + half + 2 * gap, top, half, std::max(1, bottom - top), TRUE);
    else MoveWindow(facts_, x, top + stripH + px(8), width, std::max(1, bottom - top - stripH - px(8)), TRUE);
}

}  // namespace dsl::compute
