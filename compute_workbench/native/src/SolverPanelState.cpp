#include "dynsyslab_compute/SolverPanel.hpp"
#include "EstimatorPage.hpp"

#include "KoopmanSettingsPane.hpp"

#include "dynsyslab_compute/PanelCommon.hpp"
#include "SystemLibraryPanel.hpp"
#include "ClusterToolStrip.hpp"
#include "TargetEditor.hpp"
#include "dynsyslab_viewer/Json.hpp"

#include <algorithm>
#include <charconv>
#include <numeric>
#include <stdexcept>

namespace dsl::compute {
namespace {

void selectComboText(HWND combo, const std::string& text) {
    const auto value = dsl::wide(text);
    const LRESULT index = SendMessageW(combo, CB_FINDSTRINGEXACT,
        static_cast<WPARAM>(-1), reinterpret_cast<LPARAM>(value.c_str()));
    if (index != CB_ERR) SendMessageW(combo, CB_SETCURSEL, index, 0);
}

void setJson(HWND window, const dsl::json::Value& value) {
    SetWindowTextW(window, dsl::wide(dsl::json::dump(value)).c_str());
}
// The same for a field of numbers: a list without its brackets.
void setNumbers(HWND window, const dsl::json::Value& value) {
    auto text = value.isNull() ? std::string{} : dsl::json::dump(value);
    if (text.size() > 1 && text.front() == '[' && text[1] != '[') text = text.substr(1, text.size() - 2);
    SetWindowTextW(window, dsl::wide(text).c_str());
}

std::size_t positiveCount(HWND window) {
    const std::string text = utf8Text(window);
    const auto first = text.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return 1;
    const auto last = text.find_last_not_of(" \t\r\n") + 1;
    const auto* end = text.data() + last;
    std::size_t count{};
    const auto parsed = std::from_chars(text.data() + first, end, count);
    return parsed.ec == std::errc{} && parsed.ptr == end ? std::max<std::size_t>(1, count) : 1;
}

}  // namespace

std::size_t SolverPanel::systemIndex() const {
    return systemIndex_;
}

void SolverPanel::setSystemIndex(std::size_t index) {
    systemIndex_ = index;
    const auto& system = registry_->systems.at(index);
    systemIdentifier_ = system.name;
}

std::string SolverPanel::systemLabel() const {
    const std::size_t index = systemIndex();
    return index < registry_->systems.size() ? registry_->systems[index].label : "System";
}

std::size_t SolverPanel::trajectoryCount() const { return positiveCount(count_); }
std::size_t SolverPanel::clusterCount() const {
    return std::min(trajectoryCount(), positiveCount(clusters_));
}

void SolverPanel::setHierarchyCounts(std::size_t trajectories, std::size_t clusters) {
    trajectories = std::max<std::size_t>(1, trajectories);
    clusters = std::clamp<std::size_t>(clusters, 1, trajectories);
    SetWindowTextW(count_, std::to_wstring(trajectories).c_str());
    SetWindowTextW(clusters_, std::to_wstring(clusters).c_str());
}

std::vector<std::size_t> SolverPanel::ownClusterSizes() const {
    return clusterSizes_.size() == clusterCount()
        && std::accumulate(clusterSizes_.begin(), clusterSizes_.end(), std::size_t(0)) == trajectoryCount() ? clusterSizes_ : std::vector<std::size_t>{};
}

void SolverPanel::resetToSystem(std::size_t index, bool includeCampaign) {
    if (registry_->systems.empty()) throw std::runtime_error("No dynamical systems are registered");
    systemChosen_ = index != std::numeric_limits<std::size_t>::max();
    libraryOpen_ = !systemChosen_;
    if (!systemChosen_) {
        index = 0;
        for (std::size_t candidate = 0; candidate < registry_->systems.size(); ++candidate)
            if (registry_->systems[candidate].name == "rpe") { index = candidate; break; }
    }
    index = std::min(index, registry_->systems.size() - 1);
    setSystemIndex(index);
    selectInSystemLibrary(systemLibrary_, systemChosen_ ? systemIdentifier_ : std::string{}, systemChosen_);
    SetWindowTextW(parameters_, L"{}");
    updatePresets();
    SendMessageW(preset_, CB_SETCURSEL, 0, 0);
    SetWindowTextW(start_, L"0"); SetWindowTextW(stop_, L"10");
    SetWindowTextW(step_, L"0.01");
    selectComboText(icMode_, "default"); setHierarchyCounts(1, 1);
    SetWindowTextW(seed_, L"0"); SetWindowTextW(icData_, L"[]");
    clusterSpecs_ = "[]"; clusterSizes_.clear();
    previousLaw_ = "none"; controlTab_ = ControlTab::controller; kromDefaultsWanted_ = false;
    selectComboText(controller_, "none"); SetWindowTextW(controllerSettings_, L"{}");
    page_ = EditorPage::system;
    updateSystemChoices(); updateControllerControls();
    SetWindowTextW(q_, L"1.0"); SetWindowTextW(r_, L"1.0");
    SetWindowTextW(lqrA_, L""); SetWindowTextW(lqrB_, L"");
    if (includeCampaign)
        campaign_ = "{\"enabled\":false,\"mode\":\"cartesian\",\"axes\":[]}";
    selectComboText(representation_, "exact");
    selectComboText(controlEvaluation_, "continuous RHS");
    SetWindowTextW(controlSampleTime_, L"");
    SetWindowTextW(horizon_, L"20");
    SetWindowTextW(controlLimit_, L""); loadCapRamp({}); clearTrainingPreflight();
    estimator_->load(dsl::json::Value(dsl::json::Value::Object{}));   // no estimator
    updateParameterSummaries(); updatePanelPageVisibility();
}

void SolverPanel::loadJobJson(const std::string& jobJson, bool includeCampaign) {
    const auto root = dsl::json::parse(jobJson);
    if (root.at("kind").string() != "solve")
        throw std::invalid_argument("Solver form requires a solve job");
    const auto& savedSystem = root.at("system");
    const std::string savedName = savedSystem.at("name").string();
    const bool legacyRpe = savedName == "rayleigh-plesset-dimensional-baseline";
    const std::string systemName = legacyRpe ? "rpe" : savedName;
    std::size_t index = 0;
    for (; index < registry_->systems.size(); ++index)
        if (registry_->systems[index].name == systemName) break;
    if (index == registry_->systems.size())
        throw std::invalid_argument("Saved solve references an unavailable dynamical system");
    resetToSystem(index, includeCampaign);
    std::string preset = savedSystem.at("preset").string();
    auto parameters = savedSystem.at("parameters");
    if (legacyRpe) {
        if (preset.empty()) preset = "air_water_20c";
        if (parameters.isNull()) parameters = dsl::json::Value::Object{};
        parameters.object().emplace("ambient_pressure_pa", 101325.0);
        parameters.object().emplace("pressure_input_sign", 1.0);
    }
    selectComboText(preset_, preset);
    setJson(parameters_, parameters);
    const auto& time = root.at("time");
    setJson(start_, time.at("start")); setJson(stop_, time.at("stop"));
    setJson(step_, time.at("output_step"));
    std::string coordinates = time.at("coordinate_system").string();
    if (coordinates.empty() || coordinates == "automatic")
        coordinates = legacyRpe || registry_->systems[index].preferredCoordinates.empty()
            ? "dimensional" : registry_->systems[index].preferredCoordinates;
    setCoordinates(coordinates);
    const auto& solver = root.at("solver");
    const std::string evaluation = solver.at("control_evaluation").string();
    selectComboText(controlEvaluation_, evaluation == "sampled"
        ? "sampled" : "continuous RHS");
    if (!solver.at("control_sample_time").isNull())
        setJson(controlSampleTime_, solver.at("control_sample_time"));
    else SetWindowTextW(controlSampleTime_, L"");
    const auto& canonicalPartition = root.at("system").at("pde_partitioning");
    const auto& legacyPartition = solver.at("parallel");
    const auto& partition = canonicalPartition.isNull()
        ? legacyPartition : canonicalPartition;
    SendMessageW(pdePartition_, BM_SETCHECK,
        partition.at("enabled").boolean(false) ? BST_CHECKED : BST_UNCHECKED, 0);
    if (!partition.at("partition_shape").isNull())
        setJson(pdePartitionShape_, partition.at("partition_shape"));
    if (!partition.at("ghost_width").isNull())
        setJson(pdeGhostWidth_, partition.at("ghost_width"));
    if (!partition.at("local_workers").isNull())
        setJson(pdeLocalWorkers_, partition.at("local_workers"));
    const auto& initial = root.at("initial_conditions");
    clusterSpecs_ = dsl::json::dump(initial.at("cluster_specs"));
    if (initial.at("cluster_specs").isNull()) clusterSpecs_ = "[]";
    clusterSizes_.clear();
    for (const auto& size : initial.at("cluster_sizes").array()) clusterSizes_.push_back(std::size_t(std::max(0.0, size.number())));
    const std::string mode = initial.at("mode").string("default");
    selectComboText(icMode_, mode);
    setHierarchyCounts(static_cast<std::size_t>(std::max(1.0, initial.at("count").number(1.0))),
        static_cast<std::size_t>(std::max(1.0, initial.at("clusters").number(1.0))));
    setJson(seed_, initial.at("seed"));
    setJson(icData_, mode == "explicit" ? initial.at("values")
        : (mode == "sphere" || mode == "ellipsoid")
            ? initial.at("distribution") : initial.at("ranges"));
    const auto& controller = root.at("controller");
    selectComboText(controller_, controller.at("kind").string("none"));
    previousLaw_ = selectedText(controller_);
    kromDefaultsWanted_ = false;   // the job says what it uses
    controlTab_ = ControlTab::controller;
    if (hasControl()) updateSystemChoices();
    page_ = EditorPage::system;
    updateControllerControls();
    auto settings = controller.at("settings");
    if (selectedText(controller_) == "lqr" && std::holds_alternative<dsl::json::Value::Object>(settings.storage())
        && dsl::json::dump(settings.at("linearization_state")) == dsl::json::dump(controller.at("target").at("state")))
        settings.object().erase("linearization_state");   // follows the target (controlSettings)
    setJson(controllerSettings_, settings);
    loadKoopmanSettings(koopmanSettings_, dsl::json::dump(settings));
    if (!settings.at("Q").isNull()) setNumbers(q_, settings.at("Q"));
    if (!settings.at("R").isNull()) setNumbers(r_, settings.at("R"));
    selectComboText(representation_, settings.at("control_representation").string("exact"));
    if (!settings.at("horizon").isNull()) setJson(horizon_, settings.at("horizon"));
    if (!settings.at("control_limit").isNull()) setNumbers(controlLimit_, settings.at("control_limit"));
    loadCapRamp(settings.at("control_limit_ramp"));
    if (!settings.at("A").isNull()) setJson(lqrA_, settings.at("A"));
    if (!settings.at("B").isNull()) setJson(lqrB_, settings.at("B"));
    const std::string krom = settings.at("krom").string();
    if (!krom.empty()) listKroms();
    for (std::size_t visible = 0; visible < visibleKroms_.size(); ++visible)
        if (registry_->kroms[visibleKroms_[visible]].source == krom) {
            SendMessageW(krom_, CB_SETCURSEL, static_cast<WPARAM>(visible + 1), 0); break;
        }
    target_->load(controller.at("target"));
    estimator_->setSystem(systemConfiguration());
    estimator_->load(root);
    if (selectedText(controller_) == "waveform") updateWaveformControls();
    updatePanelPageVisibility();
    execution_.load(dsl::json::dump(solver));   // each system keeps its own method and tolerances
    if (includeCampaign) campaign_ = dsl::json::dump(root.at("campaign"));
    preflight_ = dsl::json::dump(root.at("preflight"));
    archiveDataRole_ = root.at("archive").at("data_role").string("free");
    updateParameterSummaries();
}

}  // namespace dsl::compute
