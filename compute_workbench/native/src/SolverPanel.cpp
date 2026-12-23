#include "dynsyslab_compute/SolverPanel.hpp"

#include "KoopmanSettingsPane.hpp"
#include "EstimatorPage.hpp"
#include "SystemLibraryPanel.hpp"
#include "ClusterToolStrip.hpp"
#include "SystemTray.hpp"
#include "InputMapPane.hpp"
#include "TargetEditor.hpp"
#include "dynsyslab_viewer/PointBoard.hpp"
#include "dynsyslab_compute/PanelCommon.hpp"
#include "dynsyslab_compute/SolveJobPane.hpp"
#include "dynsyslab_compute/ScientificParameterGrid.hpp"
#include "dynsyslab_compute/JobCampaign.hpp"
#include "dynsyslab_compute/WaveformPreview.hpp"
#include "SettingsMerge.hpp"
#include "CampaignDialog.hpp"
#include "InitialConditionDialog.hpp"
#include "LatticeInitialConditionDialog.hpp"
#include "KromTrainingDialog.hpp"
#include "dynsyslab_viewer/Json.hpp"

#include <dynsyslab/core/PDE.hpp>
#include <dynsyslab/core/DimensionalSystem.hpp>
#include <dynsyslab/core/System.hpp>
#include <dynsyslab/workflow/SystemResolution.hpp>

#include <algorithm>
#include <utility>
#include <cctype>
#include <sstream>
#include <stdexcept>
#include <variant>

namespace dsl::compute {

namespace {
int choice(HWND combo) { return static_cast<int>(SendMessageW(combo, CB_GETCURSEL, 0, 0)); }
std::string lower(std::string value){std::transform(value.begin(),value.end(),value.begin(),
    [](unsigned char item){return static_cast<char>(std::tolower(item));});return value;}
void selectText(HWND combo,const std::string& value){const auto wide=dsl::wide(value);
    const auto index=SendMessageW(combo,CB_FINDSTRINGEXACT,static_cast<WPARAM>(-1),reinterpret_cast<LPARAM>(wide.c_str()));
    if(index!=CB_ERR)SendMessageW(combo,CB_SETCURSEL,index,0);}
std::string arrayLiteral(std::string value,const char* fallback="[]"){
    const auto begin=value.find_first_not_of(" \t\r\n");if(begin==std::string::npos)return fallback;
    if(value[begin]!='[')value='['+value+']';const auto parsed=dsl::json::parse(value);
    if(!std::holds_alternative<dsl::json::Value::Array>(parsed.storage()))
        throw std::invalid_argument("Expected a comma-separated list of values.");
    return dsl::json::dump(parsed);}
}

bool SolverPanel::create(HWND parent, const dsl::theme::Fonts& fonts, const Registry* registry) {
    registry_ = registry; parent_ = parent; fonts_ = &fonts;
    auto caption = [&](const wchar_t* value) { HWND result = makeLabel(parent, value, fonts.caption); labels_.push_back(result); add(result); return result; };
    auto mathCaption = [&](const wchar_t* value) {
        HWND result = makeMathLabel(parent, value, fonts.body);
        labels_.push_back(result); add(result); return result;
    };
    auto section = [&](const wchar_t* value) {
        HWND result = makeLabel(parent, value, fonts.heading); add(result); return result;
    };
    auto separator = [&]() {
        HWND result = CreateWindowExW(0, L"STATIC", L"", WS_CHILD | SS_ETCHEDHORZ,
            0, 0, 0, 0, parent, nullptr, GetModuleHandleW(nullptr), nullptr);
        add(result); return result;
    };
    systemSeparator_ = separator(); controllerSeparator_ = separator();
    systemPage_ = makeButton(parent, kSolverSystemPageId, L"System", fonts.caption);
    spectrumPage_ = makeButton(parent, kSolverSpectrumPageId, L"Koopman spectrum", fonts.caption);
    controlPage_ = makeButton(parent, kSolverControlPageId, L"Control+", fonts.caption);
    estimatorPage_ = makeButton(parent, kSolverEstimatorPageId, L"Estimator+", fonts.caption);
    add(systemPage_); add(spectrumPage_); add(controlPage_); add(estimatorPage_);
    if (!estimator_->create(parent, fonts, registry)) return false;
    for (const HWND window : estimator_->windows()) add(window);
    estimator_->setJob([this] { return jobJson("Estimate"); });
    if (!spectrumPanel_.create(parent, fonts)) return false;
    add(spectrumPanel_.handle());
    parameterSummary_ = makeScientificParameterGrid(parent, fonts,
        [this](const std::string& key, double value) { setParameterOverride(key, value); });
    add(parameterSummary_);
    phaseHeading_ = makeLabel(parent, L"Initial conditions", fonts.heading);
    SetWindowLongPtrW(phaseHeading_, GWL_STYLE, GetWindowLongPtrW(phaseHeading_, GWL_STYLE) | SS_ENDELLIPSIS);
    phaseSlices_ = dsl::createPointBoard(parent, fonts,
        [this](const auto& points) { savePhaseInitialStates(points); }, kSolverPhaseSlicesId,
        [this](std::size_t point, bool cluster) {
            boardLevel_.kind = cluster ? SolveNodeKind::cluster : SolveNodeKind::trajectory;
            boardLevel_.trajectory = point;
            boardLevel_.cluster = clusterOfTrajectory({{}, {}, trajectoryCount(), clusterCount(), ownClusterSizes()}, point);
            SendMessageW(parent_, WM_COMMAND, MAKEWPARAM(kSolverSystemId, kSolverLevelChosen), 0);
        });
    if (!phaseHeading_ || !phaseSlices_) return false;
    add(phaseHeading_); add(phaseSlices_);
    caption(L"Job label"); label_ = makeEdit(parent, 0, L"New Job", fonts.body); add(label_);
    addCluster_ = makeButton(parent, kAddClusterId, L"+ Cluster", fonts.body);
    add(addCluster_);
    if (!tray_->create(parent, fonts) || !traySplitter_.create(parent, kSolverTraySplitterId, dsl::VerticalSplitter::Pane::right)) return false;
    add(tray_->handle()); add(traySplitter_.handle());
    if (!clusterTools_->create(parent, fonts, kSolverClusterToolsId, {
            [this](dsl::ClusterTool tool) { dsl::setClusterTool(phaseSlices_, tool); },
            [this] { dsl::cancelClusterDrawing(phaseSlices_); },
            [this] { updateStructures(); }})) return false;
    systemLibrary_ = createSystemLibraryPanel(parent, fonts,
        [this](auto identifier) { acceptSystem(std::move(identifier)); },
        [this] { closeSystemLibrary(); });
    if (!systemLibrary_) return false;
    updateSystemLibrary(systemLibrary_, registry_->systems);
    caption(L"Preset"); preset_ = makeCombo(parent, kSolverPresetId, fonts.body); add(preset_);
    caption(L"Parameter overrides"); parameters_ = makeEdit(parent, 0, L"{}", fonts.mono, true); add(parameters_);
    SendMessageW(parameters_, EM_SETREADONLY, TRUE, 0);
    caption(L"Coordinates");
    for (const auto& [button, id, text] : {std::tuple{&dimensional_, kSolverDimensionalId, L"Dimensional"},
                                           {&dimensionless_, kSolverDimensionlessId, L"Dimensionless"}}) {
        *button = CreateWindowExW(0, L"BUTTON", text, WS_CHILD | WS_TABSTOP | BS_AUTORADIOBUTTON | (button == &dimensional_ ? WS_GROUP : 0),
            0, 0, 0, 0, parent, reinterpret_cast<HMENU>(static_cast<INT_PTR>(id)), GetModuleHandleW(nullptr), nullptr);
        dsl::theme::styleControl(*button, fonts.body);
        add(*button);
    }
    start_ = makeScientificInlineValue(parent, kSolverStartTimeId, L"0", fonts.body); add(start_);
    stop_ = makeScientificInlineValue(parent, kSolverStopTimeId, L"10", fonts.body); add(stop_);
    step_ = makeScientificInlineValue(parent, 0, L"0.01", fonts.body); add(step_);
    pdePartition_ = makeCheck(parent, kSolverPdePartitionId,
        L"PDE partitioning", fonts.body, false); add(pdePartition_);
    pdePartitionShapeLabel_ = makeLabel(parent, L"Partition shape", fonts.caption);
    pdePartitionShape_ = makeInlineValue(parent, 0, L"1", fonts.body);
    pdeGhostWidthLabel_ = makeLabel(parent, L"Ghost width", fonts.caption);
    pdeGhostWidth_ = makeInlineValue(parent, 0, L"1", fonts.body);
    pdeLocalWorkersLabel_ = makeLabel(parent, L"Workers", fonts.caption);
    pdeLocalWorkers_ = makeInlineValue(parent, 0, L"1", fonts.body);
    for (HWND item : {pdePartitionShapeLabel_, pdePartitionShape_,
         pdeGhostWidthLabel_, pdeGhostWidth_, pdeLocalWorkersLabel_,
         pdeLocalWorkers_}) add(item);
    caption(L"IC mode"); icMode_ = makeCombo(parent, kSolverIcModeId, fonts.body); add(icMode_);
    caption(L"Trajectories"); count_ = makeEdit(parent, kSolverTrajectoryCountId, L"1", fonts.body); add(count_);
    caption(L"Clusters"); clusters_ = makeEdit(parent, kSolverClusterCountId, L"1", fonts.body); add(clusters_);
    caption(L"Seed"); seed_ = makeEdit(parent, 0, L"0", fonts.body); add(seed_);
    caption(L"IC values or per-state ranges (JSON)"); icData_ = makeEdit(parent, 0, L"[]", fonts.mono, true); add(icData_);
    icButton_=makeButton(parent,kSolverInitialConditionsId,L"Edit ICs…",fonts.body);add(icButton_);
    caption(L"Controller"); controller_ = makeCombo(parent, kSolverControllerId, fonts.body); add(controller_);
    caption(L"K-ROM"); krom_ = makeCombo(parent, kSolverKromId, fonts.body); add(krom_);
    caption(L"Controller settings (JSON; waveform/pulse physical units are converted when available)");
    controllerSettings_ = makeEdit(parent, 0, L"{}", fonts.mono, true); add(controllerSettings_);
    controllerSettingsButton_=makeButton(parent,kSolverControllerSettingsId,L"Configure…",fonts.body);add(controllerSettingsButton_);
    mathCaption(L"Q"); q_ = makeInlineValue(parent, 0, L"1.0", fonts.mono); add(q_);
    mathCaption(L"R"); r_ = makeInlineValue(parent, 0, L"1.0", fonts.mono); add(r_);
    mathCaption(L"B_{\\psi}"); representation_ = makeCombo(parent, 0, fonts.body); add(representation_);
    mathCaption(L"N"); horizon_ = makeInlineValue(parent, 0, L"20", fonts.body); add(horizon_);
    mathCaption(L"u_{\\max}"); controlLimit_ = makeInlineValue(parent, 0, L"", fonts.mono); add(controlLimit_);
    controlEvaluationLabel_ = makeLabel(parent, L"Evaluation", fonts.caption);
    controlEvaluation_ = makeCombo(parent, kSolverControlEvaluationId, fonts.body);
    controlSampleTimeLabel_ = makeLabel(parent, L"Δt control", fonts.caption);
    controlSampleTime_ = makeInlineValue(parent, 0, L"", fonts.body);
    for (HWND item : {controlEvaluationLabel_, controlEvaluation_,
         controlSampleTimeLabel_, controlSampleTime_}) add(item);
    koopmanSettings_ = createKoopmanSettings(parent, fonts, kSolverKoopmanSettingsId);
    if (!koopmanSettings_) return false;
    add(koopmanSettings_);
    controllerEmpty_ = makeLabel(parent,
        L"Free dynamics: no external control law is attached to this System.",
        fonts.body); add(controllerEmpty_);
    if (!waveformPreview_.create(parent, fonts)) return false;
    add(waveformPreview_.handle());
    waveformCoordinatesLabel_ = caption(L"coordinates");
    waveformCoordinates_ = makeCombo(parent, kSolverWaveformCoordinatesId, fonts.body);
    add(waveformCoordinates_);
    waveformFrequenciesLabel_ = mathCaption(L"f");
    waveformFrequencies_ = makeInlineValue(parent, kSolverWaveformFrequenciesId,
        L"1", fonts.mono); add(waveformFrequencies_);
    waveformAmplitudesLabel_ = mathCaption(L"A");
    waveformAmplitudes_ = makeInlineValue(parent, kSolverWaveformAmplitudesId,
        L"1", fonts.mono); add(waveformAmplitudes_);
    waveformPhasesLabel_ = mathCaption(L"\\varphi");
    waveformPhases_ = makeInlineValue(parent, kSolverWaveformPhasesId,
        L"0", fonts.mono); add(waveformPhases_);
    waveformOffsetLabel_ = mathCaption(L"u_{0}");
    waveformOffset_ = makeInlineValue(parent, kSolverWaveformOffsetId,
        L"0", fonts.mono); add(waveformOffset_);
    waveformAdd_ = makeButton(parent, kSolverWaveformAddId, L"+ tone", fonts.body);
    waveformRemove_ = makeButton(parent, kSolverWaveformRemoveId, L"− last", fonts.body);
    add(waveformAdd_); add(waveformRemove_);
    lqrALabel_ = mathCaption(L"A"); lqrA_ = makeInlineValue(parent, kSolverLqrAId,
        L"", fonts.mono); add(lqrA_);
    lqrBLabel_ = mathCaption(L"B"); lqrB_ = makeInlineValue(parent, kSolverLqrBId,
        L"", fonts.mono); add(lqrB_);
    plan_ = makeButton(parent, kSolverPlanId, L"Plan / validate", fonts.body);
    run_ = makeButton(parent, kSolverRunId, L"Run & archive", fonts.body);
    if (!execution_.create(parent, fonts, {start_, stop_, step_}) || !createControlTabs(fonts) || !createTargetEditor(fonts)) return false;

    setComboItems(icMode_, {"default", "explicit", "uniform", "normal",
                            "sphere", "ellipsoid"});
    setComboItems(controller_, {"none", "waveform", "random_pulse", "pid",
                                "lqr", "sdre", "mpc", "klqr", "kpid", "kmpc"});
    setComboItems(representation_, {"exact", "constant", "bilinear", "history_exact"});
    setComboItems(controlEvaluation_, {"continuous RHS", "sampled"});
    setComboItems(waveformCoordinates_, {"physical", "model / dimensionless"});
    resetToSystem();
    return !controls_.empty();
}

void SolverPanel::setCoordinates(const std::string& system) {
    coordinateSystem_ = system.empty() ? "dimensional" : system;
    SendMessageW(dimensional_, BM_SETCHECK, coordinateSystem_ == "dimensional" ? BST_CHECKED : BST_UNCHECKED, 0);
    SendMessageW(dimensionless_, BM_SETCHECK, coordinateSystem_ == "dimensionless" ? BST_CHECKED : BST_UNCHECKED, 0);
    updateTimeLabels();
}

void SolverPanel::updateTimeLabels() {
    execution_.nameTime(coordinateSystem_ == "dimensionless");
}

void SolverPanel::updatePresets() {
    const auto index = systemIndex(); std::vector<std::string> values{"model default"};
    if (index < registry_->systems.size()) {
        const auto& system = registry_->systems[index];
        setCoordinates(system.preferredCoordinates);
        bothCoordinates_ = false;
        if (system.family == "ode" && system.preferredCoordinates == "dimensionless") try {
            dynsyslab::core::SystemConfiguration named;
            named.identifier = system.name;
            bothCoordinates_ = dynsyslab::core::supportsDimensionalIntegration(*dynsyslab::core::createSystem(named));
        } catch (const std::exception&) {}   // no choice is offered for a model that cannot say
        for (const auto& preset : system.presets) values.push_back(preset.key);
        const bool ode = system.family == "ode";
        EnableWindow(controller_, ode);
        if (!ode) SendMessageW(controller_, CB_SETCURSEL, 0, 0);
        SendMessageW(pdePartition_, BM_SETCHECK, BST_UNCHECKED, 0);
        SetWindowTextW(pdePartitionShape_, L"1");
        SetWindowTextW(pdeGhostWidth_, L"1");
        SetWindowTextW(pdeLocalWorkers_, L"1");
        execution_.resetForFamily(system.family);
        setComboItems(icMode_,system.family=="lattice"
            ?std::vector<std::string>{"default","uniform","explicit"}
            :std::vector<std::string>{"default","explicit","uniform","normal",
                                      "sphere","ellipsoid"});
    }
    setComboItems(preset_, values, 0);
    updateTimeLabels();
    resetTarget();
    if (hasControl()) updateSystemChoices();
    if (!hasControl() && page_ == EditorPage::control) page_ = EditorPage::system;
    updatePanelPageVisibility();
}

// What the archive offers the edited system. The two lists can hold tens of thousands of names, so they are only written
// into their controls when a controller that uses them is shown (listKroms, TargetEditor).
void SolverPanel::updateSystemChoices() {
    const auto index = systemIndex();
    if (index >= registry_->systems.size()) return;
    const auto& system = registry_->systems[index];
    const std::string identifier = lower(system.name), label = lower(system.label);
    const auto compatible = [&](const auto& records) {
        std::vector<std::size_t> result;
        for (std::size_t i = 0; i < records.size(); ++i)
            if (const auto owner = lower(records[i].system); owner.empty() || owner == identifier || owner == label) result.push_back(i);
        return result;
    };
    visibleKroms_ = compatible(registry_->kroms);
    visibleTargetTrajectories_ = compatible(registry_->trajectories);
    kromsListed_ = false;
    SendMessageW(krom_, CB_RESETCONTENT, 0, 0);
    target_->forgetTrajectories();
}

void SolverPanel::listKroms() {
    if (std::exchange(kromsListed_, true)) return;
    std::vector<std::string> labels{"Select compatible KROM"};
    for (const auto i : visibleKroms_) labels.push_back(registry_->kroms[i].label);
    setComboItems(krom_, labels);
}

void SolverPanel::refreshRegistry() {
    inputMap_->forget();   // the archive may hold other runs now
    updateSystemLibrary(systemLibrary_, registry_->systems);
    const auto system = std::find_if(registry_->systems.begin(), registry_->systems.end(),
        [this](const SystemDefinition& value) { return value.name == systemIdentifier_; });
    if (system != registry_->systems.end()) {
        setSystemIndex(static_cast<std::size_t>(system - registry_->systems.begin()));
    } else if (!registry_->systems.empty()) {
        resetToSystem();
        return;
    }
    if (hasControl()) updateSystemChoices();
    updateControllerControls();
}

void SolverPanel::allowLibraryCancel(bool allowed) {
    selectInSystemLibrary(systemLibrary_, {}, allowed);
}

void SolverPanel::closeSystemLibrary() {
    if (!systemChosen_) {   // a new tab that is given up
        SendMessageW(parent_, WM_COMMAND, MAKEWPARAM(kSolverSystemId, kSolverLibraryCancelled), 0);
        return;
    }
    libraryOpen_ = false;
    page_ = EditorPage::system;
    updatePanelPageVisibility();
    if (IsWindowVisible(preset_)) SetFocus(preset_);
    SendMessageW(parent_, WM_COMMAND, MAKEWPARAM(kSolverSystemId, kSolverLibraryChanged), 0);
}

void SolverPanel::acceptSystem(std::string identifier) {
    const auto system = std::find_if(registry_->systems.begin(), registry_->systems.end(),
        [&identifier](const SystemDefinition& value) { return value.name == identifier; });
    if (system == registry_->systems.end()) return;
    const bool changed = !systemChosen_ || systemIdentifier_ != identifier;
    systemChosen_ = true;
    setSystemIndex(static_cast<std::size_t>(system - registry_->systems.begin()));
    if (changed) {
        SetWindowTextW(parameters_, L"{}");
        SetWindowTextW(icData_, L"[]");
        setHierarchyCounts(1, 1);
        clusterSpecs_ = "[]"; clusterSizes_.clear();
        clearTrainingPreflight();
        updatePresets();
        updateParameterSummaries();
    }
    closeSystemLibrary();
    if (changed) SendMessageW(parent_, WM_COMMAND, MAKEWPARAM(kSolverSystemId, kSolverSystemChanged), 0);
}

void SolverPanel::showJobActions(bool visible) {
    ShowWindow(plan_, visible ? SW_SHOW : SW_HIDE);
    ShowWindow(run_, visible ? SW_SHOW : SW_HIDE);
}

void SolverPanel::layoutJobActions(int x, int y, int side, int gap) {
    // Solve, then the window's Stop between (Workbench::layoutActivity), then Propose.
    MoveWindow(run_, x, y, side, side, TRUE);
    MoveWindow(plan_, x + 2 * (side + gap), y, side, side, TRUE);
}

void SolverPanel::command(int id, int notification) {
    if (notification == BN_CLICKED && id == kSolverSystemPageId) { showPage(EditorPage::system); return; }
    if (notification == BN_CLICKED && id == kSolverSpectrumPageId) { showPage(EditorPage::spectrum); return; }
    if (notification == BN_CLICKED && id == kSolverControlPageId) { showPage(EditorPage::control); return; }
    if (notification == BN_CLICKED && id == kSolverEstimatorPageId) { showPage(EditorPage::estimator); return; }
    if (estimator_->command(id, notification)) {
        if (id == kEstimatorKindId && !estimator_->active()) showPage(EditorPage::system);   // "none": the estimator is removed
        else if (id == kEstimatorKindId) updatePanelPageVisibility();
        return;
    }
    if (clusterTools_->command(id, notification) || controlCommand(id, notification)) return;
    if (id == kSolverIcModeId && notification == CBN_SELCHANGE) {
        SetWindowTextW(icData_, L"[]");
        clearTrainingPreflight();
        updateParameterSummaries();
        return;
    }
    if(id==kSolverPresetId&&notification==CBN_SELCHANGE){
        clearTrainingPreflight();updateParameterSummaries();}
    if (notification == BN_CLICKED && (id == kSolverDimensionalId || id == kSolverDimensionlessId))
        setCoordinates(id == kSolverDimensionalId ? "dimensional" : "dimensionless");
    if (id == kSolverKoopmanSettingsId && koopmanLawHasMemory(koopmanSettings_) && selectedText(controlEvaluation_) != "sampled") {
        selectText(controlEvaluation_, "sampled");   // integral action and the PID correction carry a state between samples
        updateControllerControls();
    }
    if (id == kSolverControllerId && notification == CBN_SELCHANGE) {
        changeControllerKind();
        updateParameterSummaries();
    }
    if(id==kSolverControlEvaluationId&&notification==CBN_SELCHANGE)
        updateControllerControls();
    if(id==kSolverWaveformCoordinatesId&&notification==CBN_SELCHANGE)
        updateWaveformSettings();
    if((id==kSolverWaveformFrequenciesId||id==kSolverWaveformAmplitudesId
        ||id==kSolverWaveformPhasesId||id==kSolverWaveformOffsetId)
        &&notification==EN_CHANGE)updateWaveformSettings();
    if(id==kSolverWaveformAddId&&notification==BN_CLICKED)
        adjustWaveformComponents(true);
    if(id==kSolverWaveformRemoveId&&notification==BN_CLICKED)
        adjustWaveformComponents(false);
    if((id==kSolverStartTimeId||id==kSolverStopTimeId)&&notification==EN_CHANGE
        &&selectedText(controller_)=="waveform")updateWaveformControls();
    if(id==kSolverCampaignId&&notification==BN_CLICKED)editCampaign();
    if(id==kSolverInitialConditionsId&&notification==BN_CLICKED)editInitialConditions();
    if(id==kSolverControllerSettingsId&&notification==BN_CLICKED)editControllerSettings();
}

std::vector<std::string> SolverPanel::campaignSuggestions() const {
    std::vector<std::string> result{
        "controller.settings.amplitude","controller.settings.frequency_hz",
        "controller.settings.amplitudes.0","controller.settings.frequencies_hz.0",
        "controller.settings.pulse_duration_seconds","controller.settings.seed",
        "controller.target.state.0","controller.target.state.1",
        "time.stop","time.output_step","solver.rtol","solver.atol",
        "initial_conditions.seed","initial_conditions.count","initial_conditions.clusters"};
    const auto index=systemIndex();
    const int presetIndex=choice(preset_);
    if(index<registry_->systems.size())try{
        const auto& definition=registry_->systems[index];
        dynsyslab::core::SystemConfiguration requested;requested.identifier=definition.name;
        if(presetIndex>0&&static_cast<std::size_t>(presetIndex-1)<definition.presets.size())
            requested.preset=definition.presets[static_cast<std::size_t>(presetIndex-1)].key;
        for(const auto& parameter:dynsyslab::workflow::resolveSystemDefinition(requested).configuration.parameters)
            result.push_back("system.parameters."+parameter.first);
    }catch(...){}
    std::sort(result.begin(),result.end());result.erase(std::unique(result.begin(),result.end()),result.end());return result;
}

void SolverPanel::editCampaign() {
    const auto result=showCampaignDialog(parent_,campaign_,campaignSuggestions(),*fonts_);
    if(result)campaign_=*result;
}

std::vector<double> SolverPanel::resolvedInitialState() const {
    const auto index=systemIndex();
    const int presetIndex=choice(preset_);
    if(index>=registry_->systems.size())return {};
    const auto& definition=registry_->systems[index];
    try{dynsyslab::core::SystemConfiguration requested;requested.identifier=definition.name;
        if(presetIndex>0&&static_cast<std::size_t>(presetIndex-1)<definition.presets.size())requested.preset=definition.presets[static_cast<std::size_t>(presetIndex-1)].key;
        const auto overrides=dsl::json::parse(jsonObject(utf8Text(parameters_)));for(const auto& item:overrides.object())requested.parameters[item.first]=item.second.number();
        const auto system=dynsyslab::core::createSystem(requested);return selectedText(controller_)=="none"?system->initialState():system->controlledInitialState();}
    catch(...){return std::vector<double>(static_cast<std::size_t>(std::max(1,definition.stateDimension)),0.0);}
}

void SolverPanel::editInitialConditions() {
    if (boardLevel_.kind == SolveNodeKind::cluster && clusterCount() > 1) {
        SendMessageW(parent_, WM_COMMAND, MAKEWPARAM(kSolverSystemId, kSolverClusterGenerator), 0);
        return;
    }
    const auto index=systemIndex();if(index>=registry_->systems.size())return;
    const auto& definition=registry_->systems[index];
    std::size_t count=1;try{count=std::max<std::size_t>(1,std::stoull(utf8Text(count_)));}catch(...){}
    if(definition.family=="lattice")try{dynsyslab::core::SystemConfiguration requested;requested.identifier=definition.name;
        const int presetIndex=choice(preset_);if(presetIndex>0&&static_cast<std::size_t>(presetIndex-1)<definition.presets.size())requested.preset=definition.presets[static_cast<std::size_t>(presetIndex-1)].key;
        const auto overrides=dsl::json::parse(jsonObject(utf8Text(parameters_)));for(const auto& item:overrides.object())requested.parameters[item.first]=item.second.number();const auto resolved=dynsyslab::workflow::resolveSystemDefinition(requested).configuration;
        if(selectedText(icMode_)!="explicit"){SetWindowTextW(icData_,L"[]");MessageBoxW(parent_,L"Default/uniform lattice initial conditions are generated from the selected seed by the compiled engine; no explicit site array is required.",L"Lattice initial conditions",MB_OK|MB_ICONINFORMATION);return;}
        const auto result=showLatticeInitialConditionDialog(parent_,resolved.identifier,static_cast<std::size_t>(resolved.parameters.at("size")),static_cast<std::size_t>(resolved.parameters.count("states")?resolved.parameters.at("states"):2.0),count,utf8Text(icData_),*fonts_);if(result)SetWindowTextW(icData_,dsl::wide(*result).c_str());return;
    }catch(const std::exception& error){MessageBoxW(parent_,dsl::wide(error.what()).c_str(),L"Lattice initial conditions",MB_OK|MB_ICONERROR);return;}
    std::vector<std::string> labels;std::vector<double> defaults;
    if(definition.family=="ode"){labels=definition.stateLabels;defaults=resolvedInitialState();}
    else try{dynsyslab::core::SystemConfiguration requested;requested.identifier=definition.name;const int presetIndex=choice(preset_);if(presetIndex>0&&static_cast<std::size_t>(presetIndex-1)<definition.presets.size())requested.preset=definition.presets[static_cast<std::size_t>(presetIndex-1)].key;const auto overrides=dsl::json::parse(jsonObject(utf8Text(parameters_)));for(const auto& item:overrides.object())requested.parameters[item.first]=item.second.number();const auto resolved=dynsyslab::workflow::resolveSystemDefinition(requested).configuration;
        if(definition.family=="dde"){labels={"history(t <= 0)"};defaults={resolved.parameters.at("history_value")};}
        else if(definition.family=="pde"){defaults=dynsyslab::core::heatEquationInitialField(resolved);const auto coordinates=dynsyslab::core::heatEquationCoordinates(resolved);for(std::size_t index=0;index<defaults.size();++index){std::ostringstream name;name<<"u["<<index<<"] @ x="<<coordinates[index];labels.push_back(name.str());}}
    }catch(const std::exception& error){MessageBoxW(parent_,dsl::wide(error.what()).c_str(),L"Initial-condition shape",MB_OK|MB_ICONERROR);return;}
    if(labels.size()!=defaults.size()){labels.clear();for(std::size_t index=0;index<defaults.size();++index)labels.push_back("state_"+std::to_string(index));}
    const auto result=showInitialConditionDialog(parent_,selectedText(icMode_),count,labels,defaults,utf8Text(icData_),*fonts_);
    if(result){SetWindowTextW(icData_,dsl::wide(*result).c_str());clearTrainingPreflight();updateParameterSummaries();}
}

void SolverPanel::clearTrainingPreflight(){preflight_="{\"enabled\":false}";archiveDataRole_="free";
}

bool SolverPanel::prepareKromTrainingDomainExpansion(
    const std::filesystem::path& preferredKrom) {
    std::vector<KromDefinition> compatible = registry_->kroms;
    std::size_t current = 0;
    if (!preferredKrom.empty()) {
        std::error_code requestedError;
        const auto requested = std::filesystem::weakly_canonical(
            preferredKrom, requestedError);
        for (std::size_t index = 0; index < compatible.size(); ++index) {
            std::error_code candidateError;
            const auto candidate = std::filesystem::weakly_canonical(
                std::filesystem::u8path(compatible[index].source), candidateError);
            if (!requestedError && !candidateError && candidate == requested) {
                current = index; break;
            }
        }
    }
    const auto result=showKromTrainingDialog(parent_,compatible,current,*fonts_);
    if(!result)return false;
    for(std::size_t index=0;index<registry_->systems.size();++index)if(registry_->systems[index].name==result->system){systemChosen_=true;libraryOpen_=false;setSystemIndex(index);updatePresets();break;}
    selectText(preset_,result->preset);SetWindowTextW(parameters_,dsl::wide(result->parametersJson).c_str());setCoordinates(result->coordinateSystem);
    SendMessageW(icMode_,CB_SETCURSEL,1,0);SetWindowTextW(count_,std::to_wstring(result->trajectoryCount).c_str());SetWindowTextW(clusters_,L"1");SetWindowTextW(icData_,dsl::wide(result->initialConditionsJson).c_str());
    SendMessageW(controller_,CB_SETCURSEL,0,0);page_=EditorPage::system;
    updatePanelPageVisibility();
    SetWindowTextW(stop_,dsl::wide(result->finalTime).c_str());SetWindowTextW(step_,dsl::wide(result->outputStep).c_str());
    preflight_=result->preflightJson;archiveDataRole_="free_training";
    updateParameterSummaries();return true;}

std::string SolverPanel::solverSettings() const {
    std::vector<std::pair<std::string,std::string>> values{{"control_evaluation",
        selectedText(controlEvaluation_) == "sampled"
            ? "\"sampled\"" : "\"continuous_rhs\""}};
    const std::string sample=utf8Text(controlSampleTime_);
    values.push_back({"control_sample_time",sample.empty()?"null":sample});
    return mergeSettingsObject(execution_.settings(),values);
}

std::string SolverPanel::pdePartitioningSettings() const {
    const auto& system = registry_->systems.at(systemIndex());
    if (system.family != "pde") return "null";
    return std::string{"{\"enabled\":"}
        + (checked(pdePartition_) ? "true" : "false")
        + ",\"partition_shape\":"
        + arrayLiteral(utf8Text(pdePartitionShape_), "[1]")
        + ",\"ghost_width\":" + jsonObject(utf8Text(pdeGhostWidth_), "1")
        + ",\"local_workers\":" + jsonObject(utf8Text(pdeLocalWorkers_), "1")
        + '}';
}

std::string SolverPanel::jobJson(const std::string& label) const {
    const int presetIndex = choice(preset_);
    const auto& system = registry_->systems.at(systemIndex());
    const std::string preset = presetIndex > 0 ? system.presets.at(static_cast<std::size_t>(presetIndex-1)).key : "";
    const std::string mode = selectedText(icMode_); const std::string data = jsonObject(utf8Text(icData_), "[]");
    const int controllerIndex = choice(controller_); const std::string controller = selectedText(controller_);
    const std::string target = targetSettings();
    auto clusterSpecs = dsl::json::parse(clusterSpecs_).array();
    if (!clusterSpecs.empty()) {
        const std::size_t clusters = clusterCount();
        while (clusterSpecs.size() < clusters)
            clusterSpecs.emplace_back();
        clusterSpecs.resize(clusters);
    }
    const std::string clusterSpecsJson = dsl::json::dump(
        dsl::json::Value(std::move(clusterSpecs)));
    std::ostringstream out;
    out << "{\"schema\":\"dynsyslab.compute-job/v1\",\"kind\":\"solve\",\"label\":\"" << jsonEscape(label)
        << "\",\"system\":{\"name\":\"" << jsonEscape(system.name) << "\",\"preset\":"
        << (preset.empty() ? "null" : "\"" + jsonEscape(preset) + "\"") << ",\"parameters\":" << jsonObject(utf8Text(parameters_))
        << ",\"family\":\"" << jsonEscape(system.family)
        << "\",\"pde_partitioning\":" << pdePartitioningSettings()
        << "},\"time\":{\"start\":" << utf8Text(start_) << ",\"stop\":" << utf8Text(stop_)
        << ",\"output_step\":" << utf8Text(step_) << ",\"coordinate_system\":\"" << jsonEscape(coordinateSystem_)
        << "\"},\"initial_conditions\":{\"mode\":\"" << jsonEscape(mode) << "\",\"count\":" << utf8Text(count_)
        << ",\"clusters\":" << utf8Text(clusters_) << ",\"seed\":" << utf8Text(seed_)
        << ",\"values\":" << (mode == "explicit" ? data : "[]")
        << ",\"ranges\":" << (mode == "uniform" || mode == "normal" ? data : "[]")
        << ",\"distribution\":" << (mode == "sphere" || mode == "ellipsoid" ? data : "null")
        << ",\"cluster_specs\":" << clusterSpecsJson;
    if (const auto sizes = ownClusterSizes(); !sizes.empty()) {
        out << ",\"cluster_sizes\":[";
        for (std::size_t k = 0; k < sizes.size(); ++k) out << (k ? "," : "") << sizes[k];
        out << ']';
    }
    out
        << "},\"controller\":{\"kind\":\"" << jsonEscape(controller) << "\",\"settings\":" << controlSettings()
        << ",\"target\":" << target << "},\"campaign\":" << jsonObject(campaign_)
        << ",\"preflight\":" << preflight_ << ",\"solver\":" << solverSettings()
        << ",\"archive\":{\"enabled\":true,\"data_role\":\"" << jsonEscape(archiveDataRole_) << "\"}}";
    (void)controllerIndex; return estimator_->compose(out.str());
}

std::string SolverPanel::applyCampaign(const std::string& jobJson) const {
    return dsl::compute::applyCampaign(jobJson, jsonObject(campaign_));
}

}  // namespace dsl::compute
