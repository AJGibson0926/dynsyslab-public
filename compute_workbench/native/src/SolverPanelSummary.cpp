#include "dynsyslab_compute/SolverPanel.hpp"
#include "EstimatorPage.hpp"

#include "SystemSpectrum.hpp"
#include "SystemTray.hpp"
#include "ClusterToolStrip.hpp"
#include "InputMapPane.hpp"
#include "TargetEditor.hpp"
#include "dynsyslab_viewer/PointBoard.hpp"
#include "dynsyslab_viewer/PointBoardStructures.hpp"
#include "dynsyslab_compute/SolveJobModel.hpp"
#include "dynsyslab_compute/PanelCommon.hpp"
#include "dynsyslab_compute/ScientificParameterGrid.hpp"
#include "dynsyslab_viewer/Json.hpp"

#include <dynsyslab/core/PDE.hpp>
#include <dynsyslab/core/PlaneStructures.hpp>
#include <dynsyslab/workflow/SystemResolution.hpp>
#include <dynsyslab/workflow/CurveCluster.hpp>
#include <dynsyslab/workflow/Solve.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <numeric>
#include <stdexcept>
#include <thread>
#include <utility>

namespace dsl::compute {

struct SolverInspection {
    std::string key;
    std::vector<std::string> labels;
    std::vector<double> defaults;
    dynsyslab::workflow::ResolvedSystemDefinition resolved;
    std::wstring error;
    std::wstring initialError;
    dsl::PointSet generated;
};

SolverPanel::SolverPanel() : clusterTools_(std::make_unique<ClusterToolStrip>()), tray_(std::make_unique<SystemTray>()), target_(std::make_unique<TargetEditor>()), inputMap_(std::make_unique<InputMapPane>()), estimator_(std::make_unique<EstimatorPage>()), systemSpectrum_(std::make_unique<SystemSpectrum>()) {}
SolverPanel::~SolverPanel() = default;

bool SolverPanel::spectrumKnown() const {
    return systemChosen_ && registry_ && systemIndex() < registry_->systems.size()
        && knownSpectrum(registry_->systems[systemIndex()].name);
}

// The edited system: its preset and the parameters changed from it.
dynsyslab::core::SystemConfiguration SolverPanel::systemConfiguration() const {
    const auto& definition = registry_->systems[systemIndex()];
    const auto index = static_cast<int>(SendMessageW(preset_, CB_GETCURSEL, 0, 0));
    dynsyslab::core::SystemConfiguration result;
    result.identifier = definition.name;
    if (index > 0 && static_cast<std::size_t>(index - 1) < definition.presets.size())
        result.preset = definition.presets[static_cast<std::size_t>(index - 1)].key;
    const auto overrides = dsl::json::parse(jsonObject(utf8Text(parameters_)));   // outlives the loop over it
    for (const auto& [name, value] : overrides.object())
        if (std::holds_alternative<double>(value.storage())) result.parameters[name] = value.number();
    return result;
}

void SolverPanel::updateSpectrum() {
    try {
        const auto system = systemConfiguration();
        std::string key = system.identifier + '\n' + system.preset;
        for (const auto& [name, value] : system.parameters) key += '\n' + name + '=' + dsl::json::dump(value);
        spectrumPanel_.show(key, [system, library = systemSpectrum_.get()] { return library->load(system); },
            [system](const std::filesystem::path& archives) { return SystemSpectrum::save(system, archives); });
    } catch (const std::exception&) {}   // parameters being typed: the next edit asks again
}

void SolverPanel::updateParameterSummaries() {
    if (!systemChosen_) {
        inspectionKey_.clear();
        inspection_.reset();
        nextInspection_ = {};
        return;
    }
    if (!registry_ || systemIndex() >= registry_->systems.size()) return;
    const auto& definition = registry_->systems[systemIndex()];
    const auto index = static_cast<int>(SendMessageW(preset_, CB_GETCURSEL, 0, 0));
    dynsyslab::core::SystemConfiguration requested;
    requested.identifier = definition.name;
    if (index > 0 && static_cast<std::size_t>(index - 1) < definition.presets.size())
        requested.preset = definition.presets[static_cast<std::size_t>(index - 1)].key;
    if (editorVisible_ && page_ == EditorPage::spectrum) updateSpectrum();
    const auto overrides = jsonObject(utf8Text(parameters_));
    const auto controlled = hasControl();
    const auto mode = selectedText(icMode_);
    const auto specs = dsl::json::parse(clusterSpecs_).array();
    const bool special = std::any_of(specs.begin(), specs.end(), [](const auto& spec) {
        return !spec.isNull() && spec.at("mode").string() != "curve";   // a drawn cluster's states are in "values" as well
    });
    const auto generatedJob = definition.family == "ode"
        && (special || (mode != "default" && mode != "explicit")) ? jobJson("Initial conditions")
        : std::string{};
    const auto key = requested.identifier + '\n' + requested.preset + '\n' + overrides
        + (controlled ? "\ncontrolled" : "\nfree") + generatedJob;
    if (key == inspectionKey_) {
        if (inspection_) updatePhaseSlices();
        return;
    }
    inspectionKey_ = key;
    inspection_.reset();
    setScientificParameterGridSectionMessage(parameterSummary_, ScientificParameterSection::physical, L"Loading parameters…");
    setScientificParameterGridSectionMessage(parameterSummary_, ScientificParameterSection::derived, L"");
    setScientificParameterGridSectionMessage(parameterSummary_, ScientificParameterSection::dimensionless, L"");
    dsl::setPointBoard(phaseSlices_, {{}, {}, {}, L"Loading initial conditions…", {}});
    const auto family = definition.family;
    nextInspection_ = [key, family, requested = std::move(requested), overrides, controlled, generatedJob]() mutable {
        auto result = std::make_shared<SolverInspection>();
        result->key = key;
        const auto started = std::chrono::steady_clock::now();
        try {
            const auto parameters = dsl::json::parse(overrides);
            for (const auto& entry : parameters.object()) requested.parameters[entry.first] = entry.second.number();
            if (family == "ode") {
                const auto system = dynsyslab::core::createSystem(requested);
                result->resolved = {system->descriptor(), system->configuration(), system->coordinates()};
                result->defaults = controlled ? system->controlledInitialState() : system->initialState();
            } else {
                result->resolved = dynsyslab::workflow::resolveSystemDefinition(requested);
                if (family == "dde")
                    result->defaults = {result->resolved.configuration.parameters.at("history_value")};
                if (family == "pde")
                    result->defaults = dynsyslab::core::heatEquationInitialField(result->resolved.configuration);
            }
            const auto& labels = result->resolved.descriptor.stateLabels;
            for (std::size_t i = 0; i < result->defaults.size(); ++i) {
                result->labels.push_back(i < labels.size() ? labels[i] : "state " + std::to_string(i + 1));
            }
        } catch (const std::exception& error) {
            result->error = dsl::wide(error.what());
        }
        if (result->error.empty() && !generatedJob.empty()) {
            try {
                const auto set = dynsyslab::workflow::resolveOdeInitialConditions(
                    dsl::json::parse(generatedJob));
                result->generated.reserve(set.trajectoryCount);
                for (std::size_t row = 0; row < set.trajectoryCount; ++row) {
                    const auto first = set.values.begin() + row * set.stateDimension;
                    result->generated.emplace_back(first, first + set.stateDimension);
                }
            } catch (const std::exception& error) {
                result->initialError = dsl::wide(error.what());
            }
        }
        if (GetEnvironmentVariableW(L"DYNSYSLAB_PROFILE_SYSTEM_LIBRARY", nullptr, 0)) {
            const auto ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started);
            std::fprintf(stderr, "Solver model load %.2f ms on worker (%s)\n", ms.count(), key.substr(0, key.find('\n')).c_str());
        }
        return result;
    };
    pollSystemInspection();
}

void SolverPanel::pollSystemInspection() {
    using namespace std::chrono_literals;
    pollKrom();
    target_->poll();
    estimator_->poll();
    updateTray();
    if (inspectionTask_.valid()) {
        if (inspectionTask_.wait_for(0ms) != std::future_status::ready) return;
        auto result = inspectionTask_.get();
        if (systemChosen_ && result->key == inspectionKey_) {
            inspection_ = std::move(result);
            if (!inspection_->error.empty()) {
                setScientificParameterGridSectionMessage(parameterSummary_, ScientificParameterSection::physical,
                    L"Unable to resolve parameters: " + inspection_->error);
            } else {
                const auto& resolved = inspection_->resolved;
                setScientificParameterGridSection(parameterSummary_, ScientificParameterSection::physical,
                    resolved.configuration.parameters, resolved.configuration.parameterUnits);
                std::map<std::string, double> groups, derived;
                std::map<std::string, std::string> groupUnits, derivedUnits;
                for (const auto& entry : resolved.configuration.dimensionlessGroups) {
                    const auto unit = resolved.configuration.dimensionlessGroupUnits.find(entry.first);
                    const bool dimensional = unit != resolved.configuration.dimensionlessGroupUnits.end()
                        && !unit->second.empty() && unit->second != "dimensionless";
                    (dimensional ? derived : groups)[entry.first] = entry.second;
                    if (unit != resolved.configuration.dimensionlessGroupUnits.end())
                        (dimensional ? derivedUnits : groupUnits)[entry.first] = unit->second;
                }
                if (!groups.empty()) setScientificParameterGridSection(parameterSummary_,
                    ScientificParameterSection::dimensionless, groups, groupUnits);
                if (!derived.empty()) setScientificParameterGridSection(parameterSummary_,
                    ScientificParameterSection::derived, derived, derivedUnits);
            }
            updatePhaseSlices();
            if (page_ == EditorPage::control && controlTab_ == ControlTab::stability) updateControllerControls();
            target_->refresh();   // its time scale and the start of the run
            if (editorVisible_ && !libraryOpen_ && layoutWidth_ > 0)
                layoutEditor(layoutX_, layoutY_, layoutWidth_, layoutHeight_);
        }
    }
    if (nextInspection_) {
        std::packaged_task<std::shared_ptr<SolverInspection>()> work(std::exchange(nextInspection_, {}));
        inspectionTask_ = work.get_future();
        std::thread(std::move(work)).detach();
    }
}

// The inspection knows how the run's time relates to the system's own (a run stated in seconds).
std::pair<double, double> SolverPanel::modelSpan() const {
    double start = 0, stop = 10;
    try { start = std::stod(utf8Text(start_)); stop = std::stod(utf8Text(stop_)); } catch (const std::exception&) {}
    if (coordinateSystem_ == "dimensional" && inspection_ && inspection_->error.empty() && inspection_->resolved.scaling.physicalTimeAvailable) {
        start = inspection_->resolved.scaling.modelTime(start);
        stop = inspection_->resolved.scaling.modelTime(stop);
    }
    return {start, stop};
}

std::vector<double> SolverPanel::firstInitialState() const {
    if (inspection_ && !inspection_->generated.empty()) return inspection_->generated.front();
    if (selectedText(icMode_) == "explicit") try {
        const auto input = dsl::json::parse(jsonObject(utf8Text(icData_), "[]"));
        const auto& rows = input.array();
        std::vector<double> first;
        if (!rows.empty()) for (const auto& value : rows.front().array().empty() ? rows : rows.front().array()) first.push_back(value.number());
        if (!first.empty()) return first;
    } catch (const std::exception&) {}
    return resolvedInitialState();
}

// Every point a run starts from, for the boards: the states, the points, their clusters and which of them are selected.
dsl::PointBoardContent SolverPanel::startingPoints() const {
    const auto message = [&](std::wstring text) { return dsl::PointBoardContent{{}, {}, {}, std::move(text), {}}; };
    if (!inspection_) return message(L"Loading initial conditions…");
    if (!inspection_->error.empty()) return message(L"Initial conditions are unavailable until the model parameters are valid.");
    if (inspection_->defaults.empty()) return message(L"Use Edit ICs for discrete lattice configurations.");
    const auto mode = selectedText(icMode_);
    const auto& defaults = inspection_->defaults;
    if (!inspection_->initialError.empty()) return message(L"Initial conditions unavailable: " + inspection_->initialError);
    dsl::PointSet points = inspection_->generated;
    const bool generated = !points.empty();
    if (!generated && mode == "explicit") {
        const auto input = dsl::json::parse(jsonObject(utf8Text(icData_), "[]"));
        auto read = [&](const auto& row) {
            if (row.size() != defaults.size()) return;
            std::vector<double> point;
            for (const auto& value : row)
                point.push_back(value.number(std::numeric_limits<double>::quiet_NaN()));
            if (std::all_of(point.begin(), point.end(), [](double value) { return std::isfinite(value); }))
                points.push_back(std::move(point));
        };
        const auto& rows = input.array();
        if (!rows.empty() && rows.front().array().empty()) read(rows);
        else for (const auto& row : rows) read(row.array());
    }
    if (points.empty()) points.push_back(defaults);
    if (!generated && mode == "default") points.assign(trajectoryCount(), defaults);
    std::vector<std::size_t> colors;
    SolveSystemDraft draft{{}, {}, points.size(), clusterCount(), ownClusterSizes()};
    if (std::accumulate(draft.sizes.begin(), draft.sizes.end(), std::size_t(0)) != points.size()) draft.sizes.clear();
    for (std::size_t row = 0; row < points.size(); ++row)
        colors.push_back(clusterOfTrajectory(draft, row));
    std::vector<std::size_t> selected;
    for (std::size_t row = 0; row < points.size(); ++row)
        if ((boardLevel_.kind == SolveNodeKind::cluster && colors[row] == boardLevel_.cluster)
            || (boardLevel_.kind == SolveNodeKind::trajectory && row == boardLevel_.trajectory)) selected.push_back(row);
    return {inspection_->labels, defaults, std::move(points), {}, std::move(colors), true, std::move(selected)};
}

void SolverPanel::updatePhaseSlices() {
    if (!inspection_ || !systemChosen_) return;
    auto content = startingPoints();
    const auto& path = target_->path();
    if (hasControl() && !path.path.empty() && path.path.front().size() == content.axes.size()) {   // what the controller aims at
        content.curve = path;
        content.curve.movable = false;
    }
    dsl::setPointBoard(phaseSlices_, std::move(content));
    updateStructures();
}

// The board's equilibria, separatrices and arrows come from the core, for the system as resolved (an undriven one: the source
// zeroes the driver). The board asks for them by the window it shows; nothing for a system without a vector field.
void SolverPanel::updateStructures() {
    const bool field = inspection_ && inspection_->error.empty() && clusterDrawable();
    if (!field) { dsl::setPointBoardStructures(phaseSlices_, {}, {}, {}); return; }
    dsl::setPointBoardStructures(phaseSlices_, inspectionKey_, [configuration = inspection_->resolved.configuration](const dynsyslab::core::PlaneStructureRequest& request) {
        return dynsyslab::core::planeStructures(*dynsyslab::core::createSystem(configuration), request);
    }, clusterTools_->structures());
}

void SolverPanel::setBoardLevel(const SolveNodeAddress& level) {
    boardLevel_ = level;
    const auto title = level.kind == SolveNodeKind::cluster ? L"Initial conditions · Cluster " + std::to_wstring(level.cluster + 1)
        : level.kind == SolveNodeKind::trajectory ? L"Initial conditions · Trajectory " + std::to_wstring(level.trajectory + 1)
        : std::wstring(L"Initial conditions");
    if (windowText(phaseHeading_) != title) SetWindowTextW(phaseHeading_, title.c_str());
    updatePhaseSlices();
}

void SolverPanel::savePhaseInitialStates(const std::vector<std::vector<double>>& points) {
    if (points.empty()) return;
    if (auto sizes = ownClusterSizes(); !sizes.empty() && points.size() != trajectoryCount()) {
        if (points.size() > trajectoryCount()) sizes.back() += points.size() - trajectoryCount();   // a new point is the last
        else {                                                                                     // the first that differs is gone
            const auto before = startingPoints().points;
            std::size_t row = 0;
            while (row < points.size() && row < before.size() && before[row] == points[row]) ++row;
            auto& size = sizes[dynsyslab::workflow::clusterOf(sizes, row)];
            if (--size == 0) {
                sizes.erase(sizes.begin() + (&size - sizes.data()));
                SetWindowTextW(clusters_, std::to_wstring(sizes.size()).c_str());
            }
        }
        clusterSizes_ = std::move(sizes);
    }
    dsl::json::Value::Array rows;
    for (const auto& point : points) {
        dsl::json::Value::Array values;
        for (double value : point) values.emplace_back(value);
        rows.emplace_back(std::move(values));
    }
    SetWindowTextW(icData_, dsl::wide(dsl::json::dump(std::move(rows))).c_str());
    const auto explicitMode = SendMessageW(icMode_, CB_FINDSTRINGEXACT, static_cast<WPARAM>(-1),
        reinterpret_cast<LPARAM>(L"explicit"));
    if (explicitMode != CB_ERR) SendMessageW(icMode_, CB_SETCURSEL, explicitMode, 0);
    // The board edits realized states. Persist the exact edited rows instead
    // of regenerating them from a seed or a per-cluster override on submit.
    clusterSpecs_ = "[]";
    setHierarchyCounts(points.size(), clusterCount());
    updateParameterSummaries();
    clearTrainingPreflight();
    SendMessageW(parent_, WM_COMMAND, MAKEWPARAM(kSolverSystemId, kSolverSystemChanged), 0);
}

void SolverPanel::setParameterOverride(const std::string& key, double value) {
    auto overrides = dsl::json::parse(jsonObject(utf8Text(parameters_)));
    overrides.object()[key] = value;
    SetWindowTextW(parameters_, dsl::wide(dsl::json::dump(overrides)).c_str());
    clearTrainingPreflight();
    updateParameterSummaries();
}

}  // namespace dsl::compute
