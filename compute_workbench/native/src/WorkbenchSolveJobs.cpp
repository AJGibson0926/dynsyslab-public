#include "dynsyslab_compute/Workbench.hpp"

#include "SystemTray.hpp"
#include "dynsyslab_compute/PanelCommon.hpp"
#include "dynsyslab_viewer/RedrawHold.hpp"

#include <algorithm>
#include <limits>

namespace dsl::compute {

void Workbench::storeActiveSolve() {
    if (!activeSolveSystem_) return;
    const auto* draft = solveJobs_.system(*activeSolveSystem_);
    if (!draft) { activeSolveSystem_.reset(); return; }
    const std::string label = solveJobs_.jobName().empty()
        ? "New Job" : solveJobs_.jobName();
    solveJobs_.rememberTray(*activeSolveSystem_, solver_.tray().tab() == SystemTray::Tab::bifurcations);
    const bool configured = solver_.systemConfigured();
    solveJobs_.updateSystem(*activeSolveSystem_, configured ? solver_.systemLabel() : "Choose a system",
        configured ? solver_.jobJson(label) : std::string{}, solver_.trajectoryCount(), solver_.clusterCount(), solver_.ownClusterSizes());
}

void Workbench::selectSolveNode(bool clusterGenerator) {
    if (page_ != AppPage::solver) return;
    const dsl::RedrawHold hold(window_);
    storeActiveSolve();
    const auto node = solveJobs_.selectedNode();
    if (!node) return;
    const bool libraryWasVisible = solver_.systemLibraryVisible();
    const auto selected = solveJobs_.selectedSystem();
    if (selected && (!activeSolveSystem_ || *activeSolveSystem_ != *selected)) {
        const auto* draft = solveJobs_.system(*selected);
        if (!draft) return;
        if (draft->jobJson.empty()) solver_.resetToSystem(
            std::numeric_limits<std::size_t>::max(), false);
        else { knowKrom(draft->jobJson); solver_.loadJobJson(draft->jobJson, false); }
        solver_.setHierarchyCounts(draft->trajectories, draft->clusters);
        solver_.tray().restore(draft->bifurcations ? SystemTray::Tab::bifurcations : SystemTray::Tab::preview);
        activeSolveSystem_ = selected;
        // Persist hierarchy counts and normalize any per-cluster IC specs before
        // a newly added Cluster is previewed.
        storeActiveSolve();
    }
    if (node->kind != SolveNodeKind::batch && !clusterGenerator) {
        // A cluster or a trajectory stays on the system's page: the board shows it, and Ctrl works on it.
        solveContext_.show(false); solver_.setBoardLevel(*node); solver_.showEditor(true);
        if (solver_.systemConfigured()) SetWindowTextW(status_, node->kind == SolveNodeKind::system
            ? (L"Editing proposed System: " + dsl::wide(solver_.systemLabel())).c_str()
            : L"Ctrl + drag moves the selected initial conditions, Shift + wheel spreads them, Ctrl + Alt + drag rotates them");
        else SetWindowTextW(status_, L"Choose a dynamical system from the library.");
    } else {
        solver_.showEditor(false);
        const auto* batch = solveJobs_.batch(node->batch);
        const auto* draft = selected ? solveJobs_.system(*selected) : nullptr;
        solveContext_.setSelection(*node,batch,draft,solveJobs_.jobName());
        solveContext_.show(true);
        const wchar_t* level=node->kind==SolveNodeKind::batch?L"Batch"
            :L"Cluster";
        SetWindowTextW(status_,(std::wstring(L"Inspecting proposed ")+level).c_str());
    }
    if (solver_.systemLibraryVisible()) {
        const auto& batches = solveJobs_.batches();
        solver_.allowLibraryCancel(std::any_of(batches.begin(), batches.end(), [](const auto& batch) {
            return std::any_of(batch.systems.begin(), batch.systems.end(), [](const auto& system) { return !system.jobJson.empty(); }); }));
    }
    layout();
    if (!libraryWasVisible && solver_.systemLibraryVisible()) solver_.focusSystem();
}

void Workbench::editSolveTree(int id) {
    if (!solverActive_) return;
    storeActiveSolve();
    if (!solveJobs_.command(id)) {
        SetWindowTextW(status_, L"Select the appropriate parent node for that operation");
        return;
    }
    activeSolveSystem_.reset();
    selectSolveNode();
}

void Workbench::applyClusterInitialConditions(bool stay) {
    if (!solverActive_) return;
    const auto address = solveJobs_.selectedSystem();
    const auto node = solveJobs_.selectedNode();
    if (!address || !node || node->kind != SolveNodeKind::cluster) return;
    const auto* current = solveJobs_.system(*address);
    if (!current) return;
    const std::string label = current->label;
    const std::size_t clusters = current->clusters;
    try {
        const auto updated = solveContext_.applyClusterConfiguration();
        if (!updated) return;
        const auto trajectories = static_cast<std::size_t>(dsl::json::parse(*updated)
            .at("initial_conditions").at("count").number(static_cast<double>(current->trajectories)));
        solver_.loadJobJson(*updated, false);
        solver_.setHierarchyCounts(trajectories, clusters);
        solveJobs_.updateSystem(*address, label, *updated, trajectories, clusters, solver_.ownClusterSizes());
        activeSolveSystem_ = address;
        selectSolveNode(stay);
        SetWindowTextW(status_, L"Cluster IC generator updated in the proposed job");
    } catch (const std::exception& error) {
        SetWindowTextW(output_, dsl::wide(error.what()).c_str());
        SetWindowTextW(status_, L"Cluster IC configuration is invalid");
        MessageBoxW(window_, dsl::wide(error.what()).c_str(),
            L"Initial-condition generator", MB_OK | MB_ICONERROR);
    }
}

std::string Workbench::activeJobJson() {
    if (!solverActive_) return post_.jobJson();
    storeActiveSolve();
    return solver_.applyCampaign(solveJobs_.jobJson());
}

void Workbench::openKromTrainingDomainPlanner() {
    if (taskActive_) return;
    if (!solver_.prepareKromTrainingDomainExpansion(post_.source())) return;
    const std::string label = solveJobs_.jobName().empty()
        ? "New Job" : solveJobs_.jobName();
    activeSolveSystem_ = solveJobs_.appendBatch(
        "KROM training-domain expansion", solver_.systemLabel(),
        solver_.jobJson(label), solver_.trajectoryCount(),
        solver_.clusterCount(), solver_.ownClusterSizes());
    setTab(true);
    SetWindowTextW(status_,
        L"Prepared a new free-training solve for KROM domain expansion");
}

}  // namespace dsl::compute
