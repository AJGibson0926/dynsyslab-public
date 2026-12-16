// "+ Cluster": a cluster drawn on the initial-condition board (ClusterDrawing.hpp) and added to the proposed job
// (workflow/CurveCluster.hpp).
#include "dynsyslab_compute/SolverPanel.hpp"

#include "ClusterToolStrip.hpp"
#include "dynsyslab_compute/PanelCommon.hpp"
#include "dynsyslab_compute/SolveJobPane.hpp"
#include "dynsyslab_viewer/Json.hpp"

#include <dynsyslab/workflow/CurveCluster.hpp>

#include <algorithm>
#include <stdexcept>

namespace dsl::compute {

bool SolverPanel::clusterDrawable() const {
    if (!systemChosen_ || !registry_ || systemIndex() >= registry_->systems.size()) return false;
    const auto& system = registry_->systems[systemIndex()];
    return system.family == "ode" && system.stateDimension > 1;
}

bool SolverPanel::drawCluster() {
    if (clusterTools_->drawing()) { dsl::cancelClusterDrawing(phaseSlices_); return true; }
    if (!editorVisible_ || libraryOpen_ || !clusterDrawable()) return false;
    if (page_ != EditorPage::system) showPage(EditorPage::system);
    const auto redraw = [this] { InvalidateRect(addCluster_, nullptr, FALSE); };
    return dsl::beginClusterDrawing(phaseSlices_, clusterTools_->tool(), {
        [this, redraw](const dynsyslab::core::CurveSpecification& curve, std::size_t x, std::size_t y) {
            clusterTools_->setStage(dsl::ClusterStage::none);
            redraw();
            acceptCluster(curve, x, y);
        },
        [this, redraw] { clusterTools_->setStage(dsl::ClusterStage::none); redraw(); },
        [this, redraw](dsl::ClusterStage stage) { clusterTools_->setStage(stage); redraw(); }});
}

void SolverPanel::acceptCluster(const dynsyslab::core::CurveSpecification& curve, std::size_t xState, std::size_t yState) {
    try {
        const auto board = startingPoints();
        if (!board.message.empty()) throw std::runtime_error("the initial conditions are still loading");
        auto job = dsl::json::parse(jobJson("Cluster"));
        auto& initial = job.at("initial_conditions");
        // The counts of an explicit list are those of its rows.
        if (board.points.size() != trajectoryCount()) initial.object().erase("cluster_sizes");
        dynsyslab::workflow::CurveCluster cluster;
        cluster.curve = curve;
        cluster.states = {xState, yState};
        cluster.center = board.reference;
        cluster.center.at(xState) = curve.center[0];
        cluster.center.at(yState) = curve.center[1];
        cluster.seed = std::uint64_t(std::max(0.0, dsl::json::parse(jsonObject(utf8Text(seed_), "0")).number(0))) + clusterCount();   // another for each
        dynsyslab::workflow::addCurveCluster(initial, board.points, cluster, clusterTools_->points());
        const auto& changed = std::as_const(initial);
        SendMessageW(icMode_, CB_SETCURSEL, SendMessageW(icMode_, CB_FINDSTRINGEXACT, static_cast<WPARAM>(-1), reinterpret_cast<LPARAM>(L"explicit")), 0);
        SetWindowTextW(icData_, dsl::wide(dsl::json::dump(changed.at("values"))).c_str());
        clusterSpecs_ = dsl::json::dump(changed.at("cluster_specs"));
        clusterSizes_.clear();
        for (const auto& size : changed.at("cluster_sizes").array()) clusterSizes_.push_back(std::size_t(size.number()));
        setHierarchyCounts(std::size_t(changed.at("count").number()), clusterSizes_.size());
    } catch (const std::exception& error) {
        MessageBoxW(parent_, dsl::wide(error.what()).c_str(), L"+ Cluster", MB_OK | MB_ICONERROR);
        return;
    }
    clearTrainingPreflight();
    boardLevel_.kind = SolveNodeKind::cluster;   // the new one, as if it had been clicked in the tree
    boardLevel_.cluster = clusterSizes_.size() - 1;
    boardLevel_.trajectory = 0;
    updateParameterSummaries();
    SendMessageW(parent_, WM_COMMAND, MAKEWPARAM(kSolverSystemId, kSolverSystemChanged), 0);
    SendMessageW(parent_, WM_COMMAND, MAKEWPARAM(kSolverSystemId, kSolverLevelChosen), 0);
}

}  // namespace dsl::compute
