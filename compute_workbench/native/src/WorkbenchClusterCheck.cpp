// The window check of the cluster tools (dynsyslab --background-check): clusters drawn on the Solver's board with the mouse, each stage in a
// picture, and the tree and the job they end in.
#include "dynsyslab_compute/Workbench.hpp"

#include "ClusterToolStrip.hpp"
#include "dynsyslab_compute/PanelCommon.hpp"
#include "dynsyslab_viewer/Json.hpp"
#include "dynsyslab_viewer/PointBoard.hpp"

#include <dynsyslab/workflow/CurveCluster.hpp>
#include <dynsyslab/workflow/Solve.hpp>

namespace dsl::compute {

bool Workbench::checkClusterDrawing() {
    const auto board = GetDlgItem(window_, kSolverPhaseSlicesId);
    auto& tools = solver_.clusterTools();
    const auto press = [&](int id) { SendMessageW(window_, WM_COMMAND, MAKEWPARAM(id, BN_CLICKED), 0); };
    const auto load = [&] { for (int attempt = 0; attempt < 60; ++attempt) { solver_.pollSystemInspection(); Sleep(10); } };
    RECT area{};
    const auto send = [&](UINT message, POINT p) { SendMessageW(board, message, message == WM_LBUTTONDOWN ? MK_LBUTTON : 0, MAKELPARAM(p.x, p.y)); };
    const auto move = [&](double x, double y) {   // parts of the first plot, which is as wide as the board is high
        GetClientRect(board, &area);
        const int side = std::min(area.right, area.bottom);
        const POINT p{LONG(side * x), LONG(side * y)};
        send(WM_MOUSEMOVE, p);
        return p;
    };
    const auto click = [&](double x, double y) { const auto p = move(x, y); send(WM_LBUTTONDOWN, p); send(WM_LBUTTONUP, p); };
    const auto tilt = [&] { for (int frame = 0; frame < 40; ++frame) SendMessageW(board, WM_TIMER, 2, 0); };
    const auto job = [&] { storeActiveSolve(); return dsl::json::parse(solver_.jobJson("cluster QA")); };
    const auto sizes = [&] {
        std::vector<std::size_t> out;
        const auto& system = *solveJobs_.system(*solveJobs_.selectedSystem());
        for (std::size_t k = 0; k < system.clusters; ++k) out.push_back(firstClusterTrajectory(system, k + 1) - firstClusterTrajectory(system, k));
        return out;
    };
    load();
    const auto before = sizes();

    // A uniform circle, with the ellipse's button tried first; the cluster comes only with the last click.
    press(kSolverClusterToolsId + 2); press(kSolverClusterToolsId + 1); press(kSolverClusterToolsId + 4);
    press(kAddClusterId);
    if (!tools.drawing() || dsl::clusterDrawingStage(board) != dsl::ClusterStage::centre) return false;
    click(0.45, 0.45);
    move(0.62, 0.36);
    saveBackgroundSnapshot(L"solver-cluster-shape.png");
    click(0.62, 0.36);
    tilt();
    saveBackgroundSnapshot(L"solver-cluster-uniform.png");
    if (sizes() != before || !tools.drawing()) return false;
    click(0.5, 0.5);
    if (tools.drawing()) return false;
    load();
    auto wanted = before;
    wanted.push_back(20);
    if (sizes() != wanted) return false;
    saveBackgroundSnapshot(L"solver-cluster-added.png");

    // A Gaussian along a star, left with Escape once, then finished.
    press(kSolverClusterToolsId + 3); press(kSolverClusterToolsId + 5);
    const auto star = [&] {
        press(kAddClusterId);
        click(0.5, 0.5); click(0.68, 0.4);
        tilt();
        move(0.6, 0.62);
        saveBackgroundSnapshot(L"solver-cluster-mean.png");
        click(0.6, 0.62);
        move(0.66, 0.55);
        saveBackgroundSnapshot(L"solver-cluster-deviation.png");
    };
    star();
    SendMessageW(board, WM_KEYDOWN, VK_ESCAPE, 0);
    if (tools.drawing() || sizes() != wanted) return false;
    star();
    click(0.66, 0.55);
    load();
    wanted.push_back(20);
    const auto with = job();
    const auto& initial = with.at("initial_conditions");
    if (sizes() != wanted || initial.at("cluster_specs").array().back().at("distribution").string() != "gaussian") return false;
    saveBackgroundSnapshot(L"solver-cluster-gaussian.png");
    // What the job solves is what the board shows: the curve's own states, at the end of the list.
    const auto set = dynsyslab::workflow::resolveOdeInitialConditions(with);
    const auto& rows = initial.at("values").array();
    if (set.trajectoryCount != rows.size()) return false;
    for (std::size_t row = 0; row < rows.size(); ++row) for (std::size_t k = 0; k < set.stateDimension; ++k)
        if (std::abs(set.values[row * set.stateDimension + k] - rows[row].array()[k].number()) > 1e-12 * (1 + std::abs(set.values[row * set.stateDimension + k]))) return false;

    // One more trajectory in it, then one less, then the first drawn cluster goes: the others keep their sizes and states.
    const auto system = *solveJobs_.selectedSystem();
    solveJobs_.select({SolveNodeKind::cluster, system.batch, system.system, wanted.size() - 1, 0});
    selectSolveNode();
    press(kAddTrajectoryId);
    ++wanted.back();
    if (sizes() != wanted) return false;
    press(kRemoveSolveNodeId);
    --wanted.back();
    if (sizes() != wanted) return false;
    solveJobs_.select({SolveNodeKind::cluster, system.batch, system.system, before.size(), 0});
    selectSolveNode();
    press(kRemoveSolveNodeId);
    wanted.erase(wanted.begin() + std::ptrdiff_t(before.size()));
    if (sizes() != wanted) return false;
    const auto after = job();
    const auto& kept = after.at("initial_conditions").at("values").array();
    if (kept.size() != rows.size() - 20 || dsl::json::dump(kept.back()) != dsl::json::dump(rows.back())) return false;
    solveJobs_.select({SolveNodeKind::system, system.batch, system.system, 0, 0});
    selectSolveNode();
    load();
    return true;
}

}  // namespace dsl::compute
