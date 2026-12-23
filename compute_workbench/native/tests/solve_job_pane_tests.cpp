#include "dynsyslab_compute/SolveJobPane.hpp"

#include "dynsyslab_viewer/Json.hpp"

#include <commctrl.h>

#include <iostream>
#include <stdexcept>

namespace {
void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}
}

int main() {
    HWND parent = nullptr;
    try {
        INITCOMMONCONTROLSEX controls{sizeof(controls), ICC_TREEVIEW_CLASSES};
        require(InitCommonControlsEx(&controls) != FALSE, "common controls unavailable");
        parent = CreateWindowExW(0, L"STATIC", L"solve-job-pane-test",
            WS_OVERLAPPEDWINDOW, 0, 0, 600, 800, nullptr, nullptr,
            GetModuleHandleW(nullptr), nullptr);
        require(parent != nullptr, "test parent creation failed");
        dsl::theme::Fonts fonts;
        dsl::compute::SolveJobPane pane;
        require(pane.create(parent, fonts, 7777), "solve job pane creation failed");
        const std::string child = R"({
          "schema":"dynsyslab.compute-job/v1","kind":"solve","label":"test",
          "system":{"name":"duffing","preset":null,"parameters":{}},
          "time":{"start":0,"stop":1,"output_step":0.1,"coordinate_system":"automatic"},
          "initial_conditions":{"mode":"default","count":1,"clusters":1,"seed":0,"values":[],"ranges":[]},
          "controller":{"kind":"none","settings":{},"target":{"kind":"constant","state":[0,0]}},
          "campaign":{"enabled":false},"preflight":{"enabled":false},
          "solver":{"method":"RK4"},"archive":{"enabled":true}}
        )";
        pane.reset("Duffing oscillator", child);
        pane.layout(0, 0, 300, 700);
        require(TreeView_GetCount(pane.treeHandle()) == 3,
                "the tree of a batch should contain system/cluster/trajectory");
        require(pane.command(dsl::compute::kAddTrajectoryId),
                "add trajectory command failed");
        require(TreeView_GetCount(pane.treeHandle()) == 4,
                "trajectory was not added to the visible tree");
        require(pane.command(dsl::compute::kAddSystemId),
                "add system command failed");
        const auto selected = pane.selectedSystem();
        require(selected && pane.system(*selected)->jobJson.empty(),
                "new system was not selected as an unconfigured draft");
        pane.updateSystem(*selected, "RPE", child, 2, 1);
        const auto encoded = dsl::json::parse(pane.jobJson());
        require(encoded.at("kind").string() == "solve_set",
                "pane did not encode a solve_set job");
        require(encoded.at("batches").array()[0].at("systems").array().size() == 2,
                "pane lost a configured system");
        const auto expansion = pane.appendBatch("KROM training-domain expansion",
            "Duffing oscillator", child, 12, 1);
        require(expansion.batch == 1 && expansion.system == 0
            && pane.system(expansion)->trajectories == 12,
            "KROM training-domain handoff did not append a configured Batch");
        const auto expanded = dsl::json::parse(pane.jobJson());
        require(expanded.at("batches").array().size() == 2
            && expanded.at("batches").array()[1].at("label").string()
                == "KROM training-domain expansion",
            "appended training Batch was not retained in the proposed job");

        // The batches are tabs: one shows its own systems, a new one starts with a system to choose, and one given up goes.
        require(GetDlgItem(parent, dsl::compute::kBatchTabFirstId + 1) && pane.batchTabActive(dsl::compute::kBatchTabFirstId + 1),
            "the appended batch has its tab in front");
        pane.showBatch(0);
        require(pane.batchTabActive(dsl::compute::kBatchTabFirstId) && pane.selectedSystem()->batch == 0, "a tab shows its batch");
        require(pane.command(dsl::compute::kAddBatchId) && pane.batches().size() == 3 && pane.selectedSystem()->batch == 2
            && TreeView_GetCount(pane.treeHandle()) == 1, "Batch+ opens a new batch with a system to choose");
        require(dsl::json::parse(pane.jobJson()).at("batches").array().size() == 2, "a batch without a system is not in the job");
        pane.showBatch(1);
        pane.dropUnconfigured();
        require(pane.batches().size() == 2, "a new batch that is left goes");
        pane.removeBatch(0);
        require(pane.batches().size() == 1 && pane.batches().front().label == "KROM training-domain expansion", "a batch is removed by its tab");

        // Closing a system's tab: the one shown stays, and the next takes the place of one closed while shown.
        pane.reset("A", child);
        for (const char* name : {"B", "C"}) {
            require(pane.command(dsl::compute::kAddSystemId), "another system");
            pane.updateSystem(*pane.selectedSystem(), name, child, 1, 1);
        }
        pane.rememberTray({0, 2}, true);
        pane.removeSystem({0, 0});
        require(pane.batches()[0].systems.size() == 2 && pane.selectedSystem()->system == 1 && pane.system({0, 1})->label == "C"
            && pane.system({0, 1})->bifurcations && !pane.system({0, 0})->bifurcations, "another system closed, and each keeps its own tab");
        pane.removeSystem({0, 1});
        require(pane.batches()[0].systems.size() == 1 && pane.selectedSystem()->system == 0 && pane.system({0, 0})->label == "B", "the shown system closed");
        pane.removeSystem({0, 0});
        require(pane.batches()[0].systems.size() == 1 && pane.system({0, 0})->jobJson.empty(), "the last one closed leaves one to choose");

        pane.reset("Duffing oscillator", child);
        pane.updateSystem(*pane.firstSystem(), "Duffing oscillator", child, 12000, 7500);
        const HWND tree = pane.treeHandle();
        const HTREEITEM system = TreeView_GetRoot(tree);
        require(TreeView_GetCount(tree) == 80,
                "large draft should show only its initial cluster ranges");
        HTREEITEM page = TreeView_GetChild(tree, system);
        while (const auto next = TreeView_GetNextSibling(tree, page)) page = next;
        pane.expandTreeItem(page);
        TreeView_Expand(tree, page, TVE_EXPAND);
        HTREEITEM cluster = TreeView_GetChild(tree, page);
        require(cluster != nullptr && TreeView_GetCount(tree) == 92,
                "expanding a cluster range should materialize only that range");
        while (const auto next = TreeView_GetNextSibling(tree, cluster)) cluster = next;
        pane.expandTreeItem(cluster);
        TreeView_Expand(tree, cluster, TVE_EXPAND);
        HTREEITEM trajectory = TreeView_GetChild(tree, cluster);
        require(trajectory != nullptr, "expanded cluster should contain its trajectories");
        while (const auto next = TreeView_GetNextSibling(tree, trajectory)) trajectory = next;
        TreeView_SelectItem(tree, trajectory);
        const auto last = pane.selectedNode();
        require(last && last->kind == dsl::compute::SolveNodeKind::trajectory
            && last->cluster == 7499 && last->trajectory == 11999,
            "last lazy trajectory should preserve the original scientific indices");
        const auto counts = dsl::json::parse(pane.jobJson()).at("batches")
            .array()[0].at("systems").array()[0].at("initial_conditions");
        require(counts.at("count").number() == 12000 && counts.at("clusters").number() == 7500,
                "lazy display must preserve full planned counts");
        DestroyWindow(parent);
        std::cout << "dynsyslab_solve_job_pane_tests: PASS\n";
        return 0;
    } catch (const std::exception& error) {
        if (parent) DestroyWindow(parent);
        std::cerr << "dynsyslab_solve_job_pane_tests: FAIL: " << error.what() << '\n';
        return 1;
    }
}
