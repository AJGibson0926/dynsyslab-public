// "Consolidate sweeps": every sweep of the shown diagram becomes one (workflow/Sweep.hpp, consolidateSweeps). The names go first,
// which takes a moment and redraws the diagram; the sample files then join the combined store in the background.
#include "dynsyslab_viewer/Workbench.hpp"
#include "PhaseContext.hpp"
#include "SweepPlot.hpp"

#include <algorithm>

namespace dsl {

void Workbench::consolidateSweeps() {
    if (selected_ < 0 || !plots_.shownSweepPlot()) return;
    if (consolidation_.task.valid()) { status_.event(L"The sweeps are being consolidated already"); return; }
    const auto status = backend_.resolveSource(activeItem());
    const auto root = status.parent_path().parent_path().parent_path();
    const json::Value request = json::Value::Object{{"schema", "dynsyslab.sweep-consolidate/v1"}, {"source", status.parent_path().filename().u8string()}};
    status_.progress("consolidate", L"Consolidating the sweeps of this diagram\u2026");
    consolidation_.shared = std::make_shared<SweepConsolidation::Shared>();
    try {
        consolidation_.task = std::async(std::launch::async, [request, root, shared = consolidation_.shared] {
            SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
            const auto progress = [shared](const std::string&, std::size_t done, std::size_t total) { shared->total = total; shared->done = done; };
            auto named = request;
            named.at("pack") = false;
            (void)callSweepConsolidateSidecar(named, root, progress, shared->cancelled);
            shared->named = true;
            return callSweepConsolidateSidecar(request, root, progress, shared->cancelled);
        });
    } catch (const std::exception& error) { status_.finish("consolidate", L"Consolidation failed \u00b7 " + wide(error.what())); }
}

void Workbench::pollConsolidation() {
    if (!consolidation_.task.valid()) return;
    auto& shared = *consolidation_.shared;
    if (shared.named.exchange(false)) retrySweepRefresh_ = true;
    if (consolidation_.task.wait_for(std::chrono::milliseconds(0)) != std::future_status::ready) {
        const std::size_t done = shared.done, total = shared.total;
        if (total) status_.progress("consolidate", L"One sweep now \u00b7 Combining its files for faster loading \u00b7 " + std::to_wstring(done) + L" of "
            + std::to_wstring(total), double(done) / double(total));
        return;
    }
    try {
        const auto result = consolidation_.task.get();
        auto text = std::to_wstring(std::size_t(result.at("sweeps").number())) + L" sweeps are one now";
        if (const auto repeats = std::size_t(result.at("repeats").number(0))) text += L" \u00b7 " + std::to_wstring(repeats) + L" repeated orbits are not drawn again";
        if (result.at("disk_full").boolean(false)) text += L" \u00b7 Some files stay separate: the disk is nearly full";
        status_.finish("consolidate", text);
    } catch (const std::exception& error) { status_.finish("consolidate", L"Consolidation failed \u00b7 " + wide(error.what())); }
    retrySweepRefresh_ = true;
}

}  // namespace dsl
