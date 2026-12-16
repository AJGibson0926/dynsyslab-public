// The window check of the Estimator page (dynsyslab --background-check): "Use in estimation" on the spectrum's selection
// gives a K-ROM with the echo and state readouts, the page adds a KLQE that measures the echo, and its Estimate tab runs
// the job and draws estimate, error, measurement and innovation. The estimator is removed again for the checks after it.
#include "dynsyslab_compute/Workbench.hpp"

#include "EstimatorPage.hpp"
#include "dynsyslab_compute/PanelCommon.hpp"
#include "dynsyslab_viewer/Json.hpp"

#include <dynsyslab/core/KoopmanArchive.hpp>

#include <filesystem>
#include <stdexcept>
#include <string>

namespace dsl::compute {
namespace {
bool locallyVisible(HWND window) { return window && (GetWindowLongPtrW(window, GWL_STYLE) & WS_VISIBLE) != 0; }
}  // namespace

bool Workbench::checkEstimatorPage() {
    const auto fail = [](const char* what) -> bool { throw std::runtime_error(std::string("Estimator page check failed: ") + what); };
    const HWND tab = GetDlgItem(window_, kSolverEstimatorPageId);
    if (!locallyVisible(tab) || windowText(tab) != L"Estimator+") return fail("the tab reads Estimator+ without an estimator");
    auto& page = solver_.estimatorPage();
    const auto pump = [&](auto&& busy, ULONGLONG most) {
        for (const auto deadline = GetTickCount64() + most; busy() && GetTickCount64() < deadline; Sleep(10)) {
            MSG event{};
            while (PeekMessageW(&event, nullptr, 0, 0, PM_REMOVE)) DispatchMessageW(&event);
            solver_.pollSystemInspection();
        }
        solver_.pollSystemInspection();
    };
    // "Use in estimation": the spectrum's selection as a K-ROM that can measure the echo and decode the state.
    auto& spectrum = solver_.spectrumPanel();
    spectrum.extract(dsl::SpectrumUse::estimation);
    pump([&] { return spectrum.extracting(); }, 120000);
    if (!solver_.tabButtonActive(kSolverEstimatorPageId) || windowText(tab) != L"Estimator") return fail("Use in estimation opens the page");
    const auto source = page.kromSource();
    if (source.empty() || !std::filesystem::exists(std::filesystem::u8path(source))) return fail("the estimator has the extracted K-ROM");
    const auto model = dynsyslab::core::loadKoopmanModel(std::filesystem::u8path(source));
    if (!model.hasReconstruction("far_field_acoustic_echo") || !model.hasReconstruction("state")) return fail("the K-ROM has the echo and state readouts");
    pump([&] { return page.busy(); }, 60000);
    const auto estimator = dsl::json::parse(solver_.jobJson("Estimator QA")).at("estimator");
    if (estimator.at("kind").string() != "klqe" || estimator.at("krom").string() != source
        || estimator.at("measurement").string() != "far_field_acoustic_echo" || estimator.at("output").string() != "state")
        return fail("the job's estimator measures the echo with this K-ROM");
    saveBackgroundSnapshot(L"solver-estimator.png");
    // The Estimate tab: the job's first trajectory with the estimator, drawn as the Viewer's estimator view.
    SendMessageW(window_, WM_COMMAND, MAKEWPARAM(kEstimateTabId, BN_CLICKED), 0);
    if (!solver_.tabButtonActive(kEstimateTabId)) return fail("the Estimate tab opens");
    pump([&] { return page.busy(); }, 180000);
    const auto* plots = page.estimate().payloadIdentity();
    if (!plots || plots->figures.size() < 4 || plots->figures[1].title != "Estimation error") return fail("the Estimate tab draws the estimate and its error");
    saveBackgroundSnapshot(L"solver-estimate.png");
    SendMessageW(window_, WM_COMMAND, MAKEWPARAM(kEstimatorSettingsTabId, BN_CLICKED), 0);
    // Kind none removes it: the tab reads Estimator+ again and the job has no estimator.
    page.load(dsl::json::Value(dsl::json::Value::Object{}));
    solver_.showPage(EditorPage::system);
    if (windowText(tab) != L"Estimator+" || !dsl::json::parse(solver_.jobJson("Estimator QA")).at("estimator").isNull())
        return fail("kind none removes the estimator");
    return true;
}

}  // namespace dsl::compute
