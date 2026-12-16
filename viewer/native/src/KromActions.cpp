// "Extract KROM" and "Build controller": what the selected eigenvalues of a spectrum plot can be turned into. Both buttons
// show beside the KROM tab whenever the plot's eigenvalues can be clicked (PlotKromSelection.cpp).
#include "dynsyslab_viewer/Workbench.hpp"

#include "ControllerJob.hpp"
#include "ControllerWindow.hpp"
#include "PhaseContext.hpp"

#include <chrono>

namespace dsl {

void Workbench::updateKromActions() {
    const bool shown = !observablesActive_ && plots_.selectsEigenvalues();
    for (const auto button : {extractKrom_, buildController_}) {
        const bool visible = (GetWindowLongPtrW(button, GWL_STYLE) & WS_VISIBLE) != 0;
        if (visible != shown) ShowWindow(button, shown ? SW_SHOWNA : SW_HIDE);
    }
    if (!shown) return;
    const auto* payload = plots_.payloadIdentity();
    const bool idle = !kromTask_.valid() && !taskActive_;
    EnableWindow(extractKrom_, idle && payload && !payload->selectedModes.empty());
    EnableWindow(buildController_, idle && selected_ >= 0);
}

void Workbench::placeKromActions(int right, int y, int height) {
    const int width = theme::scalePixels(window_, 124), gap = theme::scalePixels(window_, 6);
    MoveWindow(buildController_, right - width, y, width, height, TRUE);
    MoveWindow(extractKrom_, right - 2 * width - gap, y, width, height, TRUE);
}

void Workbench::extractKrom() {
    if (kromTask_.valid() || !plots_.payloadIdentity()) return;
    try {
        const auto job = kromExtractJob(*plots_.payloadIdentity());
        status_.progress("krom-action", L"Extracting the K-ROM of the selected eigenvalues…");
        const auto archives = arguments_.backend.archiveRoot;
        kromTask_ = std::async(std::launch::async, [this, job, archives] {
            const auto result = callWorkflowJob(job, archives);
            const auto& written = result.at("archives").array();
            if (written.empty()) throw std::runtime_error("The extraction wrote no archive");
            return KromArchive{std::filesystem::u8path(written.front().string()), backend_.refreshCatalog()};
        });
    } catch (const std::exception& error) { status_.event(wide(error.what())); }
    updateKromActions();
}

// A new archive (a K-ROM, a controlled run, a saved analysis): the catalogue is read again and the archive opened.
void Workbench::openArchive(const std::filesystem::path& archive) {
    if (kromTask_.valid()) return;
    status_.progress("krom-action", L"Opening " + archive.filename().wstring() + L"…");
    kromTask_ = std::async(std::launch::async, [this, archive] { return KromArchive{archive, backend_.refreshCatalog()}; });
}

void Workbench::pollKromActions() {
    updateKromActions();
    if (!kromTask_.valid() || taskActive_ || kromTask_.wait_for(std::chrono::milliseconds(0)) != std::future_status::ready) return;
    try {
        auto result = kromTask_.get();
        status_.finish("krom-action", result.archive.filename().wstring());
        mergeCatalog(std::move(result.catalog));
        std::error_code ignored;
        for (std::size_t k = 0; k < catalog_.items.size(); ++k)
            if (std::filesystem::equivalent(backend_.resolveSource(catalog_.items[k]), result.archive, ignored)) {
                updatingCatalog_ = true;
                navigation_.selectIndex(int(k));
                updatingCatalog_ = false;
                selectItem(int(k));
                return;
            }
        status_.event(L"Saved " + result.archive.filename().wstring() + L"; the active filter hides it");
    } catch (const std::exception& error) {
        status_.finish("krom-action");
        MessageBoxW(window_, wide(error.what()).c_str(), L"DynSysLab Viewer", MB_OK | MB_ICONINFORMATION);
    }
}

void Workbench::buildController() {
    if (selected_ < 0) return;
    const auto krom = backend_.resolveSource(catalog_.items[static_cast<std::size_t>(selected_)]);
    const auto kind = chooseController(window_, fonts_, krom.stem().wstring());
    if (!kind) return;
    try {
        openControllerWindow(window_, fonts_, *kind, krom, arguments_.backend.archiveRoot,
                             [this](const std::filesystem::path& archive) { openArchive(archive); });
    } catch (const std::exception& error) {
        MessageBoxW(window_, wide(error.what()).c_str(), L"Build controller", MB_OK | MB_ICONINFORMATION);
    }
}

}  // namespace dsl
