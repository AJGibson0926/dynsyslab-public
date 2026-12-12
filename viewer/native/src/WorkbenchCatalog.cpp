#include "dynsyslab_viewer/Workbench.hpp"
#include "dynsyslab_viewer/StartupDiagnostics.hpp"
#include "DocumentPayload.hpp"

namespace dsl {

void Workbench::applyCatalog(Catalog catalog) {
    // Tree deletion can synchronously paint sibling controls. Clear borrowed
    // item pointers before releasing the old catalog, and ignore its selection.
    updatingCatalog_ = true;
    inspector_.setItem(nullptr, nullptr);
    selected_ = -1;
    resetWorkspace();
    catalog_ = std::move(catalog);
    if (!arguments_.initialSource.empty()) (void)addDocument(catalog_, arguments_.initialSource);
    const auto title = catalog_.focusLabel.empty() ? L"DynSysLab Viewer"
        : L"DynSysLab Viewer — Mask: " + wide(catalog_.focusLabel);
    SetWindowTextW(window_, title.c_str());
    navigation_.setCatalog(&catalog_);
    updatingCatalog_ = false;
    writeStartupDiagnostics("Viewer", arguments_.backend.cache,
        arguments_.backend.projectRoot, arguments_.backend.archiveRoot,
        arguments_.backend.catalog, catalog_.items.size(), navigation_.nodeCount(),
        arguments_.backend.archiveFocus, catalog_.focusLabel, catalog_.hiddenItemCount);
    // Record the actual tree before plot preparation can fail or dispatch paints.
    initialSelection();
    if (catalog_.items.empty()) {
        plots_.setMessage(catalog_.focusLabel.empty() ? L"No archived objects"
            : L"No archived objects match the active Mask", wide(catalog_.focusLabel));
        updateViewSelector();
        updateExportButtons();
        updatePageSelector();
    }
}

bool Workbench::startWithDocument() {
    if (arguments_.backgroundCheck || arguments_.initialSource.empty() || !isDocumentPayloadFile(arguments_.initialSource))
        return false;
    applyCatalog(Catalog{});   // the document alone, selected and loading
    catalogPending_ = true;
    catalogTask_ = std::async(std::launch::async, [this] { return backend_.loadCatalog(); });
    return true;
}

void Workbench::mergeCatalog(Catalog catalog) {
    if (selected_ < 0 || static_cast<std::size_t>(selected_) >= catalog_.items.size()) {
        applyCatalog(std::move(catalog));
        return;
    }
    const auto shown = std::filesystem::u8path(catalog_.items[static_cast<std::size_t>(selected_)].source);
    updatingCatalog_ = true;   // selection notifications of the rebuilt tree are not user choices
    inspector_.setItem(nullptr, nullptr);
    catalog_ = std::move(catalog);
    selected_ = addDocument(catalog_, shown);
    navigation_.setCatalog(&catalog_);
    if (selected_ >= 0) {
        navigation_.selectIndex(selected_);
        inspector_.setItem(&catalog_, &catalog_.items[static_cast<std::size_t>(selected_)]);
    }
    updatingCatalog_ = false;
    if (!catalog_.focusLabel.empty())
        SetWindowTextW(window_, (L"DynSysLab Viewer — Mask: " + wide(catalog_.focusLabel)).c_str());
}

void Workbench::openDocument(const std::filesystem::path& path) {
    if (taskActive_) return;
    updatingCatalog_ = true;  // the inspector borrows an item of the catalog this may reallocate
    inspector_.setItem(nullptr, nullptr);
    const int index = addDocument(catalog_, path);
    navigation_.setCatalog(&catalog_);
    updatingCatalog_ = false;
    if (index < 0) {
        plots_.setMessage(L"This file has no Viewer presentation", path.wstring());
        updateExportButtons();
        return;
    }
    updatingCatalog_ = true;
    navigation_.selectIndex(index);
    updatingCatalog_ = false;
    selectItem(index);
}

}  // namespace dsl
