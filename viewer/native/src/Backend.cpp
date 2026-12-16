#include "SpectrumView.hpp"
#include "dynsyslab_viewer/Backend.hpp"
#include "dynsyslab_viewer/ArchiveView.hpp"
#include "dynsyslab_viewer/ArchiveFocus.hpp"
#include "dynsyslab_viewer/NativePayload.hpp"
#include "ArchiveSystem.hpp"
#include "HierarchyPayload.hpp"
#include "DocumentPayload.hpp"
#include "dynsyslab_viewer/DocumentView.hpp"
#include "LiveSolvePayload.hpp"
#include "CatalogPresentation.hpp"
#include "RecordedArchives.hpp"
#include "dynsyslab_viewer/KromWorkspace.hpp"
#include "KromTraining.hpp"
#include <dynsyslab/core/ArchiveIndex.hpp>
#include <stdexcept>

namespace dsl {

Backend::Backend(BackendConfig config) : config_(std::move(config)) {
    loadRecordedArchiveReaders();
    std::filesystem::create_directories(config_.cache);
}

Catalog Backend::loadCatalog() const {
    const auto presented = [&](Catalog catalog) {
        applyArchiveFocus(catalog, config_.archiveFocus, config_.projectRoot);
        applyCatalogPresentation(catalog);
        if (config_.archiveFocus.empty()) appendTeachingGallery(catalog, config_.archiveRoot);
        if (config_.archiveFocus.empty())
            for (const auto& diagram : bifurcationDiagrams(config_.archiveRoot)) (void)addDocument(catalog, diagram.second);
        return catalog;
    };
    auto indexed = Catalog::indexed(config_.projectRoot, config_.archiveRoot, localArchivesOnly());
    if (!indexed.items.empty()) return presented(std::move(indexed));
    if (!config_.catalog.empty() && std::filesystem::is_regular_file(config_.catalog)) {
        Catalog catalog;
        try {
            catalog = Catalog::load(config_.catalog.wstring());
        }
        catch (const std::exception&) { catalog = Catalog::scan(config_.projectRoot, config_.archiveRoot); }
        return presented(std::move(catalog));
    }
    // A valid index can contain only operational sweep records. That is a complete
    // empty Data tree, so avoid walking all the chunk files a second time.
    if (!indexed.projectRoot.empty()) return presented(std::move(indexed));
    auto catalog = Catalog::scan(config_.projectRoot, config_.archiveRoot);
    return presented(std::move(catalog));
}

Catalog Backend::refreshCatalog() const {
    (void)dynsyslab::core::reconcileArchiveIndex(config_.archiveRoot);
    return loadCatalog();
}

namespace {
// How the Viewer opens a spectrum: its eigenpairs, eigenfunctions in the default complex display.
KromWorkspaceOptions eigenpairOptions() {
    KromWorkspaceOptions options;
    options.eigenpairs = true;
    return options;
}
}  // namespace

std::filesystem::path Backend::resolveSource(const CatalogItem& item) const {
    std::filesystem::path source = wide(item.source);
    if (source.is_relative()) source = config_.projectRoot / source;
    return std::filesystem::weakly_canonical(source);
}

Payload Backend::loadPayload(const CatalogItem& item, const std::string& view, const TimeWindow& window,
                             const FourierView& fourier) const {
    const auto finish = [&](Payload payload) { return applyPhaseSpace(std::move(payload), {item}); };
    const std::filesystem::path source = resolveSource(item);
    if (window.active()) {
        if (source.extension() != L".npz" || item.kind == "batch" || item.kind == "system_run"
            || item.kind == "cluster" || item.kind == "krom")
            throw std::runtime_error("A time window applies to a single trajectory archive");
        const auto archive = windowRecord(dynsyslab::core::readNpz(source), window);
        dynsyslab::core::json::Value metadata;
        if (!archive.metadataJson().empty()) metadata = dynsyslab::core::json::parse(archive.metadataJson());
        return finish(buildNativePayload(source, view, archive, metadata, fourier));
    }
    if (item.kind == "krom" && (view == "koopman_spectrum" || view == "krom_dashboard"))
        return buildKromWorkspace(source, eigenpairOptions());
    if (view == "spectrum" && source.extension() == L".npz") return buildSpectrumPayload(source, eigenpairOptions());
    if (item.kind == "batch" || item.kind == "system_run" || item.kind == "cluster")
        return finish(buildHierarchyPayload(item, view, config_.projectRoot, config_.archiveRoot));
    if (source.extension() == L".json") {
        if (isLiveSolve(item)) return finish(buildLiveSolvePayload(json::load(source.wstring()), view, item.source, liveSolveNode(item)));
        if (isDocumentPayloadFile(source)) return finish(buildDocumentPayload(source, view));
        if (item.kind == "forcing_campaign")
            return finish(buildHierarchyPayload(item, view, config_.projectRoot, config_.archiveRoot));
        return finish(Payload::load(source.wstring()));
    }
    if (source.extension() == L".npz")
        return finish(buildNativePayload(view == "data_overview" ? stateTrajectory(source, config_.projectRoot, config_.archiveRoot) : source, view, fourier));
    throw std::runtime_error("This file type does not provide a native plot payload");
}

std::vector<PanelChoice> Backend::loadPanelChoices(const CatalogItem& item) const {
    std::vector<std::pair<std::string, Payload>> payloads;
    const auto source = resolveSource(item);
    if (source.extension() == L".npz") {
        const auto archive = composedKrom(source, dynsyslab::core::readNpz(source));
        dynsyslab::core::json::Value metadata;
        if (!archive.metadataJson().empty())
            metadata = dynsyslab::core::json::parse(archive.metadataJson());
        for (const auto& view : panelSourceViews(item)) {
            // A krom's spectrum is its workspace, however it is opened (loadPayload).
            const bool workspace = item.kind == "krom" && (view == "koopman_spectrum" || view == "krom_dashboard");
            try { payloads.emplace_back(view, workspace ? buildKromWorkspace(source)
                                                        : buildNativePayload(source, view, archive, metadata)); }
            catch (const std::exception&) { /* A single unavailable panel is non-fatal. */ }
        }
        return composePanelChoices(std::move(payloads));
    }
    for (const auto& view : panelSourceViews(item)) {
        try { payloads.emplace_back(view, loadPayload(item, view)); }
        catch (const std::exception&) { /* A single unavailable panel is non-fatal. */ }
    }
    return composePanelChoices(std::move(payloads));
}

}  // namespace dsl
