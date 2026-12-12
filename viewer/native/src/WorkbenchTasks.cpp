#include "dynsyslab_viewer/Workbench.hpp"
#include "DocumentPayload.hpp"
#include "ResolventPayload.hpp"
#include "PanelPickerDialog.hpp"
#include "SweepPayload.hpp"
#include "SweepPlot.hpp"
#include "SweepActivity.hpp"
#include "Sweep3D.hpp"
#include <dynsyslab/core/ArchiveIndex.hpp>
#include <dynsyslab/core/Json.hpp>
#include <chrono>
#include <algorithm>
#include <cmath>
#include <utility>
namespace dsl {
void Workbench::publishSweepLoad(const std::string& source, Payload payload,
    std::shared_ptr<const SweepSheetCatalog> sheets) {
    auto progress = std::make_shared<SweepLoadProgress>();
    progress->source = source;
    progress->payload = std::make_shared<Payload>(std::move(payload));
    progress->sheets = std::move(sheets);
    std::atomic_store(&sweepLoadingPayload_, std::move(progress));
}

void Workbench::requestView(const std::string& view) {
    if (selected_ < 0) return;
    if (taskActive_) { pendingView_ = view; return; }
    pendingView_.clear(); pendingUpdate_ = {}; retrySweepRefresh_ = false;
    resetWorkspace();
    const CatalogItem item = activeItem();
    activeView_ = view;
    plots_.setMessage(L"Loading " + wide(catalog_.viewLabels.count(view) ?
        catalog_.viewLabels.at(view) : view), L"Preparing a compact plot payload…");
    updateExportButtons();
    updatePageSelector();
    InvalidateRect(window_, nullptr, FALSE);
    taskActive_ = true;
    updateExportButtons();
    const int requestedIndex = selected_;
    std::optional<json::Value> resolvent;
    if (isResolventView(view)) {
        const auto settings = resolventSettings_.find(item.id);
        if (settings != resolventSettings_.end()) resolvent = settings->second;
    }
    task_ = std::async(std::launch::async, [this, item, view, requestedIndex, resolvent = std::move(resolvent)]() {
        AsyncResult result; result.itemIndex = requestedIndex; result.view = view; result.sources = {item};
        try {
            if (item.kind == "sweep" && view.rfind("sweep_", 0) == 0) {
                SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
                const auto path = std::filesystem::absolute(backend_.resolveSource(item));
                // Record the epoch before opening the archive. A publication during indexing
                // must trigger a catch-up even if the coordinator stops after that publication.
                const auto status = dynsyslab::core::json::load(path.wstring());
                const auto publish = [this, &item, &result](Payload partial) {
                    publishSweepLoad(item.source, std::move(partial), result.sheets);
                };
                auto startup = buildSweepPayload(status, path.u8string(), view, true);
                publish(startup);
                const bool group = view == "sweep_composite" || view == "sweep_union";
                const auto archive = std::filesystem::u8path(status.at("archive_root").string());
                try { result.sheets = std::make_shared<SweepSheetCatalog>(readSweepSheetCatalog(archive, status)); }
                catch (const std::exception&) {}
                for (auto& figure : startup.figures) {
                    figure.sweepJobs.clear();
                    figure.sweepRuns.clear();
                    addSweepActivity(figure, status, archive, group, {}, result.sheets.get());
                }
                publish(std::move(startup));
                result.initialSweepCounter = group
                    ? sweepGroupCounter(path, result.sheets.get()) : sweepUpdateCounter(path);
                result.payload = std::make_shared<Payload>(buildSweepPayload(status, path.u8string(), view, false, publish));
            } else if (resolvent) {
                result.payload = std::make_shared<Payload>(buildDocumentPayload(*resolvent, view, item.source));
            } else result.payload = std::make_shared<Payload>(backend_.loadPayload(item, view));
        }
        catch (const std::exception& error) { result.error = wide(error.what()); }
        return result;
    });
}

void Workbench::requestUpdate(std::function<Payload()> build) {
    if (taskActive_) { pendingUpdate_ = std::move(build); return; }
    pendingUpdate_ = {};
    const auto item = activeItem(); const auto index = selected_;
    taskActive_ = true; updateExportButtons();
    task_ = std::async(std::launch::async,[item,index,build = std::move(build),view = activeView_]() {
        AsyncResult result; result.itemIndex = index; result.sources = {item}; result.view = view;
        result.liveSweepRefresh = item.kind == "sweep" && view.rfind("sweep_", 0) == 0;
        if (result.liveSweepRefresh) SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
        try { result.payload = std::make_shared<Payload>(build()); }
        catch (const std::exception& e) { result.error = wide(e.what()); }
        return result;
    });
}

void Workbench::refreshCatalog() {
    if (taskActive_) return;
    plots_.setMessage(L"Refreshing archive catalogue",
        L"Reconciling the Archiver index with files on disk…");
    taskActive_ = true;
    task_ = std::async(std::launch::async, [this]() {
        AsyncResult result; result.kind = AsyncResult::Kind::Catalog;
        try { result.catalog = std::make_unique<Catalog>(backend_.refreshCatalog()); }
        catch (const std::exception& error) { result.error = wide(error.what()); }
        return result;
    });
}

void Workbench::watchSweep() {
    if (taskActive_ || selected_ < 0 || static_cast<std::size_t>(selected_) >= catalog_.items.size()) return;
    const auto item = activeItem();
    if (item.kind != "sweep" || activeView_.rfind("sweep_", 0) != 0) return;
    auto* plot = plots_.shownSweepPlot();
    const bool volume = plot && plot->volumeShown();
    const auto key = item.source + "|" + activeView_ + (volume ? "|3d" : "");
    // A composite can have thousands of status files. Even the change check must not perform
    // file I/O on the input thread. One outstanding check bounds work during slow disk access.
    if (sweepCounterTask_.valid()) {
        if (sweepCounterTask_.wait_for(std::chrono::milliseconds(0)) != std::future_status::ready) return;
        auto [source, counter, activity, sheets] = sweepCounterTask_.get();
        if (source == key && sheets) {
            const bool wasShown = showSweepSheetControls();
            sweepSheets_ = std::move(sheets);
            updatePageSelector();
            if (wasShown != showSweepSheetControls()) layout();
        }
        if (source == key && activity && plot) {
            plot->updateActivity(std::move(*activity));
            plotDragToolbar_.updateCoordinates();
            InvalidateRect(plots_.handle(), nullptr, FALSE);
        }
        if (source == key && counter) {
            if (!sweepRefresh_) sweepRefresh_ = std::make_shared<SweepRefresh>();
            const bool changed = sweepRefresh_->observe(key, *counter);
            if (changed || std::exchange(retrySweepRefresh_, false)) {
                retrySweepRefresh_ = false;
                const auto view = activeView_;
                requestUpdate([this, item, view] {
                    const auto path = std::filesystem::absolute(backend_.resolveSource(item));
                    const auto status = dynsyslab::core::json::load(path.wstring());
                    return buildSweepPayload(status, path.u8string(), view, false, [this, &item](Payload partial) {
                        publishSweepLoad(item.source, std::move(partial));
                    });
                });
                return;
            }
        }
    }
    const bool group = volume || activeView_ == "sweep_composite" || activeView_ == "sweep_union";
    sweepCounterTask_ = std::async(std::launch::async, [this, item, group, key, volume] {
        SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
        try {
            const auto source = backend_.resolveSource(item);
            SweepWatchResult result{key, {}, Figure{}, {}};
            const auto status = json::load(source.wstring());
            auto root = std::filesystem::u8path(status.at("archive_root").string());
            if (root.empty() || !std::filesystem::is_directory(root / L"sweeps"))
                root = source.parent_path().parent_path().parent_path();
            try { result.sheets = std::make_shared<SweepSheetCatalog>(readSweepSheetCatalog(root, status)); }
            catch (const std::exception&) {}
            const auto* sheet = volume ? nullptr : result.sheets.get();
            result.counter = group ? sweepGroupCounter(source, sheet) : sweepUpdateCounter(source);
            addSweepActivity(*result.activity, status, root, group, {}, sheet);
            return result;
        } catch (const std::exception&) {
            return SweepWatchResult{key, {}, {}, {}};
        }
    });
}

void Workbench::watchArchive() {
    // The sweep watcher refreshes the active diagram. Replacing the entire catalogue would
    // reset it and re-enter initial indexing during a sweep publication.
    if (taskActive_ || activeView_.rfind("sweep_", 0) == 0) return;
    if (!archiveGenerationTask_.valid()) {
        archiveGenerationTask_ = std::async(std::launch::async, [root = arguments_.backend.archiveRoot] {
            return dynsyslab::core::archiveIndexGeneration(root);
        });
        return;
    }
    if (archiveGenerationTask_.wait_for(std::chrono::milliseconds(0)) != std::future_status::ready) return;
    std::uint64_t generation = 0;
    try { generation = archiveGenerationTask_.get(); }
    catch (const std::exception&) { return; }
    if (!archiveGeneration_ || generation == archiveGeneration_) { archiveGeneration_ = generation; return; }
    archiveGeneration_ = generation;
    if (selected_ >= 0 && static_cast<std::size_t>(selected_) < catalog_.items.size())
        arguments_.initialSource = backend_.resolveSource(catalog_.items[static_cast<std::size_t>(selected_)]);
    taskActive_ = true;
    task_ = std::async(std::launch::async, [this]() {
        AsyncResult result; result.kind = AsyncResult::Kind::Catalog;
        try { result.catalog = std::make_unique<Catalog>(backend_.loadCatalog()); }
        catch (const std::exception& error) { result.error = wide(error.what()); }
        return result;
    });
}

void Workbench::pollTask() {
    pollSweepSubmission();
    pollPointTrajectory();
    refreshSweepWorkers();
    if (auto loading = std::atomic_exchange(&sweepLoadingPayload_, std::shared_ptr<SweepLoadProgress>{});
        loading && pendingView_.empty() && selected_ >= 0 && activeView_ == loading->payload->view
        && activeItem().source == loading->source) {
        const bool hadSheets = showSweepSheetControls();
        if (const auto* plot = plots_.shownSweepPlot()) {
            const auto view = plot->view(), home = plot->home();
            // Keep the live spatial trees usable during a zoom or drag. A fitted
            // partial has only the full overview, with no new exact data to query.
            if (!plot->dragging() && view.x0 == home.x0 && view.x1 == home.x1
                && view.y0 == home.y0 && view.y1 == home.y1) {
                if (loading->sheets) sweepSheets_ = std::move(loading->sheets);
                plots_.updateSweepPayload(std::move(loading->payload));
                plotDragToolbar_.updateCoordinates();
            }
        } else {
            if (loading->sheets) sweepSheets_ = std::move(loading->sheets);
            plots_.setPayload(std::move(loading->payload));
            layout();
            plotDragToolbar_.updateCoordinates();
        }
        if (hadSheets != showSweepSheetControls()) layout();
        updatePageSelector();
    }
    if (catalogPending_ && !taskActive_
        && catalogTask_.wait_for(std::chrono::milliseconds(0)) == std::future_status::ready) {
        catalogPending_ = false;
        try { mergeCatalog(catalogTask_.get()); }
        catch (const std::exception&) {}   // the shown document stays; the tree keeps only it
    }
    if (!taskActive_ || task_.wait_for(std::chrono::milliseconds(0)) != std::future_status::ready) return;
    AsyncResult result = task_.get(); taskActive_ = false;
    if(result.phaseContext) phaseCancellation_.reset();
    if (!pendingView_.empty()) { const auto view = pendingView_; requestView(view); return; }
    if (pendingUpdate_) { requestUpdate(std::exchange(pendingUpdate_, {})); return; }
    if (!result.error.empty()) {
        if (result.liveSweepRefresh && result.itemIndex == selected_ && plots_.shownSweepPlot()) {
            retrySweepRefresh_ = true;
            updateExportButtons();
            return;
        }
        plots_.setMessage(L"Unable to prepare this view", result.error);
        updateExportButtons();
        updatePageSelector();
        if (arguments_.backgroundCheck) finishBackgroundCheck(1,result.error);
        return;
    }
    if (result.kind == AsyncResult::Kind::Catalog) {
        if (!result.catalog) {
            plots_.setMessage(L"Unable to load archive catalogue",
                L"The Archiver index did not return a catalogue.");
            return;
        }
        applyCatalog(std::move(*result.catalog));
        if (arguments_.backgroundCheck && !taskActive_) finishBackgroundCheck(0);
        return;
    }
    if (result.kind == AsyncResult::Kind::PanelChoices) {
        if (result.itemIndex != selected_) { updateExportButtons(); return; }
        if (result.panelChoices.empty()) {
            MessageBoxW(window_, L"This archive object has no additional native plot panels.",
                L"Add Viewer panel", MB_OK | MB_ICONINFORMATION);
        } else {
            const auto selected = showPanelPickerDialog(window_, result.panelChoices, fonts_);
            if (selected && *selected < result.panelChoices.size())
                plots_.appendPanel(std::move(result.panelChoices[*selected].figure));
        }
        updateExportButtons(); updatePageSelector();
        return;
    }
    if (result.itemIndex != selected_) { updateExportButtons(); return; }
    if (result.sheets) sweepSheets_ = std::move(result.sheets);
    if (result.initialSweepCounter && !result.sources.empty()) {
        if (!sweepRefresh_) sweepRefresh_ = std::make_shared<SweepRefresh>();
        sweepRefresh_->observe(result.sources.front().source + "|" + result.view, *result.initialSweepCounter);
    }
    if (!result.observables && !result.phaseContext) {
        mainSources_ = std::move(result.sources);
        observablesWorkspace_ = {};
    }
    auto previous = plots_.captureState();
    const bool kromUpdate = plots_.isKrom() && result.payload && result.payload->layout == "krom"
        && previous.payload->source == result.payload->source;
    const bool fourierUpdate = previous.payload && previous.payload->fourier && result.payload && result.payload->fourier
        && previous.payload->source == result.payload->source && previous.payload->view == result.payload->view;
    // A live sweep redraw keeps the page and any zoom the user set.
    const bool sweepUpdate = previous.payload && result.payload && result.payload->view.rfind("sweep_", 0) == 0
        && previous.payload->source == result.payload->source && previous.payload->view == result.payload->view
        && previous.payload->figures.size() <= result.payload->figures.size();
    const double position = plots_.pageCount() > 1 ? double(previous.page) / double(plots_.pageCount() - 1) : 0;
    if (sweepUpdate && !previous.composed) {
        plots_.updateSweepPayload(result.payload);
        InvalidateRect(plotDragToolbar_.handle(), nullptr, FALSE);
        updateExportButtons();
        updatePageSelector();
        if (arguments_.backgroundCheck) finishBackgroundCheck(0);
        return;
    }
    plots_.setPayload(result.payload);
    if (fourierUpdate) plots_.setPage(static_cast<int>(std::lround(position * double(plots_.pageCount() - 1))));
    else if (result.phaseContext || sweepUpdate) {
        previous.payload = result.payload; plots_.restoreState(std::move(previous));
    } else if (kromUpdate) {
        auto next = plots_.captureState(); next.scrollY = previous.scrollY; next.page = std::min(previous.page,plots_.pageCount()-1);
        if (previous.axisLimits.count(0)) next.axisLimits[0] = previous.axisLimits.at(0);
        plots_.restoreState(std::move(next));
    }
    layout();
    updateExportButtons();
    updatePageSelector();
    if (arguments_.backgroundCheck) finishBackgroundCheck(0);
}

}
