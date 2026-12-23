#include "dynsyslab_viewer/SweepFigure.hpp"
#include "dynsyslab_viewer/Workbench.hpp"
#include "LiveSolvePayload.hpp"
#include "DocumentPayload.hpp"
#include "ResolventPayload.hpp"
#include "PanelPickerDialog.hpp"
#include "SweepPayload.hpp"
#include "SweepColourRefresh.hpp"
#include "SweepPlot.hpp"
#include "SweepActivity.hpp"
#include "Sweep3D.hpp"
#include "dynsyslab_viewer/SweepLabels.hpp"
#include <dynsyslab/core/Settings.hpp>
#include <dynsyslab/core/ArchiveIndex.hpp>
#include <dynsyslab/core/Json.hpp>
#include <chrono>
#include <algorithm>
#include <cmath>
#include <utility>
namespace dsl {
namespace {
bool hasExactSweepOverview(const Payload& payload) {
    return std::any_of(payload.figures.begin(), payload.figures.end(), [](const auto& figure) {
        const auto& data = figure.sweep().sweepData;
        if (!data || data->indexing || !data->startupOverview) return false;
        const auto& raster = *data->startupOverview;
        return !raster.pixelsFor(0).empty() && raster.visible == data->count && raster.sourceRevision == data->revision;
    });
}
}  // namespace

void Workbench::publishSweepLoad(const std::string& source, Payload payload,
    std::shared_ptr<const SweepSheetCatalog> sheets) {
    auto progress = std::make_shared<SweepLoadProgress>();
    progress->source = source;
    progress->payload = std::make_shared<Payload>(std::move(payload));
    progress->sheets = std::move(sheets);
    std::atomic_store(&sweepLoadingPayload_, std::move(progress));
}

void Workbench::requestView(std::string view) {
    if (selected_ < 0) return;
    wantedSheetSource_.clear();
    if (taskActive_) { pendingView_ = view; return; }
    pendingView_.clear(); pendingUpdate_ = {}; retrySweepRefresh_ = false;
    resetWorkspace();
    const CatalogItem item = activeItem();
    activeView_ = view;
    updateViewSelector();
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
                const auto path = std::filesystem::absolute(backend_.resolveSource(item));
                // Record the epoch before opening the archive. A publication during indexing
                // must trigger a catch-up even if the coordinator stops after that publication.
                const auto status = dynsyslab::core::json::load(path.wstring());
                const auto publish = [this, &item, &result](Payload partial) {
                    publishSweepLoad(item.source, std::move(partial), result.sheets);
                };
                auto startup = buildSweepPayload(status, path.u8string(), view, true);
                publish(startup);
                // A small cached frame is part of startup. Let it run at the
                // normal priority before yielding CPU to the detailed reload.
                SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
                const bool group = view == "sweep_composite" || view == "sweep_union";
                const auto archive = std::filesystem::u8path(status.at("archive_root").string());
                try { result.sheets = std::make_shared<SweepSheetCatalog>(readSweepSheetCatalog(archive, status)); }
                catch (const std::exception&) {}
                for (auto& figure : startup.figures) {
                    if (result.sheets && figure.sweep().sweepVolumeSource) {
                        auto volume = std::make_shared<SweepVolumeSource>(*figure.sweep().sweepVolumeSource);
                        volume->initialAxes = result.sheets->axes;
                        figure.sweep().sweepVolumeSource = std::move(volume);
                    }
                    figure.sweep().sweepJobs.clear();
                    figure.sweep().sweepRuns.clear();
                    addSweepActivity(figure, status, archive, group, {}, result.sheets.get());
                }
                publish(std::move(startup));
                result.initialSweepCounter = group
                    ? sweepGroupCounter(path, result.sheets.get()) : sweepUpdateCounter(path);
                if (result.initialSweepCounter) *result.initialSweepCounter += double(sweepColourRevision());
                result.payload = std::make_shared<Payload>(buildSweepPayload(status, path.u8string(), view));
            } else if (resolvent) {
                result.payload = std::make_shared<Payload>(buildDocumentPayload(*resolvent, view, item.source));
            } else result.payload = std::make_shared<Payload>(backend_.loadPayload(item, view));
        }
        catch (const std::exception& error) { result.error = wide(error.what()); }
        return result;
    });
}

void Workbench::requestSheetPage() {
    if (taskActive_ || wantedSheetSource_.empty() || selected_ < 0) return;
    const auto target = std::exchange(wantedSheetSource_, {});
    auto item = activeItem();
    if (std::filesystem::u8path(item.source).parent_path().filename() == target.parent_path().filename()) {
        status_.finish("open-sheet");
        return;
    }
    if (pointTrajectoryPlot_) closePointTrajectoryPane();
    loadingSheetSource_ = target;
    item.source = target.u8string();
    item.id = target.parent_path().filename().u8string();
    const int selection = selected_;
    const std::string view = activeView_;
    taskActive_ = true;
    status_.progress("open-sheet", L"Loading bifurcation sheet…");
    task_ = std::async(std::launch::async, [target, item, selection, view] {
        SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
        AsyncResult result;
        result.itemIndex = selection;
        result.view = view;
        result.sources = {item};
        result.sheetTurn = true;
        try {
            const auto status = json::load(target.wstring());
            const auto root = std::filesystem::u8path(status.at("archive_root").string());
            result.sheets = std::make_shared<SweepSheetCatalog>(readSweepSheetCatalog(root, status));
            const bool composite = view == "sweep_composite" || view == "sweep_union";
            result.initialSweepCounter = composite ? sweepGroupCounter(target, result.sheets.get())
                                                   : sweepUpdateCounter(target);
            if (result.initialSweepCounter) *result.initialSweepCounter += double(sweepColourRevision());
            // Commit the selected sheet as soon as its navigation data is ready.
            // Rebuilding composite colour layers would delay the page turn even
            // though the current plot can render the new viewport on demand.
            result.payload = std::make_shared<Payload>(
                buildSweepPayload(status, target.u8string(), view));
        } catch (const std::exception& error) {
            result.error = wide(error.what());
        }
        return result;
    });
}

void Workbench::requestUpdate(std::function<Payload()> build) {
    if (taskActive_) { pendingUpdate_ = std::move(build); return; }
    pendingUpdate_ = {};
    const auto item = activeItem(); const auto index = selected_;
    const bool live = isLiveSolve(item);
    taskActive_ = true;
    if (!live) updateExportButtons();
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

void Workbench::observeSweepScheduler(std::shared_ptr<const SweepSchedulerSnapshot> snapshot) {
    if (!snapshot || snapshot->sweeps.empty()) return;
    const SweepSchedulerSnapshot::Sweep* primary = nullptr;
    std::size_t published = 0, publishingSweeps = 0, retried = 0;
    std::wstring publishedLabel, retryLabel, completedLabel, stalledLabel;
    std::size_t attemptNumber = 0;
    for (const auto& [id, sweep] : snapshot->sweeps) {
        const auto label = wide(sweep.label);
        if (sweep.running && (!primary || sweep.publishing > primary->publishing
            || (sweep.publishing == primary->publishing && sweep.running > primary->running))) primary = &sweep;
        if (sweepScheduler_) {
            const auto previous = sweepScheduler_->sweeps.find(id);
            if (previous != sweepScheduler_->sweeps.end()) {
                const auto& before = previous->second;
                if (sweep.publishedChunks > before.publishedChunks) {
                    published += sweep.publishedChunks - before.publishedChunks;
                    ++publishingSweeps;
                    publishedLabel = label;
                }
                if (sweep.state == "completed" && before.state != "completed") completedLabel = label;
                if ((sweep.state == "stalled" || sweep.state == "failed") && sweep.state != before.state)
                    stalledLabel = label + (sweep.state == "failed" ? L" needs attention" : L" has stalled");
            }
        }
        for (const auto& [job, attempt] : sweep.retryAttempts) {
            auto& observed = observedSweepRetries_[job];
            if (attempt <= observed) continue;
            observed = attempt;
            if (sweepScheduler_) {
                ++retried;
                attemptNumber = attempt;
                retryLabel = label;
            }
        }
    }
    sweepScheduler_ = std::move(snapshot);
    std::wstring update = std::move(stalledLabel);
    const auto append = [&](std::wstring message) {
        if (!update.empty()) update += L" · ";
        update += std::move(message);
    };
    if (retried == 1) append(retryLabel + L" resumed on attempt " + sweepCountText(attemptNumber));
    else if (retried > 1) append(sweepCountText(retried) + L" chunks resumed on retry");
    if (published) append((publishingSweeps == 1 ? publishedLabel + L" published " : L"Published ")
        + sweepCountText(published) + (published == 1 ? L" chunk" : L" chunks"));
    if (!completedLabel.empty()) append(completedLabel + L" complete");
    if (!update.empty()) status_.event(std::move(update));
    if (primary) {
        const auto fraction = primary->totalPoints
            ? std::optional<double>{static_cast<double>(primary->publishedPoints) / primary->totalPoints} : std::nullopt;
        std::wstring message = primary->publishing ? L"Publishing · " : L"Computing · ";
        message += wide(primary->label);
        if (primary->totalPoints)
            message += L" · " + sweepCountText(primary->publishedPoints) + L" of "
                + sweepCountText(primary->totalPoints) + L" points published";
        status_.background(std::move(message), fraction);
    } else status_.background({});
}

namespace {
double processorSeconds() {     // of all threads of this program
    FILETIME created, ended, kernel, user;
    if (!GetProcessTimes(GetCurrentProcess(), &created, &ended, &kernel, &user)) return 0;
    const auto ticks = [](const FILETIME& t) { return double((std::uint64_t(t.dwHighDateTime) << 32) | t.dwLowDateTime); };
    return (ticks(kernel) + ticks(user)) * 1e-7;
}
}  // namespace

void Workbench::watchSweep() {
    if (selected_ < 0 || static_cast<std::size_t>(selected_) >= catalog_.items.size()) return;
    const auto item = activeItem();
    if (item.kind != "sweep" || activeView_.rfind("sweep_", 0) != 0) {
        status_.background({});
        return;
    }
    if (taskActive_) return;
    auto* plot = plots_.shownSweepPlot();
    const bool volume = plot && plot->volumeShown();
    const auto key = item.source + "|" + activeView_ + (volume ? "|3d" : "");
    // A composite can have thousands of status files. Even the change check must not perform
    // file I/O on the input thread. One outstanding check bounds work during slow disk access.
    if (sweepCounterTask_.valid()) {
        if (sweepCounterTask_.wait_for(std::chrono::milliseconds(0)) != std::future_status::ready) return;
        auto [source, counter, activity, sheets, scheduler] = sweepCounterTask_.get();
        if (source == key && scheduler) observeSweepScheduler(std::move(scheduler));
        if (source == key && sheets) {
            const bool wasShown = showSweepSheetControls();
            sweepSheets_ = std::move(sheets);
            updatePageSelector();
            if (wasShown != showSweepSheetControls()) layout();
        }
        if (source == key && activity && plot) {
            plot->updateActivity(std::move(*activity));
            plotDragToolbar_.updateCoordinates();
            InvalidateRect(sweepEta_, nullptr, FALSE);
            InvalidateRect(plots_.handle(), nullptr, FALSE);
        }
        if (source == key && counter) {
            if (!sweepRefresh_) sweepRefresh_ = std::make_shared<SweepRefresh>();
            if (sweepRefresh_->observe(key, *counter)) retrySweepRefresh_ = true;
            // A minimized window catches up when it is opened again.
            if (retrySweepRefresh_ && !IsIconic(GetAncestor(window_, GA_ROOT)) && sweepRefresh_->due(double(GetTickCount64()) / 1000, processorSeconds(),
                    dynsyslab::core::settings::number("views", "live_refresh.cores"), dynsyslab::core::settings::number("views", "live_refresh.longest_seconds"))) {
                retrySweepRefresh_ = false;
                const auto view = activeView_;
                requestUpdate([this, item, view] {
                    const auto path = std::filesystem::absolute(backend_.resolveSource(item));
                    const auto status = dynsyslab::core::json::load(path.wstring());
                    return buildSweepPayload(status, path.u8string(), view);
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
            SweepWatchResult result{key, {}, Figure{}, {}, {}};
            const auto status = json::load(source.wstring());
            auto root = std::filesystem::u8path(status.at("archive_root").string());
            if (root.empty() || !std::filesystem::is_directory(root / L"sweeps"))
                root = source.parent_path().parent_path().parent_path();
            try { result.sheets = std::make_shared<SweepSheetCatalog>(readSweepSheetCatalog(root, status)); }
            catch (const std::exception&) {}
            const auto* sheet = volume ? nullptr : result.sheets.get();
            result.counter = group ? sweepGroupCounter(source, sheet) : sweepUpdateCounter(source);
            if (result.counter) *result.counter += double(sweepColourRevision());   // newer colours are a change too
            auto scheduler = std::make_shared<SweepSchedulerSnapshot>();
            addSweepActivity(*result.activity, status, root, group, {}, result.sheets.get(), volume, scheduler.get());
            result.scheduler = std::move(scheduler);
            return result;
        } catch (const std::exception&) {
            return SweepWatchResult{key, {}, {}, {}, {}};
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
    reloadCatalog();
}

void Workbench::reloadCatalog() {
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

void Workbench::watchLiveSolve() {
    if (selected_ < 0 || static_cast<std::size_t>(selected_) >= catalog_.items.size()) return;
    const auto& item = catalog_.items[static_cast<std::size_t>(selected_)];
    if (!isLiveSolve(item)) {
        liveSolveWatchKey_.clear();
        return;
    }
    if (taskActive_ || observablesActive_ || GetCapture() == plots_.handle() || GetTickCount64() < liveSolvePollAt_) return;
    liveSolvePollAt_ = GetTickCount64() + (activeView_ == "system_graphics" ? 1600 : 350);
    const auto path = backend_.resolveSource(item);
    const auto key = item.id + "|" + activeView_;
    std::error_code error;
    const auto modified = std::filesystem::last_write_time(path, error);
    if (error || (key == liveSolveWatchKey_ && modified == liveSolveModified_)) return;
    liveSolveWatchKey_ = key;
    liveSolveModified_ = modified;
    const auto view = activeView_;
    requestUpdate([path, view, node = liveSolveNode(item)] {
        return buildLiveSolvePayload(json::load(path.wstring()), view, path.u8string(), node);
    });
}

void Workbench::pollTask() {
    watchLiveSolve();
    pollKromActions();
    if (!taskActive_ && archiveView_ != archiveViewGeneration()) {   // "Local data only", or a place, was changed here or in another tab
        archiveView_ = archiveViewGeneration();
        storage_.refresh();
        layout();
        reloadCatalog();
    }
    if (!wantedSource_.empty() && !taskActive_ && !kromTask_.valid()) show(std::filesystem::path(wantedSource_));
    if (systemGraphicsExport_.valid() &&
        systemGraphicsExport_.wait_for(std::chrono::milliseconds(0)) == std::future_status::ready)
        status_.finish("system-graphics-export", systemGraphicsExport_.get());
    const auto* shownSweep = plots_.shownSweepPlot();
    status_.context(shownSweep ? shownSweep->statusContext() : std::wstring{});
    status_.tick();
    pollSweepSubmission();
    pollSweepCurves();
    pollConsolidation();
    pollPointTrajectory();
    refreshSweepWorkers();
    if (auto loading = std::atomic_exchange(&sweepLoadingPayload_, std::shared_ptr<SweepLoadProgress>{});
        loading && pendingView_.empty() && selected_ >= 0 && activeView_ == loading->payload->view
        && activeItem().source == loading->source) {
        const bool hadSheets = showSweepSheetControls();
        const bool hasOverview = arguments_.backgroundCheck && !firstSweepOverviewMs_
            && std::any_of(loading->payload->figures.begin(), loading->payload->figures.end(), [](const auto& figure) {
                return figure.sweep().sweepData && figure.sweep().sweepData->startupOverview;
            });
        const bool hasExactOverview = hasExactSweepOverview(*loading->payload);
        const auto recordOverview = [&] {
            const auto elapsed = GetTickCount64() - startupTick_;
            if (hasOverview) firstSweepOverviewMs_ = elapsed;
            if (arguments_.backgroundCheck && hasExactOverview && !firstExactSweepOverviewMs_)
                firstExactSweepOverviewMs_ = elapsed;
        };
        if (const auto* plot = plots_.shownSweepPlot()) {
            const auto view = plot->view(), home = plot->home();
            // Keep a positioned view on its exact trees. A newly available exact
            // payload can take over at the same zoom as soon as the drag ends.
            const bool atHome = view.x0 == home.x0 && view.x1 == home.x1
                && view.y0 == home.y0 && view.y1 == home.y1;
            if (hasExactOverview && plot->dragging()) {
                if (taskActive_ && task_.wait_for(std::chrono::milliseconds(0)) != std::future_status::ready) {
                    std::shared_ptr<SweepLoadProgress> empty;
                    std::atomic_compare_exchange_strong(&sweepLoadingPayload_, &empty, loading);
                }
            } else if (!plot->dragging() && (hasExactOverview || atHome)) {
                if (loading->sheets) sweepSheets_ = std::move(loading->sheets);
                plots_.updateSweepPayload(std::move(loading->payload));
                plotDragToolbar_.updateCoordinates();
                recordOverview();
            }
        } else {
            if (loading->sheets) sweepSheets_ = std::move(loading->sheets);
            plots_.setPayload(std::move(loading->payload));
            layout();
            plotDragToolbar_.updateCoordinates();
            recordOverview();
        }
        if (hadSheets != showSweepSheetControls()) layout();
        updatePageSelector();
    }
    if (catalogPending_ && !taskActive_
        && catalogTask_.wait_for(std::chrono::milliseconds(0)) == std::future_status::ready) {
        catalogPending_ = false;
        try { mergeCatalog(catalogTask_.get()); }
        catch (const std::exception&) {}   // the shown document stays; the tree keeps only it
        if (arguments_.backgroundCheck && plots_.hasPayload()) {
            finishBackgroundCheck(0);
            return;
        }
    }
    if (!taskActive_ || task_.wait_for(std::chrono::milliseconds(0)) != std::future_status::ready) return;
    AsyncResult result = task_.get(); taskActive_ = false;
    if(result.phaseContext) phaseCancellation_.reset();
    if (result.sheetTurn) {
        loadingSheetSource_.clear();
        status_.finish("open-sheet");
    }
    if (!pendingView_.empty()) { const auto view = pendingView_; requestView(view); return; }
    if (!wantedSheetSource_.empty() && selected_ >= 0) {
        const auto target = wantedSheetSource_;
        if (!result.sheetTurn || result.sources.empty()
            || std::filesystem::u8path(result.sources.front().source) != target) {
            requestSheetPage();
            if (taskActive_) return;
            if (result.sheetTurn) return;
        } else wantedSheetSource_.clear();
    }
    if (pendingUpdate_ && !result.sheetTurn) { requestUpdate(std::exchange(pendingUpdate_, {})); return; }
    if (result.sheetTurn) pendingUpdate_ = {};
    if (!result.error.empty()) {
        if (result.sheetTurn) {
            status_.event(L"Unable to open the requested sheet. " + result.error);
            return;
        }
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
        if (liveSolveWatchKey_.empty()) applyCatalog(std::move(*result.catalog));
        else mergeCatalog(std::move(*result.catalog));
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
    if (arguments_.backgroundCheck && !sweepPayloadReadyMs_ && result.payload
        && result.view.rfind("sweep_", 0) == 0) {
        sweepPayloadReadyMs_ = GetTickCount64() - startupTick_;
        if (!firstExactSweepOverviewMs_ && hasExactSweepOverview(*result.payload))
            firstExactSweepOverviewMs_ = sweepPayloadReadyMs_;
    }
    if (result.sheetTurn) {
        if (auto* plot = plots_.shownSweepPlot()) plot->retainPreferencesForNextSheet();
        sweepSheetSource_ = std::filesystem::u8path(result.sources.front().source);
    }
    if (result.sheets) sweepSheets_ = std::move(result.sheets);
    if (result.initialSweepCounter && !result.sources.empty()) {
        if (!sweepRefresh_) sweepRefresh_ = std::make_shared<SweepRefresh>();
        sweepRefresh_->observe(result.sources.front().source + "|" + result.view, *result.initialSweepCounter);
    }
    if (!result.observables && !result.phaseContext) {
        mainSources_ = std::move(result.sources);
        observablesWorkspace_ = {};
    }
    if (result.sheetTurn && result.payload) {
        // One populated sweep replaces the last while the Workbench controls
        // keep their state. Generic setPayload also resets unrelated panels.
        plots_.updateSweepPayload(result.payload);
        updateExportButtons();
        updatePageSelector();
        return;
    }
    auto previous = plots_.captureState();
    const bool kromUpdate = plots_.splitWorkspace() && result.payload && result.payload->layout == previous.payload->layout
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
    const bool liveUpdate = previous.payload && result.payload && !liveSolveWatchKey_.empty()
        && previous.payload->source == result.payload->source
        && previous.payload->view == result.payload->view;
    if (liveUpdate) {
        if (GetCapture() == plots_.handle()) {
            liveSolveModified_ = {};
            return;
        }
        previous.page = std::min(previous.page,
            std::max(0, static_cast<int>(result.payload->pageLabels.size()) - 1));
        previous.payload = result.payload;
        plots_.restoreState(std::move(previous));
        if (activeView_ == "system_graphics") {
            updateExportButtons();
            updatePageSelector();
        }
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
