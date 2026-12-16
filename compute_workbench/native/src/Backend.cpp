#include "dynsyslab_compute/Backend.hpp"
#include "dynsyslab_viewer/ArchiveView.hpp"
#include <dynsyslab/core/ArchiveDeduplication.hpp>
#include <dynsyslab/core/ArchiveIndex.hpp>
#include <dynsyslab/workflow/Plan.hpp>
#include <dynsyslab/workflow/Run.hpp>
#include "dynsyslab_viewer/Json.hpp"
#include "LiveSolvePublisher.hpp"

#include <stdexcept>
#include <utility>

namespace dsl::compute {

Registry Backend::loadRegistry() const {
    return loadRegistry(loadCatalog());
}

Registry Backend::loadRegistry(const dsl::Catalog& catalog) const {
    if (!config_.registry.empty() && std::filesystem::is_regular_file(config_.registry)) {
        try { return Registry::load(config_.registry.wstring()); }
        catch (const std::exception&) { /* Prefer a valid built-in native registry. */ }
    }
    return Registry::builtin(catalog);
}
dsl::Catalog Backend::loadCatalog() const {
    auto indexed = dsl::Catalog::indexed(config_.projectRoot, config_.archiveRoot, dsl::localArchivesOnly());
    // An index without one local record is a complete, empty list: the archive is not walked for it.
    if (!indexed.items.empty() || !indexed.projectRoot.empty()) return indexed;
    if (!config_.catalog.empty() && std::filesystem::is_regular_file(config_.catalog)) {
        try { return dsl::Catalog::load(config_.catalog.wstring()); }
        catch (const std::exception&) { /* Fall through to native discovery. */ }
    }
    return dsl::Catalog::scan(config_.projectRoot, config_.archiveRoot);
}

dsl::Catalog Backend::refreshCatalog() const {
    (void)dynsyslab::core::reconcileArchiveIndex(config_.archiveRoot);
    return loadCatalog();
}

std::wstring Backend::execute(const std::string& action, const std::string& jobJson,
                              const std::filesystem::path& progress,
                              dynsyslab::core::CancellationProbe cancellation,
                              const std::filesystem::path& liveSource) const {
    const auto root = dsl::json::parse(jobJson);
    if (action == "plan") return L"Native plan\r\n\r\n"
        + dsl::wide(dsl::json::dump(dynsyslab::workflow::planJob(root)))
        + L"\r\n\r\nPython required: no";
    dynsyslab::core::ExecutionContext execution;execution.cancellation=std::move(cancellation);
    LiveSolvePublisher publisher(liveSource, root.at("label").string("Solve"));
    publisher.plan(root);
    if (!liveSource.empty()) execution.trajectoryHeartbeat =
        [&](const auto& samples) { publisher.publish(samples); };
    try {
        dynsyslab::workflow::validateJob(root);
        auto result = dynsyslab::workflow::executeJob(root, config_.archiveRoot, progress,
            execution.cancellation || execution.trajectoryHeartbeat ? &execution : nullptr);
        publisher.finish("Complete", result.archives);
        return result.summary;
    } catch (const dynsyslab::core::ExecutionCancelled&) {
        publisher.finish("Cancelled");
        throw;
    } catch (...) {
        publisher.finish("Solve failed");
        throw;
    }
}

std::vector<dynsyslab::core::JobRecord> Backend::queueJobs() const {
    return dynsyslab::workflow::JobQueue(config_.archiveRoot).list();
}

std::string Backend::submitQueued(const std::string& jobJson) const {
    return dynsyslab::workflow::JobQueue(config_.archiveRoot).submit(
        dsl::json::parse(jobJson));
}

dynsyslab::core::JobRecord Backend::cancelQueued(const std::string& id) const {
    return dynsyslab::workflow::JobQueue(config_.archiveRoot).cancel(id);
}

std::size_t Backend::recoverQueued(double ageSeconds) const {
    return dynsyslab::workflow::JobQueue(config_.archiveRoot).recoverStale(ageSeconds);
}

dynsyslab::workflow::QueueRunResult Backend::runNextQueued(
    const std::filesystem::path& progress,
    dynsyslab::core::CancellationProbe cancellation) const {
    return dynsyslab::workflow::JobQueue(config_.archiveRoot).runNext(
        "dynsyslab-native-ui",progress,{},std::move(cancellation));
}

std::wstring Backend::auditArchive(
    const dynsyslab::core::ArchiveAuditScope& scope) const {
    return dsl::wide(dynsyslab::core::archiveAuditJson(
        dynsyslab::core::auditArchives(config_.archiveRoot, scope), scope));
}

std::wstring Backend::deduplicateArchive(
    const dynsyslab::core::ArchiveAuditScope& scope, bool apply) const {
    const auto result = dynsyslab::core::deduplicateArchives(
        config_.archiveRoot, scope, apply);
    if (apply) (void)dynsyslab::core::reconcileArchiveIndex(config_.archiveRoot);
    return dsl::wide(dynsyslab::core::archiveDeduplicationJson(result));
}

std::wstring Backend::importLegacyCsv(
    const std::filesystem::path& source,
    const dynsyslab::core::LegacyCsvImportOptions& options) const {
    const auto result = dynsyslab::core::importLegacyDynBatchCsv(
        source, config_.archiveRoot, options);
    (void)dynsyslab::core::indexArchiveFiles(config_.archiveRoot, result.archives);
    return dsl::wide(dsl::json::dump(result.summary()));
}

ProgressStatus Backend::progress(const std::filesystem::path& path) const {
    ProgressStatus result;
    if (path.empty() || !std::filesystem::is_regular_file(path)) return result;
    try {
        const auto root = dsl::json::load(path.wstring());
        if (root.at("schema").string() != "dynsyslab.compute-progress/v1") return result;
        result.available = true;
        result.determinate = root.at("determinate").boolean();
        result.percent = root.at("percent").number();
        result.estimatedRemainingSeconds = root.at("estimated_remaining_seconds").number(-1.0);
        result.completedTrajectories = static_cast<int>(root.at("completed_trajectories").number());
        result.plannedTrajectories = static_cast<int>(root.at("planned_trajectories").number());
        result.state = dsl::wide(root.at("state").string());
        result.message = dsl::wide(root.at("message").string());
    } catch (...) {
        // Atomic writers make this rare; a later UI poll retries naturally.
    }
    return result;
}

}  // namespace dsl::compute
