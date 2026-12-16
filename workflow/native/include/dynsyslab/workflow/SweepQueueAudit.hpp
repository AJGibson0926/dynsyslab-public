#pragma once

#include <dynsyslab/workflow/Json.hpp>

#include <filesystem>
#include <memory>

namespace dynsyslab::workflow {

[[nodiscard]] json::Value sweepQueueAudit(const std::filesystem::path& archiveRoot, bool latest = false);

// A cancellable, low-priority observer operating separately from claims, publication and lease status.
class SweepQueueAuditMonitor {
public:
    explicit SweepQueueAuditMonitor(const std::filesystem::path& archiveRoot, bool enabled = true);
    ~SweepQueueAuditMonitor();
    SweepQueueAuditMonitor(const SweepQueueAuditMonitor&) = delete;
    SweepQueueAuditMonitor& operator=(const SweepQueueAuditMonitor&) = delete;

    void stop();

private:
    struct Implementation;
    std::unique_ptr<Implementation> implementation_;
};

}  // namespace dynsyslab::workflow
