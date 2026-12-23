#pragma once
// Coordinator side of generic remote jobs (RemoteJobs.hpp, docs/architecture/REMOTE_JOBS.md): a small file-based
// store under <archive root>/job_manager/remote/ (jobs/<id>/{spec,state}.json, out/, blobs/<sha256>) and the
// /v1/gjob/ routes over it. A coordinator restart loses nothing: every state change is a file write.

#include "RemoteHttp.hpp"

#include <dynsyslab/workflow/RemoteJobs.hpp>

#include <functional>
#include <map>
#include <mutex>
#include <string>

namespace dynsyslab::workflow::remote {

struct JobServiceOptions {
    std::filesystem::path folder;          // job_manager/remote
    std::string token;                     // never stored in a spec or a log
    std::string buildDigest;               // a worker must run this build
    std::size_t slotsPerHost{4};           // cap on slots one worker host may hold at once
    double leaseSeconds{120.0};
    std::size_t maxAttempts{3};            // lost leases requeue this many times
    std::function<std::string(const std::string&)> hostPolicy;   // "active", "drain" or "revoked"
};

class RemoteJobService {
public:
    explicit RemoteJobService(JobServiceOptions options);
    // The /v1/gjob/... routes (the caller has already checked the token).
    [[nodiscard]] HttpResponse handle(const HttpRequest& request);
    // Requeues leases silent for leaseSeconds (failing a job after maxAttempts); returns how many.
    std::size_t steward();
    [[nodiscard]] json::Value summary();   // {queued, leased, done, failed, cancelled, hosts_polling, slots_used}
private:
    JobServiceOptions options_;
    std::mutex lock_;
    std::map<std::string, double> polled_;   // host -> unix seconds of its last lease request

    [[nodiscard]] std::filesystem::path jobDir(const std::string& id) const;
    [[nodiscard]] json::Value readState(const std::string& id) const;
    void writeState(const std::string& id, const json::Value& state) const;
    [[nodiscard]] std::vector<std::string> ids() const;
    [[nodiscard]] bool hasBlob(const std::string& sha) const;
    [[nodiscard]] std::size_t slotsUsed(const std::string& host) const;
    [[nodiscard]] bool leaseMatches(const json::Value& state, const json::Value& body) const;

    HttpResponse submit(const json::Value& body);
    HttpResponse blob(const HttpRequest& request);
    HttpResponse lease(const json::Value& body);
    HttpResponse input(const json::Value& body);
    HttpResponse beat(const json::Value& body);
    HttpResponse output(const HttpRequest& request);
    HttpResponse done(const json::Value& body);
    HttpResponse release(const json::Value& body);
    HttpResponse cancel(const json::Value& body);
    HttpResponse status(const json::Value& body);
    HttpResponse fetch(const json::Value& body);
    HttpResponse capacity();
};

}  // namespace dynsyslab::workflow::remote
