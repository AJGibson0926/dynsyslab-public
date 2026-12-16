// Remote lease inputs and publication of a remote chunk (RemoteLease.hpp).
#include "RemoteLease.hpp"

#include "CampaignDesign.hpp"
#include "QueueContinuation.hpp"
#include "RemoteSupport.hpp"
#include "SweepDesign.hpp"

#include <dynsyslab/core/FileDigest.hpp>
#include <dynsyslab/core/SweepPack.hpp>
#include <dynsyslab/core/SweepResults.hpp>
#include <dynsyslab/core/Text.hpp>
#include <dynsyslab/workflow/Queue.hpp>

#include <algorithm>
#include <cstdio>
#include <stdexcept>

namespace dynsyslab::workflow::remote {

namespace fs = std::filesystem;

namespace {

fs::path database(const fs::path& root) { return root / L"job_manager" / L"state.sqlite"; }

std::string chunkKey(std::size_t first, std::size_t count) {
    char name[48];
    std::snprintf(name, sizeof(name), "%06zu-%06zu", first, first + count - 1);
    return name;
}

}  // namespace

bool SweepJobFilter::operator()(const core::JobRecord& job) {
    if (job.arrayId.rfind("array-", 0) != 0) return false;
    std::lock_guard<std::mutex> guard(lock_);
    const auto found = known_.find(job.arrayId);
    if (found != known_.end()) return found->second;
    std::error_code error;
    // Only a positive answer is cached: a sweep's status file appears just after its jobs are queued.
    const bool sweep = fs::exists(core::sweepStatusPath(root_, job.arrayId.substr(6)), error);
    if (sweep) known_[job.arrayId] = true;
    return sweep;
}

json::Value pointRecordJson(const core::SweepPointRecord& record) {
    return json::Value::Object{{"orbit_key", record.orbitKey}, {"settings_key", record.settingsKey},
        {"branch_key", record.branchKey}, {"coordinates", record.coordinatesJson}, {"coordinate", record.coordinate},
        {"start_index", static_cast<double>(record.startIndex)}, {"start_state_hash", record.startStateHash},
        {"origin", record.origin}, {"chunk_path", record.chunkPath}, {"orbit_row", static_cast<double>(record.orbitRow)},
        {"sweep_id", record.sweepId}, {"sample_count", static_cast<double>(record.sampleCount)},
        {"created_utc", record.createdUtc}, {"transient_cycles", static_cast<double>(record.transientCycles)}};
}

core::SweepPointRecord pointRecordFromJson(const json::Value& value) {
    core::SweepPointRecord record;
    record.orbitKey = value.at("orbit_key").string();
    record.settingsKey = value.at("settings_key").string();
    record.branchKey = value.at("branch_key").string();
    record.coordinatesJson = value.at("coordinates").string();
    record.coordinate = value.at("coordinate").number();
    record.startIndex = static_cast<std::size_t>(value.at("start_index").number());
    record.startStateHash = value.at("start_state_hash").string();
    record.origin = value.at("origin").number();
    record.chunkPath = value.at("chunk_path").string();
    record.orbitRow = static_cast<std::size_t>(value.at("orbit_row").number());
    record.sweepId = value.at("sweep_id").string();
    record.sampleCount = static_cast<std::size_t>(value.at("sample_count").number());
    record.createdUtc = value.at("created_utc").string();
    record.transientCycles = static_cast<long long>(value.at("transient_cycles").number(-1.0));
    return record;
}

std::string LeaseDigests::get(const fs::path& root, const std::string& relative) {
    {
        std::lock_guard<std::mutex> guard(mutex_);
        const auto known = digests_.find(relative);
        if (known != digests_.end()) return known->second;
    }
    auto digest = core::sha256File(root / fs::u8path(relative));
    std::lock_guard<std::mutex> guard(mutex_);
    return digests_.try_emplace(relative, std::move(digest)).first->second;
}

LeaseInputs sweepLeaseInputs(const json::Value& job, const fs::path& archiveRoot, LeaseDigests& digests) {
    const auto resolved = detail::resolveJobDesign(job);
    const auto context = detail::sweepKeyContext(resolved);
    const auto [first, count] = detail::campaignPointRange(resolved);
    const auto orbits = detail::sweepOrbits(resolved, context, first, count);
    core::SweepPointIndex index(database(archiveRoot));
    std::map<std::string, core::SweepPointRecord> chosen;
    std::vector<std::string> keys;
    for (const auto& orbit : orbits) keys.push_back(orbit.orbitKey);
    for (auto& [key, record] : index.find(keys)) chosen.emplace(key, std::move(record));
    if (!keys.empty() && std::all_of(keys.begin(), keys.end(), [&](const auto& key) { return chosen.count(key); }))
        return {{}, {}, true};
    if (context.settings.continuation) {
        // Match the continuation step in SweepChunk: an ordinary point starts at its
        // predecessor. Only a line joining an existing branch starts at the origin.
        const auto starts = orbits.size() / count;
        std::map<std::string, std::vector<std::pair<double, double>>> spans;
        std::vector<std::string> previousKeys;
        for (std::size_t local = 0; local < count; ++local) {
            const auto point = first + local;
            const bool lineStart = point % context.line == 0;
            const auto before = lineStart ? point :
                detail::sweepPreviousPoint(point, context.line, context.settings.segments);
            const auto external = before < first ?
                detail::sweepOrbits(resolved, context, before, 1) : decltype(orbits){};
            for (std::size_t start = 0; start < starts; ++start) {
                const auto& orbit = orbits[local * starts + start];
                double from = orbit.origin;
                if (!lineStart) {
                    const auto& previous = before < first ? external[start] : orbits[(before - first) * starts + start];
                    if (before < first) previousKeys.push_back(previous.orbitKey);
                    if (before != point - 1) continue;  // a progressive segment uses only its coarse predecessor
                    from = previous.coordinate;
                }
                if (from != orbit.coordinate)
                    spans[orbit.branchKey].emplace_back(std::min(from, orbit.coordinate), std::max(from, orbit.coordinate));
            }
        }
        for (auto& [key, record] : index.find(previousKeys)) chosen.emplace(key, std::move(record));
        for (const auto& [branch, ranges] : spans)
            for (auto& record : index.byBranch(branch))
                if (std::any_of(ranges.begin(), ranges.end(), [&](const auto& range) {
                    return record.coordinate >= range.first && record.coordinate <= range.second;
                }))
                    chosen.emplace(record.orbitKey, std::move(record));
    }
    LeaseInputs inputs;
    std::map<std::string, bool> files;
    for (const auto& [key, record] : chosen) {
        inputs.records.push_back(pointRecordJson(record));
        if (context.settings.continuation && !record.chunkPath.empty()) files[record.chunkPath] = true;
    }
    for (const auto& [relative, unused] : files) {
        const auto path = archiveRoot / fs::u8path(relative);
        std::error_code error;
        if (fs::is_regular_file(path, error)) {
            const auto digest = digests.get(archiveRoot, relative);
            inputs.files.emplace_back(json::Value::Object{{"path", relative}, {"sha256", digest},
                {"size", static_cast<double>(fs::file_size(path))}});
        } else if (const auto packed = core::packedSweepChunkInfo(path)) {
            inputs.files.emplace_back(json::Value::Object{{"path", relative}, {"sha256", packed->sha256},
                {"size", static_cast<double>(packed->bytes)}});
        }
    }
    return inputs;
}

fs::path chunkRelativePath(const json::Value& job) {
    const auto [first, count] = detail::campaignPointRange(job);
    const auto id = job.at("campaign").at("id").string();
    if (id.empty() || !count) throw std::invalid_argument("not a sweep chunk job");
    return fs::path(L"sweeps") / core::wide(id) / L"chunks" / core::wide(core::sweepChunkFileName(first, first + count - 1));
}

void writeRemoteHeartbeat(const fs::path& archiveRoot, const LeaseHeartbeat& chunk, const std::string& host,
                          double pointsDone, double currentFraction) {
    const auto [campaign, first, count] = chunk;
    const auto path = archiveRoot / L"sweeps" / core::wide(campaign) / L"running" / core::wide(chunkKey(first, count) + ".json");
    writeJsonAtomic(path, json::Value::Object{
        {"schema", "dynsyslab.sweep-heartbeat/v1"}, {"first_point", static_cast<double>(first)},
        {"point_count", static_cast<double>(count)}, {"points_done", pointsDone},
        {"current_fraction", currentFraction}, {"process_id", 0.0}, {"host", host}, {"remote", true},
        {"heartbeat_utc", utcNow()}});
}

json::Value publishRemoteChunk(const fs::path& archiveRoot, const PublishRequest& request) {
    const auto& record = request.job;
    const auto manifest = json::parse(record.manifestJson);
    const auto resolved = detail::resolveJobDesign(manifest);
    if (!detail::isSweepJob(resolved)) throw std::invalid_argument("job " + record.id + " is not a sweep chunk");
    const auto [first, count] = detail::campaignPointRange(resolved);
    const auto target = archiveRoot / chunkRelativePath(resolved);
    if (request.hasArchive) {
        auto partial = target;
        partial += core::wide(".upload-" + randomHex(4));
        fs::create_directories(target.parent_path());
        writeBytesAtomic(partial, request.archiveBytes);
        try {
            const auto chunk = core::readSweepChunk(partial);
            if (chunk.sweepId != resolved.at("campaign").at("id").string() || chunk.firstPoint != first
                || chunk.pointCount != count)
                throw std::invalid_argument("the uploaded archive belongs to another chunk");
        } catch (...) {
            std::error_code ignored;
            fs::remove(partial, ignored);
            throw std::invalid_argument("the uploaded archive is not this chunk's sweep archive");
        }
        std::error_code error;
        if (core::sweepChunkAvailable(target)) fs::remove(partial, error);  // another attempt published it first
        else fs::rename(partial, target);
    } else if (!core::sweepChunkAvailable(target)) {
        const auto context = detail::sweepKeyContext(resolved);
        std::vector<std::string> keys;
        for (const auto& orbit : detail::sweepOrbits(resolved, context, first, count)) keys.push_back(orbit.orbitKey);
        const auto known = core::SweepPointIndex(database(archiveRoot)).find(keys);
        const auto absent = std::count_if(keys.begin(), keys.end(), [&](const auto& key) { return !known.count(key); });
        if (absent)
            throw std::invalid_argument("no archive was uploaded but " + std::to_string(absent)
                                        + " orbits of the chunk are unknown");
    }
    // The local publication path: the chunk finds its archive and records it (no recomputation).
    core::JobStore store(database(archiveRoot));
    const auto job = detail::queuedJob(manifest, archiveRoot, record.id, 0.0);
    const auto progress = archiveRoot / L"job_manager" / L"progress" / core::wide(record.id + ".json");
    auto checkpointed = detail::runCheckpointed(job, archiveRoot, record.id, progress, nullptr);
    auto summary = queueRunJson(checkpointed.run);
    summary.at("remote") = request.remote;
    store.complete(record.id, json::dump(summary));
    return summary;
}

}  // namespace dynsyslab::workflow::remote
