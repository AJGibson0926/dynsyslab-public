// Coordinator store and routes for generic remote jobs (RemoteJobStore.hpp, docs/architecture/REMOTE_JOBS.md).
#include "RemoteJobStore.hpp"

#include "RemoteSupport.hpp"

#include <dynsyslab/core/FileDigest.hpp>
#include <dynsyslab/core/Text.hpp>

#include <algorithm>
#include <cstdlib>

namespace dynsyslab::workflow::remote {

namespace fs = std::filesystem;

namespace {

HttpResponse reply(int status, json::Value body) {
    if (body.at("schema").isNull()) body.at("schema") = "dynsyslab.remote-job-reply/v1";
    return {status, {}, json::dump(body), {}};
}
HttpResponse refuse(int status, const std::string& error) { return reply(status, json::Value::Object{{"error", error}}); }

bool hex64(const std::string& text) {
    return text.size() == 64 && std::all_of(text.begin(), text.end(), [](unsigned char c) { return std::isxdigit(c) != 0; });
}
std::string tail(const std::string& text, std::size_t limit) { return text.size() > limit ? text.substr(text.size() - limit) : text; }
std::size_t count(const json::Value& state, const char* key) { return static_cast<std::size_t>(std::max(1.0, state.at(key).number(1.0))); }

}  // namespace

RemoteJobService::RemoteJobService(JobServiceOptions options) : options_(std::move(options)) {
    fs::create_directories(options_.folder / L"jobs");
    fs::create_directories(options_.folder / L"blobs");
}

fs::path RemoteJobService::jobDir(const std::string& id) const { return options_.folder / L"jobs" / core::wide(id); }

json::Value RemoteJobService::readState(const std::string& id) const { return readJsonFile(jobDir(id) / L"state.json"); }

void RemoteJobService::writeState(const std::string& id, const json::Value& state) const {
    writeJsonAtomic(jobDir(id) / L"state.json", state);
}

std::vector<std::string> RemoteJobService::ids() const {
    std::vector<std::pair<std::string, std::string>> found;
    std::error_code error;
    for (const auto& entry : fs::directory_iterator(options_.folder / L"jobs", error)) {
        if (!entry.is_directory()) continue;
        const auto id = entry.path().filename().u8string();
        found.emplace_back(readState(id).at("submitted_utc").string(), id);
    }
    std::sort(found.begin(), found.end());
    std::vector<std::string> result;
    for (auto& item : found) result.push_back(std::move(item.second));
    return result;
}

bool RemoteJobService::hasBlob(const std::string& sha) const { return fs::exists(options_.folder / L"blobs" / core::wide(sha)); }

std::size_t RemoteJobService::slotsUsed(const std::string& host) const {
    std::size_t used = 0;
    for (const auto& id : ids()) {
        const auto state = readState(id);
        if (state.at("state").string() == "leased" && (host.empty() || state.at("host").string() == host)) used += count(state, "threads");
    }
    return used;
}

bool RemoteJobService::leaseMatches(const json::Value& state, const json::Value& body) const {
    return state.at("state").string() == "leased" && state.at("worker").string() == body.at("worker").string()
        && static_cast<std::size_t>(state.at("attempt").number()) == static_cast<std::size_t>(body.at("attempt").number(-1));
}

HttpResponse RemoteJobService::submit(const json::Value& body) {
    const auto spec = RemoteJobSpec::fromJson(body.at("spec"));
    if (const auto problem = remoteJobProblem(spec, options_.token); !problem.empty()) return refuse(422, problem);
    const auto id = spec.id();
    std::lock_guard<std::mutex> guard(lock_);
    auto state = readState(id);
    const bool existing = !state.isNull();
    if (existing && body.at("retry").boolean() && (state.at("state").string() == "failed" || state.at("state").string() == "cancelled")) {
        state.at("state") = "queued"; state.at("error") = ""; state.at("cancel_requested") = false;
        writeState(id, state);
    } else if (!existing) {
        fs::create_directories(jobDir(id));
        writeJsonAtomic(jobDir(id) / L"spec.json", spec.toJson());
        state = json::Value::Object{{"id", id}, {"name", body.at("name").string()}, {"target_host", body.at("target_host").string()}, {"op", spec.op}, {"state", "queued"},
            {"attempt", 0.0}, {"threads", static_cast<double>(spec.threads)}, {"submitted_utc", utcNow()},
            {"worker", ""}, {"host", ""}, {"beat_utc", ""}, {"heartbeat", ""}, {"cpu", 0.0}, {"exit", -1.0},
            {"seconds", 0.0}, {"error", ""}, {"outputs", json::Value::Array{}}, {"cancel_requested", false}};
        writeState(id, state);
    }
    json::Value::Array missing;
    for (const auto& file : spec.inputs) if (!hasBlob(file.sha256)) missing.emplace_back(file.sha256);
    state.at("existing") = existing;
    state.at("missing") = json::Value(std::move(missing));
    return reply(200, state);
}

HttpResponse RemoteJobService::blob(const HttpRequest& request) {
    const auto sha = request.header("x-dynsyslab-sha256");
    if (!hex64(sha)) return refuse(400, "blob without a SHA-256");
    if (static_cast<double>(request.body.size()) > kRemoteJobMaxInputBytes) return refuse(413, "input larger than the 64 MiB limit");
    if (core::sha256Text(request.body) != sha) return refuse(422, "digest mismatch: the upload was damaged; send it again");
    std::lock_guard<std::mutex> guard(lock_);
    if (!hasBlob(sha)) writeBytesAtomic(options_.folder / L"blobs" / core::wide(sha), request.body);
    return reply(200, json::Value::Object{{"ok", true}, {"bytes", static_cast<double>(request.body.size())}});
}

HttpResponse RemoteJobService::lease(const json::Value& body) {
    const auto host = body.at("host").string();
    if (host.empty()) return refuse(400, "lease names no host");
    if (body.at("build_digest").string() != options_.buildDigest) return refuse(409, "build mismatch: rerun the bootstrap on the worker");
    std::lock_guard<std::mutex> guard(lock_);
    polled_[host] = unixSeconds();
    const auto policy = options_.hostPolicy ? options_.hostPolicy(host) : std::string("active");
    if (policy != "active") return reply(200, json::Value::Object{{"job", json::Value()}});
    const auto used = slotsUsed(host);
    for (const auto& id : ids()) {
        auto state = readState(id);
        if (state.at("state").string() != "queued") continue;
        if (!state.at("target_host").string().empty() && state.at("target_host").string() != host) continue;
        const auto spec = RemoteJobSpec::fromJson(readJsonFile(jobDir(id) / L"spec.json"));
        if (used + spec.threads > options_.slotsPerHost) continue;
        if (!std::all_of(spec.inputs.begin(), spec.inputs.end(), [&](const RemoteJobFile& f) { return hasBlob(f.sha256); })) continue;
        const auto attempt = static_cast<std::size_t>(state.at("attempt").number()) + 1;
        const auto worker = remoteWorkerName(host, static_cast<std::size_t>(body.at("slot").number()));
        state.at("state") = "leased"; state.at("attempt") = static_cast<double>(attempt); state.at("worker") = worker;
        state.at("host") = host; state.at("leased_utc") = utcNow(); state.at("beat_utc") = utcNow();
        writeState(id, state);
        return reply(200, json::Value::Object{{"job", json::Value::Object{{"id", id}, {"name", state.at("name")},
            {"attempt", static_cast<double>(attempt)}, {"worker", worker}, {"spec", spec.toJson()}}}});
    }
    return reply(200, json::Value::Object{{"job", json::Value()}});
}

HttpResponse RemoteJobService::input(const json::Value& body) {
    const auto id = body.at("job_id").string(), sha = body.at("sha256").string();
    std::lock_guard<std::mutex> guard(lock_);
    const auto state = readState(id);
    if (state.isNull() || !leaseMatches(state, body)) return refuse(409, "the lease is no longer this worker's");
    const auto spec = RemoteJobSpec::fromJson(readJsonFile(jobDir(id) / L"spec.json"));
    if (std::none_of(spec.inputs.begin(), spec.inputs.end(), [&](const RemoteJobFile& f) { return f.sha256 == sha; }) || !hasBlob(sha))
        return refuse(404, "no such input");
    return {200, {{"content-type", "application/octet-stream"}}, {}, options_.folder / L"blobs" / core::wide(sha)};
}

HttpResponse RemoteJobService::beat(const json::Value& body) {
    const auto id = body.at("job_id").string();
    std::lock_guard<std::mutex> guard(lock_);
    auto state = readState(id);
    if (state.isNull() || !leaseMatches(state, body)) return reply(200, json::Value::Object{{"continue", false}, {"reason", "the lease is no longer this worker's"}});
    state.at("beat_utc") = utcNow();
    state.at("cpu") = body.at("cpu").number();
    state.at("heartbeat") = tail(body.at("heartbeat").string(), 400);
    writeState(id, state);
    const bool stop = state.at("cancel_requested").boolean();
    return reply(200, json::Value::Object{{"continue", !stop}, {"reason", stop ? "cancelled" : ""}});
}

HttpResponse RemoteJobService::output(const HttpRequest& request) {
    const auto id = request.header("x-dynsyslab-job"), path = request.header("x-dynsyslab-path"), sha = request.header("x-dynsyslab-sha256");
    json::Value who = json::Value::Object{{"worker", request.header("x-dynsyslab-worker")},
        {"attempt", static_cast<double>(std::atoll(request.header("x-dynsyslab-attempt").c_str()))}};
    if (core::sha256Text(request.body) != sha) return refuse(422, "digest mismatch: the upload was damaged; send it again");
    std::lock_guard<std::mutex> guard(lock_);
    const auto state = readState(id);
    if (state.isNull() || !leaseMatches(state, who)) return refuse(409, "the lease is no longer this worker's");
    const auto spec = RemoteJobSpec::fromJson(readJsonFile(jobDir(id) / L"spec.json"));
    const bool known = path == "stdout.txt" || path == "stderr.txt" || std::find(spec.outputs.begin(), spec.outputs.end(), path) != spec.outputs.end();
    if (!known) return refuse(422, "'" + path.substr(0, 60) + "' is not a declared output");
    writeBytesAtomic(jobDir(id) / L"out" / core::wide(path), request.body);
    return reply(200, json::Value::Object{{"ok", true}});
}

HttpResponse RemoteJobService::done(const json::Value& body) {
    const auto id = body.at("job_id").string();
    std::lock_guard<std::mutex> guard(lock_);
    auto state = readState(id);
    if (state.isNull()) return refuse(404, "no such job");
    if (state.at("state").string() == "done" && state.at("worker").string() == body.at("worker").string())
        return reply(200, json::Value::Object{{"ok", true}, {"duplicate", true}, {"state", "done"}});   // idempotent
    if (!leaseMatches(state, body)) return refuse(409, "the lease is no longer this worker's");
    const auto spec = RemoteJobSpec::fromJson(readJsonFile(jobDir(id) / L"spec.json"));
    const double code = body.at("exit").number(-1);
    json::Value::Array outputs;
    std::string error;
    for (auto name : [&] { auto all = spec.outputs; all.push_back("stdout.txt"); all.push_back("stderr.txt"); return all; }()) {
        const auto file = jobDir(id) / L"out" / core::wide(name);
        if (!fs::is_regular_file(file)) { if (code == 0 && name != "stdout.txt" && name != "stderr.txt") error = "missing output " + name; continue; }
        outputs.emplace_back(json::Value::Object{{"path", name}, {"sha256", core::sha256File(file)},
                                                 {"size", static_cast<double>(fs::file_size(file))}});
    }
    for (const auto& item : body.at("outputs").array()) {   // the worker's own list must agree with what arrived
        const auto found = std::find_if(outputs.begin(), outputs.end(), [&](const json::Value& v) { return v.at("path").string() == item.at("path").string(); });
        if (found == outputs.end() || found->at("sha256").string() != item.at("sha256").string()) error = "output " + item.at("path").string() + " did not arrive intact";
    }
    if (code != 0 && error.empty()) error = code == 124 ? "timed out after " + std::to_string(static_cast<long long>(spec.timeoutSeconds)) + " s"
        : "exit code " + std::to_string(static_cast<long long>(code)) + ": " + tail(body.at("stderr_tail").string(), 300);
    state.at("state") = error.empty() ? "done" : "failed";
    state.at("exit") = code; state.at("error") = error; state.at("ended_utc") = utcNow();
    state.at("cpu") = body.at("cpu").number(); state.at("seconds") = body.at("seconds").number();
    state.at("outputs") = json::Value(std::move(outputs));
    state.at("remote") = json::Value::Object{{"host", state.at("host")}, {"worker", state.at("worker")},
        {"machine", body.at("machine")}, {"build_digest", options_.buildDigest}};
    writeState(id, state);
    return reply(200, json::Value::Object{{"ok", true}, {"state", state.at("state")}, {"error", error}});
}

HttpResponse RemoteJobService::release(const json::Value& body) {
    const auto id = body.at("job_id").string();
    std::lock_guard<std::mutex> guard(lock_);
    auto state = readState(id);
    if (state.isNull() || !leaseMatches(state, body)) return reply(200, json::Value::Object{{"ok", false}});
    state.at("state") = "queued"; state.at("worker") = ""; state.at("host") = "";
    state.at("error") = "given back: " + body.at("reason").string("worker stopped");
    writeState(id, state);
    return reply(200, json::Value::Object{{"ok", true}});
}

HttpResponse RemoteJobService::cancel(const json::Value& body) {
    const auto id = body.at("job_id").string();
    std::lock_guard<std::mutex> guard(lock_);
    auto state = readState(id);
    if (state.isNull()) return refuse(404, "no such job");
    const auto now = state.at("state").string();
    if (now == "queued") { state.at("state") = "cancelled"; state.at("ended_utc") = utcNow(); }
    else if (now == "leased") state.at("cancel_requested") = true;   // the worker's next heartbeat learns it
    writeState(id, state);
    return reply(200, state);
}

HttpResponse RemoteJobService::status(const json::Value& body) {
    std::lock_guard<std::mutex> guard(lock_);
    if (body.at("all").boolean()) {
        json::Value::Array jobs;
        for (const auto& id : ids()) jobs.emplace_back(readState(id));
        return reply(200, json::Value::Object{{"jobs", json::Value(std::move(jobs))}});
    }
    auto state = readState(body.at("job_id").string());
    if (state.isNull()) return refuse(404, "no such job");
    if (state.at("state").string() == "leased") state.at("beat_age_seconds") = secondsSinceUtc(state.at("beat_utc").string());
    return reply(200, state);
}

HttpResponse RemoteJobService::fetch(const json::Value& body) {
    const auto id = body.at("job_id").string(), path = body.at("path").string();
    std::lock_guard<std::mutex> guard(lock_);
    const auto state = readState(id);
    if (state.isNull() || (state.at("state").string() != "done" && state.at("state").string() != "failed")) return refuse(409, "the job has no results yet");
    const auto known = std::any_of(state.at("outputs").array().begin(), state.at("outputs").array().end(),
                                   [&](const json::Value& v) { return v.at("path").string() == path; });
    const auto file = jobDir(id) / L"out" / core::wide(path);
    if (!known || !fs::is_regular_file(file)) return refuse(404, "no such output");
    return {200, {{"content-type", "application/octet-stream"}}, {}, file};
}

HttpResponse RemoteJobService::capacity() {
    std::lock_guard<std::mutex> guard(lock_);
    double polling = 0, queued = 0;
    for (const auto& [host, when] : polled_)
        if (unixSeconds() - when < 30.0 && (!options_.hostPolicy || options_.hostPolicy(host) == "active")) polling += 1;
    for (const auto& id : ids()) if (readState(id).at("state").string() == "queued") queued += 1;
    const double slots = polling * static_cast<double>(options_.slotsPerHost), used = static_cast<double>(slotsUsed({}));
    return reply(200, json::Value::Object{{"slots", slots}, {"used", used}, {"free", std::max(0.0, slots - used)},
                                          {"hosts_polling", polling}, {"queued", queued}});
}

HttpResponse RemoteJobService::handle(const HttpRequest& request) {
    if (request.method != "POST") return refuse(404, "no such endpoint");
    const auto host = remoteWorkerHost(request.header("x-dynsyslab-worker"));
    try {
        if (request.target == "/v1/gjob/blob") return blob(request);
        if (request.target == "/v1/gjob/output") {
            if (options_.hostPolicy && options_.hostPolicy(host) == "revoked") return refuse(403, "host revoked");
            return output(request);
        }
        json::Value body;
        try { body = json::parse(request.body); } catch (const std::exception&) { return refuse(400, "body is not JSON"); }
        if (options_.hostPolicy && options_.hostPolicy(body.at("host").string()) == "revoked") return refuse(403, "host revoked");
        const auto& target = request.target;
        if (target == "/v1/gjob/submit") return submit(body);
        if (target == "/v1/gjob/lease") return lease(body);
        if (target == "/v1/gjob/input") return input(body);
        if (target == "/v1/gjob/beat") return beat(body);
        if (target == "/v1/gjob/done") return done(body);
        if (target == "/v1/gjob/release") return release(body);
        if (target == "/v1/gjob/cancel") return cancel(body);
        if (target == "/v1/gjob/status") return status(body);
        if (target == "/v1/gjob/fetch") return fetch(body);
        if (target == "/v1/gjob/capacity") return capacity();
    } catch (const std::exception& error) {
        return refuse(422, error.what());
    }
    return refuse(404, "no such endpoint");
}

std::size_t RemoteJobService::steward() {
    std::lock_guard<std::mutex> guard(lock_);
    std::size_t recovered = 0;
    for (const auto& id : ids()) {
        auto state = readState(id);
        if (state.at("state").string() != "leased" || secondsSinceUtc(state.at("beat_utc").string()) < options_.leaseSeconds) continue;
        const bool exhausted = static_cast<std::size_t>(state.at("attempt").number()) >= options_.maxAttempts;
        state.at("state") = exhausted ? "failed" : "queued";
        state.at("error") = exhausted ? "the worker went silent on every attempt" : "lease expired: the worker went silent";
        if (exhausted) state.at("ended_utc") = utcNow();
        writeState(id, state);
        ++recovered;
    }
    return recovered;
}

json::Value RemoteJobService::summary() {
    std::lock_guard<std::mutex> guard(lock_);
    std::map<std::string, double> by;
    for (const auto& id : ids()) by[readState(id).at("state").string()] += 1;
    json::Value::Object out;
    for (const auto& [name, value] : by) out[name] = value;
    out["slots_used"] = static_cast<double>(slotsUsed({}));
    return json::Value(std::move(out));
}

}  // namespace dynsyslab::workflow::remote
