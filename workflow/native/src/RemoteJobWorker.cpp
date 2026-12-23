// Worker side of generic remote jobs (RemoteJobWorker.hpp, docs/architecture/REMOTE_JOBS.md).
#include "RemoteJobWorker.hpp"

#include "RemoteJobProcess.hpp"
#include "RemoteSupport.hpp"

#include <dynsyslab/workflow/Remote.hpp>
#include <dynsyslab/core/FileDigest.hpp>
#include <dynsyslab/core/Text.hpp>

#include <algorithm>
#include <atomic>
#include <cctype>
#include <chrono>
#include <fstream>
#include <thread>

namespace dynsyslab::workflow::remote {

namespace fs = std::filesystem;
using Clock = std::chrono::steady_clock;

namespace {

constexpr std::size_t kMaxLogBytes = 16u << 20;   // stdout/stderr upload cap: the tail is kept

std::string lowerHeader() {
    std::string name = kRemoteTokenHeader;
    for (auto& item : name) item = static_cast<char>(std::tolower(static_cast<unsigned char>(item)));
    return name;
}

struct Link {
    const GenericWorkerContext& context;
    HttpRequest request(const std::string& target, std::string body, const char* type = "application/json") const {
        HttpRequest result;
        result.target = target;
        result.headers["content-type"] = type;
        result.headers[lowerHeader()] = context.token;
        result.body = std::move(body);
        return result;
    }
    HttpResponse send(const HttpRequest& request) const {
        auto response = httpRequest(context.endpoint, request);
        return response;
    }
    json::Value post(const std::string& target, const json::Value& body) const {
        const auto response = send(request(target, json::dump(body)));
        if (response.status != 200) return json::Value::Object{{"error", "HTTP " + std::to_string(response.status)}, {"status", static_cast<double>(response.status)}};
        return json::parse(response.body);
    }
    // Retries over a broken link for up to 30 minutes and a damaged upload three times; false on a refusal.
    bool deliver(const HttpRequest& request, std::string& error) const {
        const auto deadline = Clock::now() + std::chrono::minutes(30);
        double backoff = 2.0;
        for (int damaged = 0; Clock::now() < deadline && !(context.stopping && context.stopping());) {
            try {
                const auto response = send(request);
                if (response.status == 200) return true;
                const auto body = json::parse(response.body.empty() ? "{}" : response.body);
                error = body.at("error").string("HTTP " + std::to_string(response.status));
                if (response.status == 422 && error.rfind("digest mismatch", 0) == 0 && ++damaged < 3) continue;
                return false;
            } catch (const HttpConnectionError& broken) { if (context.lost) context.lost(broken.what()); }
            std::this_thread::sleep_for(std::chrono::duration<double>(backoff));
            backoff = std::min(backoff * 2.0, 60.0);
        }
        error = "the result could not be delivered";
        return false;
    }
};

std::string lastLine(const fs::path& file) {
    std::ifstream in(file, std::ios::binary | std::ios::ate);
    if (!in) return {};
    const auto size = static_cast<std::streamoff>(in.tellg());
    const auto take = std::min<std::streamoff>(size, 4096);
    std::string text(static_cast<std::size_t>(take), '\0');
    in.seekg(size - take);
    in.read(text.data(), take);
    while (!text.empty() && std::isspace(static_cast<unsigned char>(text.back()))) text.pop_back();
    const auto cut = text.find_last_of('\n');
    return cut == std::string::npos ? text : text.substr(cut + 1);
}

std::string capped(std::string bytes) {
    if (bytes.size() > kMaxLogBytes) bytes = "[truncated: last 16 MiB]\n" + bytes.substr(bytes.size() - kMaxLogBytes);
    return bytes;
}

}  // namespace

fs::path defaultRemoteJobCli() {
#ifdef _WIN32
    return executableDirectory() / L"dynsyslab-cli.exe";
#else
    return executableDirectory() / "dynsyslab-cli";
#endif
}

std::vector<std::string> resolveRemoteJobCommand(const RemoteJobSpec& spec, const fs::path& cli, const fs::path& toolRepo) {
    std::vector<std::string> argv;
    if (spec.op.rfind("tool:", 0) != 0) {
        argv = {cli.u8string(), spec.op};
    } else {
        if (toolRepo.empty()) throw std::runtime_error("this worker has no tool checkout (no --repo, no DYNSYSLAB_TOOL_REPO, no tool-repo folder in its bundle)");
        const auto name = spec.op.substr(5);
        const auto tool = readJsonFile(toolRepo / L"tools" / L"jobs" / core::wide(name + ".json"));
        if (tool.isNull() || !tool.at("remote_ok").boolean()) throw std::runtime_error("tool " + name + " is not marked remote_ok on this worker");
        for (const auto& token : tool.at("cmd").array()) {
            auto text = token.string();
            if (text.rfind("tools/", 0) == 0 && argv.size() >= 1) text = (toolRepo / core::wide(text)).u8string();
            argv.push_back(std::move(text));
        }
        static const char* const programs[] = {"py", "python", "python3"};
        if (argv.empty() || std::none_of(std::begin(programs), std::end(programs), [&](const char* p) { return argv[0] == p; }))
            throw std::runtime_error("tool " + name + " does not start with a permitted program");
    }
    argv.insert(argv.end(), spec.args.begin(), spec.args.end());
    return argv;
}

bool runGenericJob(const GenericWorkerContext& c, std::size_t slot) {
    const Link link{c};
    json::Value reply;
    try {
        reply = link.post("/v1/gjob/lease", json::Value::Object{{"host", c.host}, {"slot", static_cast<double>(slot)},
                                                                 {"build_digest", c.buildDigest}});
    } catch (const std::exception& error) { if (c.lost) c.lost(error.what()); return false; }
    const auto& job = reply.at("job");
    if (job.isNull()) return false;
    const auto id = job.at("id").string(), worker = job.at("worker").string();
    const auto attempt = job.at("attempt");
    const auto spec = RemoteJobSpec::fromJson(job.at("spec"));
    const auto dir = c.scratch / L"gjobs" / core::wide(id), work = dir / L"work";
    const auto note = [&](const std::string& state, const std::string& message) { if (c.slot) c.slot(state, id, message); };
    const auto identity = [&] { return json::Value::Object{{"job_id", id}, {"attempt", attempt}, {"worker", worker}, {"host", c.host}}; };
    const auto fail = [&](const std::string& why, bool release) {
        try { (void)link.post(release ? "/v1/gjob/release" : "/v1/gjob/done", [&] {
            auto body = identity();
            if (release) body["reason"] = why;
            else { body["exit"] = 125.0; body["outputs"] = json::Value::Array{}; body["stderr_tail"] = why; }
            return json::Value(std::move(body)); }());
        } catch (const std::exception& error) { if (c.lost) c.lost(error.what()); }
        note("idle", release ? "gave back " + id : "failed " + id + ": " + why);
    };

    note("running", "installing inputs");
    json::Value finished = readJsonFile(dir / L"result.json");   // delivered later: do not recompute
    try {
        if (finished.isNull()) {
            std::error_code ignored;
            fs::remove_all(dir, ignored);
            fs::create_directories(work);
            for (const auto& file : spec.inputs) {
                if (!remoteJobSafePath(file.path)) throw std::runtime_error("the coordinator named an unsafe input path");
                const auto cached = c.scratch / L"cache" / core::wide(file.sha256 + ".blob");
                if (!fs::exists(cached) || core::sha256File(cached) != file.sha256) {
                    const auto response = link.send(link.request("/v1/gjob/input", json::dump([&] { auto b = identity(); b["sha256"] = file.sha256; return json::Value(std::move(b)); }())));
                    if (response.status != 200) throw std::runtime_error("input " + file.path + " refused");
                    if (core::sha256Text(response.body) != file.sha256) throw std::runtime_error("input " + file.path + " arrived damaged");
                    writeBytesAtomic(cached, response.body);
                }
                fs::create_directories((work / fs::u8path(file.path)).parent_path());
                fs::copy_file(cached, work / fs::u8path(file.path), fs::copy_options::overwrite_existing);
            }
            ProcessRun run;
            run.argv = resolveRemoteJobCommand(spec, c.cli, c.toolRepo);
            run.cwd = work; run.stdoutFile = dir / L"stdout.txt"; run.stderrFile = dir / L"stderr.txt";
            run.timeoutSeconds = spec.timeoutSeconds;
            std::atomic<bool> leaseLost{false};
            auto nextBeat = Clock::now();
            run.cancelled = [&] { return leaseLost.load() || (c.stopping && c.stopping()); };
            double cpuSeen = 0.0;
            run.tick = [&](double cpu) {
                cpuSeen = cpu;
                if (Clock::now() < nextBeat) return;
                nextBeat = Clock::now() + std::chrono::duration_cast<Clock::duration>(std::chrono::duration<double>(c.heartbeatSeconds));
                try {
                    auto body = identity();
                    body["cpu"] = cpu;
                    body["heartbeat"] = spec.heartbeat.empty() ? std::string() : lastLine(work / fs::u8path(spec.heartbeat));
                    const auto answer = link.post("/v1/gjob/beat", json::Value(std::move(body)));
                    if (!answer.at("continue").boolean(true)) leaseLost = true;
                } catch (const std::exception& error) { if (c.lost) c.lost(error.what()); }
                note("running", "cpu " + std::to_string(static_cast<long long>(cpu)) + " s");
            };
            note("running", spec.op);
            const auto begun = Clock::now();
            const auto outcome = runBelowNormal(run);
            if (!outcome.started) throw std::runtime_error("the operation could not be started");
            if (outcome.wasCancelled) {
                if (!leaseLost) fail("worker stopped", true); else note("idle", "lease withdrawn for " + id);
                fs::remove_all(dir, ignored);
                return true;
            }
            finished = json::Value::Object{{"exit", static_cast<double>(outcome.exitCode)}, {"cpu", std::max(cpuSeen, outcome.cpuSeconds)},
                {"seconds", std::chrono::duration<double>(Clock::now() - begun).count()}};
            writeJsonAtomic(dir / L"result.json", finished);
        }
        note("uploading", "uploading outputs");
        json::Value::Array sent;
        std::string error;
        std::vector<std::pair<std::string, fs::path>> files;
        for (const auto& path : spec.outputs) files.emplace_back(path, work / fs::u8path(path));
        files.emplace_back("stdout.txt", dir / L"stdout.txt");
        files.emplace_back("stderr.txt", dir / L"stderr.txt");
        for (const auto& [path, file] : files) {
            if (!fs::is_regular_file(file)) continue;
            auto request = link.request("/v1/gjob/output", capped(readBytes(file)), "application/octet-stream");
            const auto sha = core::sha256Text(request.body);
            request.headers["x-dynsyslab-job"] = id; request.headers["x-dynsyslab-worker"] = worker;
            request.headers["x-dynsyslab-attempt"] = std::to_string(static_cast<long long>(attempt.number()));
            request.headers["x-dynsyslab-path"] = path; request.headers["x-dynsyslab-sha256"] = sha;
            if (!link.deliver(request, error)) throw std::runtime_error(error);
            sent.emplace_back(json::Value::Object{{"path", path}, {"sha256", sha}, {"size", static_cast<double>(request.body.size())}});
        }
        std::string errorText;
        { std::ifstream in(dir / L"stderr.txt", std::ios::binary); errorText.assign(std::istreambuf_iterator<char>(in), {}); }
        auto body = identity();
        body["exit"] = finished.at("exit"); body["cpu"] = finished.at("cpu"); body["seconds"] = finished.at("seconds");
        body["outputs"] = json::Value(std::move(sent)); body["machine"] = c.machine;
        body["stderr_tail"] = errorText.size() > 300 ? errorText.substr(errorText.size() - 300) : errorText;
        if (!link.deliver(link.request("/v1/gjob/done", json::dump(json::Value(std::move(body)))), error)) throw std::runtime_error(error);
        std::error_code ignored;
        fs::remove_all(dir, ignored);
        note("idle", "delivered " + id);
    } catch (const std::exception& error) {
        if (!readJsonFile(dir / L"result.json").isNull()) {   // computed but not delivered: keep it for the next lease
            note("idle", "result of " + id + " kept for later delivery: " + error.what());
            return true;
        }
        std::error_code ignored;
        fail(error.what(), false);
        fs::remove_all(dir, ignored);
    }
    return true;
}

}  // namespace dynsyslab::workflow::remote
