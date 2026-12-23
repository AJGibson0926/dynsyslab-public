// Remote job specification: validation against the allowlist, content-addressed identity, input hashing
// (RemoteJobs.hpp, docs/architecture/REMOTE_JOBS.md).
#include <dynsyslab/workflow/RemoteJobs.hpp>
#include "JobDefaults.hpp"

#include <dynsyslab/core/FileDigest.hpp>
#include <dynsyslab/core/Text.hpp>

#include <algorithm>
#include <cctype>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace dynsyslab::workflow {

namespace fs = std::filesystem;

namespace {

bool hex64(const std::string& text) {
    return text.size() == 64 && std::all_of(text.begin(), text.end(), [](unsigned char c) { return std::isxdigit(c) != 0; });
}

bool toolName(const std::string& op) {
    if (op.rfind("tool:", 0) != 0 || op.size() < 6 || op.size() > 64) return false;
    return std::all_of(op.begin() + 5, op.end(), [](unsigned char c) { return std::isalnum(c) || c == '_'; });
}

json::Value::Array strings(const std::vector<std::string>& values) {
    json::Value::Array array;
    for (const auto& item : values) array.emplace_back(item);
    return array;
}

}  // namespace

const std::vector<std::string>& remoteJobOperations() {
    static const std::vector<std::string> operations{"analytic", "special-function", "mathematics", "periodic-analysis",
        "koopman-spectral", "observable", "observable-closure", "lie-algebra", "krom-audit", "research", "phase-space"};
    return operations;
}

bool remoteJobSafePath(const std::string& path) {
    if (path.empty() || path.size() > 240) return false;
    if (path.front() == '/' || path.front() == '\\') return false;
    if (path.size() > 1 && path[1] == ':') return false;
    std::string segment;
    for (std::size_t index = 0; index <= path.size(); ++index) {
        const char item = index < path.size() ? path[index] : '/';
        if (static_cast<unsigned char>(item) < 0x20) return false;
        if (item == '/' || item == '\\') {
            if (segment == "..") return false;
            segment.clear();
        } else segment += item;
    }
    return true;
}

json::Value RemoteJobSpec::toJson() const {
    json::Value::Array files;
    for (const auto& file : inputs)
        files.emplace_back(json::Value::Object{{"path", file.path}, {"sha256", file.sha256}, {"size", file.size}});
    return json::Value::Object{{"schema", "dynsyslab.remote-job/v1"}, {"op", op}, {"args", strings(args)},
        {"inputs", json::Value(std::move(files))}, {"outputs", strings(outputs)}, {"heartbeat", heartbeat},
        {"cache_key", cacheKey}, {"timeout_seconds", timeoutSeconds}, {"threads", static_cast<double>(threads)}};
}

RemoteJobSpec RemoteJobSpec::fromJson(const json::Value& value) {
    RemoteJobSpec spec;
    spec.op = value.at("op").string();
    const auto list = [](const json::Value& node) {
        std::vector<std::string> items;
        if (!node.isNull()) for (const auto& item : node.array()) items.push_back(item.string());
        return items;
    };
    spec.args = list(value.at("args"));
    spec.outputs = list(value.at("outputs"));
    if (!value.at("inputs").isNull())
        for (const auto& item : value.at("inputs").array())
            spec.inputs.push_back({item.at("path").string(), item.at("sha256").string(), item.at("size").number()});
    spec.heartbeat = value.at("heartbeat").string();
    spec.cacheKey = value.at("cache_key").string();
    spec.timeoutSeconds = value.at("timeout_seconds").number(jobDefault("remote-job-spec.timeout_seconds"));
    spec.threads = static_cast<std::size_t>(std::max(1.0, value.at("threads").number(1.0)));
    return spec;
}

std::string RemoteJobSpec::id() const {
    json::Value::Array hashes;
    for (const auto& file : inputs) hashes.emplace_back(json::Value::Array{file.path, file.sha256});
    const json::Value canonical = json::Value::Object{{"op", op}, {"args", strings(args)},
        {"inputs", json::Value(std::move(hashes))}, {"outputs", strings(outputs)}, {"cache_key", cacheKey},
        {"threads", static_cast<double>(threads)}};
    return core::sha256Text(json::dump(canonical)).substr(0, 24);
}

std::string remoteJobProblem(const RemoteJobSpec& spec, const std::string& secret) {
    const auto& operations = remoteJobOperations();
    if (std::find(operations.begin(), operations.end(), spec.op) == operations.end() && !toolName(spec.op))
        return "operation '" + spec.op.substr(0, 40) + "' is not allowed (see `queue rjob ops`)";
    if (spec.args.size() > 64) return "more than 64 arguments";
    for (const auto& arg : spec.args) {
        if (arg.size() > 1024) return "an argument is longer than 1024 characters";
        if (std::any_of(arg.begin(), arg.end(), [](unsigned char c) { return c < 0x20; })) return "an argument holds a control character";
        if (arg.rfind("--", 0) == 0 && arg.find('=') == std::string::npos) continue;   // a flag name, not a path
        // Every other argument that names a place must stay inside the work folder.
        const bool looksLikePath = arg.find('/') != std::string::npos || arg.find('\\') != std::string::npos
            || (arg.size() > 1 && arg[1] == ':');
        if (looksLikePath && arg.find('{') == std::string::npos && arg.find(' ') == std::string::npos && !remoteJobSafePath(arg))
            return "argument '" + arg.substr(0, 60) + "' leaves the job's work folder";
    }
    if (spec.inputs.size() > kRemoteJobMaxFiles || spec.outputs.size() > kRemoteJobMaxFiles) return "more than 64 input or output files";
    for (const auto& file : spec.inputs) {
        if (!remoteJobSafePath(file.path)) return "input path '" + file.path.substr(0, 60) + "' is not a relative path inside the work folder";
        if (!hex64(file.sha256)) return "input '" + file.path + "' has no SHA-256";
        if (file.size < 0 || file.size > kRemoteJobMaxInputBytes) return "input '" + file.path + "' is larger than the 64 MiB limit";
    }
    for (const auto& path : spec.outputs)
        if (!remoteJobSafePath(path) || path == "stdout.txt" || path == "stderr.txt")
            return "output path '" + path.substr(0, 60) + "' is not allowed";
    if (!spec.heartbeat.empty() && !remoteJobSafePath(spec.heartbeat)) return "heartbeat path leaves the work folder";
    if (!(spec.timeoutSeconds > 0.0) || spec.timeoutSeconds > kRemoteJobMaxTimeoutSeconds) return "timeout must be in (0, 7 days]";
    if (spec.threads < 1 || spec.threads > 64) return "threads must be 1..64";
    if (!secret.empty() && json::dump(spec.toJson()).find(secret) != std::string::npos) return "the specification contains the token";
    return {};
}

void remoteJobAddInputs(RemoteJobSpec& spec, const fs::path& baseDir, const std::vector<std::string>& paths, double maxBytes) {
    for (const auto& path : paths) {
        if (!remoteJobSafePath(path)) throw std::invalid_argument("input '" + path + "' must be a relative path without '..'");
        const auto file = baseDir / core::wide(path);
        if (!fs::is_regular_file(file)) throw std::invalid_argument("input '" + path + "' is not a file under " + baseDir.u8string());
        const auto size = static_cast<double>(fs::file_size(file));
        if (size > maxBytes)
            throw std::invalid_argument("input '" + path + "' is " + std::to_string(static_cast<long long>(size / 1048576.0))
                + " MiB, over the " + std::to_string(static_cast<long long>(maxBytes / 1048576.0))
                + " MiB limit; large archives are never copied implicitly (--max-input-mib raises the limit, to 64 at most)");
        spec.inputs.push_back({fs::path(path).generic_u8string(), core::sha256File(file), size});
    }
}

}  // namespace dynsyslab::workflow
