// Client of generic remote jobs: submit, status, fetch, cancel (RemoteJobs.hpp, docs/architecture/REMOTE_JOBS.md).
#include <dynsyslab/workflow/RemoteJobs.hpp>
#include <dynsyslab/workflow/Remote.hpp>

#include "RemoteHttp.hpp"
#include "RemoteSupport.hpp"

#include <dynsyslab/core/FileDigest.hpp>
#include <dynsyslab/core/Text.hpp>

#include <algorithm>
#include <cctype>
#include <stdexcept>

namespace dynsyslab::workflow {

namespace fs = std::filesystem;
using namespace remote;

RemoteJobClient::RemoteJobClient(std::string coordinator, const fs::path& tokenFile)
    : coordinator_(std::move(coordinator)), token_(readRemoteToken(tokenFile)) {}

json::Value RemoteJobClient::post(const std::string& target, const json::Value& body) const {
    HttpRequest request;
    request.target = target;
    request.headers["content-type"] = "application/json";
    std::string header = kRemoteTokenHeader;
    for (auto& item : header) item = static_cast<char>(std::tolower(static_cast<unsigned char>(item)));
    request.headers[header] = token_;
    request.body = json::dump(body);
    const auto response = httpRequest(parseEndpoint(coordinator_, kRemoteDefaultPort), request);
    const auto parsed = response.body.empty() ? json::Value() : json::parse(response.body);
    if (response.status != 200)
        throw std::runtime_error(target + " answered " + std::to_string(response.status) + ": " + parsed.at("error").string("no detail"));
    return parsed;
}

json::Value RemoteJobClient::submit(const RemoteJobSpec& spec, const std::string& name, const fs::path& baseDir, bool retry,
                                  const std::string& targetHost) const {
    if (const auto problem = remoteJobProblem(spec, token_); !problem.empty()) throw std::invalid_argument(problem);
    auto answer = post("/v1/gjob/submit", json::Value::Object{{"spec", spec.toJson()}, {"name", name}, {"retry", retry},
                                                              {"target_host", targetHost}});
    double uploaded = 0;
    for (const auto& wanted : answer.at("missing").array()) {
        const auto found = std::find_if(spec.inputs.begin(), spec.inputs.end(), [&](const RemoteJobFile& f) { return f.sha256 == wanted.string(); });
        if (found == spec.inputs.end()) continue;
        HttpRequest request;
        request.target = "/v1/gjob/blob";
        std::string header = kRemoteTokenHeader;
        for (auto& item : header) item = static_cast<char>(std::tolower(static_cast<unsigned char>(item)));
        request.headers[header] = token_;
        request.headers["content-type"] = "application/octet-stream";
        request.headers["x-dynsyslab-sha256"] = found->sha256;
        request.body = readBytes(baseDir / fs::u8path(found->path));
        if (core::sha256Text(request.body) != found->sha256) throw std::runtime_error("input " + found->path + " changed while it was being sent");
        const auto response = httpRequest(parseEndpoint(coordinator_, kRemoteDefaultPort), request);
        if (response.status != 200) throw std::runtime_error("input " + found->path + " refused: HTTP " + std::to_string(response.status));
        uploaded += static_cast<double>(request.body.size());
    }
    json::Value::Array inputs;
    for (const auto& file : spec.inputs) inputs.emplace_back(json::Value::Object{{"path", file.path}, {"size", file.size}});
    answer.at("uploaded_bytes") = uploaded;
    answer.at("inputs") = json::Value(std::move(inputs));
    answer.at("missing") = json::Value();
    return answer;
}

json::Value RemoteJobClient::status(const std::string& id) const { return post("/v1/gjob/status", json::Value::Object{{"job_id", id}}); }
json::Value RemoteJobClient::list() const { return post("/v1/gjob/status", json::Value::Object{{"all", true}}); }
json::Value RemoteJobClient::cancel(const std::string& id) const { return post("/v1/gjob/cancel", json::Value::Object{{"job_id", id}}); }
json::Value RemoteJobClient::capacity() const { return post("/v1/gjob/capacity", json::Value::Object{}); }

json::Value RemoteJobClient::fetch(const std::string& id, const std::string& path, const fs::path& into) const {
    if (!remoteJobSafePath(path)) throw std::invalid_argument("unsafe output path");
    const auto state = status(id);
    std::string expected;
    for (const auto& item : state.at("outputs").array()) if (item.at("path").string() == path) expected = item.at("sha256").string();
    if (expected.empty()) throw std::runtime_error("job " + id + " has no output " + path);
    HttpRequest request;
    request.target = "/v1/gjob/fetch";
    std::string header = kRemoteTokenHeader;
    for (auto& item : header) item = static_cast<char>(std::tolower(static_cast<unsigned char>(item)));
    request.headers[header] = token_;
    request.headers["content-type"] = "application/json";
    request.body = json::dump(json::Value::Object{{"job_id", id}, {"path", path}});
    const auto response = httpRequest(parseEndpoint(coordinator_, kRemoteDefaultPort), request);
    if (response.status != 200) throw std::runtime_error("fetch of " + path + " answered " + std::to_string(response.status));
    if (core::sha256Text(response.body) != expected) throw std::runtime_error(path + " arrived damaged (SHA-256 differs); fetch it again");
    const auto destination = into / fs::u8path(path);
    writeBytesAtomic(destination, response.body);
    return json::Value::Object{{"path", path}, {"to", destination.generic_u8string()}, {"size", static_cast<double>(response.body.size())},
                               {"sha256", expected}};
}

}  // namespace dynsyslab::workflow
