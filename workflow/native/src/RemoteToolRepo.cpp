// The tool checkout a bundle carries: the "remote_ok" tools/jobs specs and the Python files they run, so a worker
// that unpacks the bundle can run `tool:NAME` jobs with no separate checkout (docs/architecture/REMOTE_JOBS.md).
#define _CRT_SECURE_NO_WARNINGS  // std::getenv
#include <dynsyslab/workflow/Remote.hpp>

#include "RemoteSupport.hpp"

#include <dynsyslab/core/Text.hpp>

#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <set>
#include <stdexcept>

namespace dynsyslab::workflow {

namespace fs = std::filesystem;
using namespace remote;

namespace {

std::string readOrEmpty(const fs::path& path) {  // readBytes throws on a missing file
    try { return readBytes(path); } catch (const std::exception&) { return {}; }
}

std::string trimmed(std::string text) {
    while (!text.empty() && std::isspace(static_cast<unsigned char>(text.back()))) text.pop_back();
    return text;
}

// HEAD commit of a checkout by reading .git directly (no git process); "unknown" when it cannot be read.
std::string repoHead(const fs::path& repoRoot) {
    const auto head = trimmed(readOrEmpty(repoRoot / ".git" / "HEAD"));
    if (head.rfind("ref: ", 0) != 0) return head.empty() ? "unknown" : head;
    const auto ref = head.substr(5);
    auto commit = trimmed(readOrEmpty(repoRoot / ".git" / fs::u8path(ref)));
    if (commit.empty()) {
        std::ifstream packed(repoRoot / ".git" / "packed-refs");
        std::string line;
        while (std::getline(packed, line))
            if (line.size() > 41 && trimmed(line.substr(41)) == ref) { commit = line.substr(0, 40); break; }
    }
    return commit.empty() ? "unknown" : commit;
}

void addPythonFolder(const fs::path& repoRoot, const std::string& folder, std::set<std::string>& files) {
    const auto dir = repoRoot / fs::u8path(folder);
    if (!fs::is_directory(dir)) return;
    for (const auto& item : fs::directory_iterator(dir))
        if (item.is_regular_file() && item.path().extension() == ".py") files.insert(folder + "/" + item.path().filename().u8string());
}

}  // namespace

json::Value stageRemoteToolRepo(const fs::path& repoRoot, const fs::path& binDir) {
    const auto jobs = repoRoot / "tools" / "jobs";
    if (!fs::is_directory(jobs)) throw std::invalid_argument(repoRoot.u8string() + " has no tools/jobs folder");
    std::set<std::string> files;
    json::Value::Array tools;
    for (const auto& item : fs::directory_iterator(jobs)) {
        if (!item.is_regular_file() || item.path().extension() != ".json") continue;
        const auto spec = readJsonFile(item.path());
        if (spec.isNull() || !spec.at("remote_ok").boolean()) continue;
        const auto name = item.path().stem().u8string();
        tools.emplace_back(name);
        files.insert("tools/jobs/" + name + ".json");
        for (const auto& token : spec.at("cmd").array()) {
            const auto text = token.string();
            if (text.rfind("tools/", 0) != 0 || text.size() < 4 || text.compare(text.size() - 3, 3, ".py") != 0) continue;
            const auto folder = text.substr(0, text.find_last_of('/'));
            if (folder == "tools/maintenance") files.insert(text);   // a large shared folder: only the named script
            else addPythonFolder(repoRoot, folder, files);          // siblings are imported through sys.path
            if (folder == "tools/two_koopman") addPythonFolder(repoRoot, "tools/hr", files);  // imported as ../hr
        }
    }
    const auto target = binDir / "tool-repo";
    std::error_code ignored;
    fs::remove_all(target, ignored);
    for (const auto& relative : files) {
        const auto from = repoRoot / fs::u8path(relative);
        if (!fs::is_regular_file(from)) throw std::runtime_error("remote_ok tool needs missing file " + relative);
        fs::create_directories((target / fs::u8path(relative)).parent_path());
        fs::copy_file(from, target / fs::u8path(relative), fs::copy_options::overwrite_existing);
    }
    json::Value::Array listed;
    for (const auto& relative : files) listed.emplace_back(relative);
    const auto commit = repoHead(repoRoot);
    writeJsonAtomic(target / "tool-repo-manifest.json", json::Value::Object{{"schema", "dynsyslab.remote-tool-repo/v1"},
        {"commit", commit}, {"tools", json::Value(tools)}, {"files", json::Value(listed)}});
    return json::Value::Object{{"schema", "dynsyslab.remote-tool-repo-staged/v1"}, {"path", fs::absolute(target).generic_u8string()},
        {"commit", commit}, {"tools", json::Value(tools)}, {"files", static_cast<double>(files.size())}};
}

fs::path defaultRemoteToolRepo(const fs::path& binDir) {
    if (const char* env = std::getenv("DYNSYSLAB_TOOL_REPO"); env && *env) return fs::u8path(env);
    const auto beside = (binDir.empty() ? executableDirectory() : binDir) / "tool-repo";
    return fs::is_directory(beside / "tools" / "jobs") ? beside : fs::path{};
}

}  // namespace dynsyslab::workflow
