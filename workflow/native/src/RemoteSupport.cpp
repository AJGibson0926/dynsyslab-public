// Shared helpers of the remote-worker translation units (RemoteSupport.hpp).
#include "RemoteSupport.hpp"

#include <dynsyslab/core/Text.hpp>

#include <algorithm>
#include <cctype>
#include <chrono>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <system_error>
#include <thread>

#ifdef _WIN32
#include <windows.h>
#include <bcrypt.h>
#endif

namespace dynsyslab::workflow::remote {

namespace fs = std::filesystem;

std::string readBytes(const fs::path& path) {
    std::ifstream stream(path, std::ios::binary);
    if (!stream) throw std::runtime_error("unable to open " + path.u8string());
    std::ostringstream out;
    out << stream.rdbuf();
    return out.str();
}

void writeBytesAtomic(const fs::path& path, const std::string& bytes) {
    if (path.has_parent_path()) fs::create_directories(path.parent_path());
    auto partial = path;
    partial += core::wide(".partial-" + randomHex(4));
    {
        std::ofstream out(partial, std::ios::binary | std::ios::trunc);
        out.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
        if (!out) throw std::runtime_error("unable to write " + partial.u8string());
    }
    std::error_code error;
    for (int attempt = 0; attempt < 40; ++attempt) {  // a reader may hold the target briefly
        fs::rename(partial, path, error);
        if (!error) return;
        std::this_thread::sleep_for(std::chrono::milliseconds(50));
    }
    fs::remove(partial, error);
    throw std::runtime_error("unable to publish " + path.u8string());
}

json::Value readJsonFile(const fs::path& path) {
    try {
        if (!fs::exists(path)) return {};
        return json::parse(readBytes(path));
    } catch (const std::exception&) { return {}; }
}

void writeJsonAtomic(const fs::path& path, const json::Value& value) {
    writeBytesAtomic(path, json::dump(value) + "\n");
}

std::string randomHex(std::size_t bytes) {
    std::string raw(bytes, '\0');
#ifdef _WIN32
    if (BCryptGenRandom(nullptr, reinterpret_cast<PUCHAR>(raw.data()), static_cast<ULONG>(raw.size()),
                        BCRYPT_USE_SYSTEM_PREFERRED_RNG) != 0)
        throw std::runtime_error("the system random generator failed");
#else
    std::ifstream source("/dev/urandom", std::ios::binary);
    if (!source.read(raw.data(), static_cast<std::streamsize>(raw.size())))
        throw std::runtime_error("the system random generator failed");
#endif
    static const char digits[] = "0123456789abcdef";
    std::string text;
    for (const unsigned char item : raw) { text += digits[item >> 4]; text += digits[item & 15]; }
    return text;
}

double unixSeconds() {
    return std::chrono::duration<double>(std::chrono::system_clock::now().time_since_epoch()).count();
}

std::string utcNow() {
    const auto now = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());
    std::tm parts{};
#ifdef _WIN32
    gmtime_s(&parts, &now);
#else
    gmtime_r(&now, &parts);
#endif
    std::ostringstream out;
    out << std::put_time(&parts, "%Y-%m-%dT%H:%M:%SZ");
    return out.str();
}

double secondsSinceUtc(const std::string& utc) {
    std::tm parts{};
    std::istringstream in(utc);
    in >> std::get_time(&parts, "%Y-%m-%dT%H:%M:%S");
    if (in.fail()) return -1.0;
#ifdef _WIN32
    const double then = static_cast<double>(_mkgmtime(&parts));
#else
    const double then = static_cast<double>(timegm(&parts));
#endif
    return std::max(0.0, unixSeconds() - then);
}

namespace {
std::string lowerExtension(const fs::path& path) {
    auto text = path.extension().u8string();
    std::transform(text.begin(), text.end(), text.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return text;
}
bool endsWith(const std::string& text, const std::string& suffix) {
    return text.size() >= suffix.size() && text.compare(text.size() - suffix.size(), suffix.size(), suffix) == 0;
}
}  // namespace

std::vector<fs::path> bundleFiles(const fs::path& binDir) {
    std::vector<fs::path> files;
    if (!fs::is_directory(binDir)) throw std::runtime_error("bin folder " + binDir.u8string() + " does not exist");
    for (auto item = fs::recursive_directory_iterator(binDir); item != fs::recursive_directory_iterator(); ++item) {
        if (!item->is_regular_file()) continue;
        const auto relative = fs::relative(item->path(), binDir);
        const auto extension = lowerExtension(relative);
        const auto stem = relative.stem().u8string();
        if (extension == ".pdb" || extension == ".ilk" || extension == ".lib" || extension == ".exp"
            || extension == ".zip" || extension == ".log" || extension.rfind(".partial", 0) == 0) continue;
        if (endsWith(stem, "_tests") || endsWith(stem, "_test") || stem == "bundle-manifest") continue;
        files.push_back(relative);
    }
    std::sort(files.begin(), files.end(), [](const fs::path& a, const fs::path& b) {
        return a.generic_u8string() < b.generic_u8string(); });
    return files;
}

bool identityFile(const fs::path& relative) {
    if (!relative.empty() && *relative.begin() == "tool-repo") return true;  // a changed tool checkout is a new build
    const auto extension = lowerExtension(relative);
    return extension == ".exe" || extension == ".dll" || extension == ".so" || extension == ".dylib"
        || (extension.empty() && relative.filename().u8string().rfind("dynsyslab", 0) == 0);
}

fs::path remoteFolder(const fs::path& archiveRoot) { return archiveRoot / L"job_manager" / L"remote"; }
fs::path coordinatorStatusPath(const fs::path& archiveRoot) { return remoteFolder(archiveRoot) / L"coordinator.json"; }
fs::path coordinatorStopPath(const fs::path& archiveRoot) { return remoteFolder(archiveRoot) / L"coordinator.stop"; }
fs::path hostsPath(const fs::path& archiveRoot) { return remoteFolder(archiveRoot) / L"hosts.json"; }
fs::path hostPolicyPath(const fs::path& archiveRoot) { return remoteFolder(archiveRoot) / L"host-policy.json"; }
fs::path workerStatusPath(const fs::path& scratch) { return scratch / L"worker-status.json"; }
fs::path workerStopPath(const fs::path& scratch) { return scratch / L"worker.stop"; }

std::string hostPolicy(const fs::path& archiveRoot, const std::string& host) {
    const auto policy = readJsonFile(hostPolicyPath(archiveRoot));
    return policy.at("hosts").at(host).at("policy").string("active");
}

std::string remoteWorkerName(const std::string& host, std::size_t slot) {
    return "remote:" + host + "/" + std::to_string(slot);
}

std::string remoteWorkerHost(const std::string& worker) {
    if (worker.rfind("remote:", 0) != 0) return {};
    const auto slash = worker.rfind('/');
    return worker.substr(7, slash == std::string::npos ? std::string::npos : slash - 7);
}

}  // namespace dynsyslab::workflow::remote
