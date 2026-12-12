// Remote-worker token, build identity and machine description (Remote.hpp).
#include <dynsyslab/workflow/Remote.hpp>

#include "RemoteSupport.hpp"

#include <dynsyslab/core/BuildInfo.hpp>
#include <dynsyslab/core/FileDigest.hpp>
#include <dynsyslab/core/JobStore.hpp>
#include <dynsyslab/core/Text.hpp>

#include <cctype>
#include <fstream>
#include <stdexcept>
#include <thread>
#include <vector>

#ifdef _WIN32
#include <windows.h>
#include <aclapi.h>
#include <sddl.h>
#else
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

namespace dynsyslab::workflow {

namespace fs = std::filesystem;
using namespace remote;

namespace {

#ifdef _WIN32
// SDDL granting full access to the current user (and SYSTEM) only, not inherited from the folder.
std::wstring ownerOnlyDescriptor() {
    HANDLE token = nullptr;
    if (!OpenProcessToken(GetCurrentProcess(), TOKEN_QUERY, &token)) throw std::runtime_error("cannot read the user token");
    DWORD size = 0;
    GetTokenInformation(token, TokenUser, nullptr, 0, &size);
    std::vector<unsigned char> buffer(size);
    const bool ok = GetTokenInformation(token, TokenUser, buffer.data(), size, &size) != 0;
    CloseHandle(token);
    if (!ok) throw std::runtime_error("cannot read the user identity");
    LPWSTR sid = nullptr;
    if (!ConvertSidToStringSidW(reinterpret_cast<TOKEN_USER*>(buffer.data())->User.Sid, &sid))
        throw std::runtime_error("cannot format the user identity");
    std::wstring descriptor = L"D:P(A;;FA;;;" + std::wstring(sid) + L")(A;;FA;;;SY)";
    LocalFree(sid);
    return descriptor;
}
#endif

void writeOwnerOnly(const fs::path& file, const std::string& text) {
#ifdef _WIN32
    PSECURITY_DESCRIPTOR descriptor = nullptr;
    if (!ConvertStringSecurityDescriptorToSecurityDescriptorW(ownerOnlyDescriptor().c_str(), SDDL_REVISION_1,
                                                              &descriptor, nullptr))
        throw std::runtime_error("cannot build the token file permissions");
    SECURITY_ATTRIBUTES attributes{sizeof(attributes), descriptor, FALSE};
    const HANDLE handle = CreateFileW(file.c_str(), GENERIC_WRITE, 0, &attributes, CREATE_NEW,
                                      FILE_ATTRIBUTE_NORMAL, nullptr);
    LocalFree(descriptor);
    if (handle == INVALID_HANDLE_VALUE) throw std::runtime_error("cannot create " + file.u8string());
    DWORD written = 0;
    const bool ok = WriteFile(handle, text.data(), static_cast<DWORD>(text.size()), &written, nullptr) != 0
        && written == text.size();
    CloseHandle(handle);
    if (!ok) throw std::runtime_error("cannot write " + file.u8string());
#else
    const int handle = ::open(file.c_str(), O_WRONLY | O_CREAT | O_EXCL, 0600);
    if (handle < 0) throw std::runtime_error("cannot create " + file.u8string());
    const bool ok = ::write(handle, text.data(), text.size()) == static_cast<ssize_t>(text.size());
    ::close(handle);
    if (!ok) throw std::runtime_error("cannot write " + file.u8string());
#endif
}

}  // namespace

json::Value newRemoteToken(const fs::path& file, bool overwrite) {
    if (fs::exists(file)) {
        if (!overwrite) throw std::invalid_argument(file.u8string() + " exists; pass --force to replace it");
        fs::remove(file);
    }
    if (file.has_parent_path()) fs::create_directories(file.parent_path());
    writeOwnerOnly(file, randomHex(32) + "\n");
    return json::Value::Object{{"schema", "dynsyslab.remote-token/v1"}, {"path", fs::absolute(file).generic_u8string()},
        {"created", true}, {"characters", 64.0},
#ifdef _WIN32
        {"permissions", "current user and SYSTEM only (protected ACL)"}
#else
        {"permissions", "0600"}
#endif
    };
}

std::string readRemoteToken(const fs::path& file) {
    if (!fs::exists(file)) throw std::invalid_argument("token file " + file.u8string() + " does not exist");
    std::string text = readBytes(file);
    while (!text.empty() && std::isspace(static_cast<unsigned char>(text.back()))) text.pop_back();
    std::size_t first = 0;
    while (first < text.size() && std::isspace(static_cast<unsigned char>(text[first]))) ++first;
    text = text.substr(first);
    if (text.size() < 32) throw std::invalid_argument("token file " + file.u8string() + " holds fewer than 32 characters");
    for (const char item : text)
        if (static_cast<unsigned char>(item) < 0x21 || static_cast<unsigned char>(item) > 0x7e)
            throw std::invalid_argument("token file " + file.u8string() + " holds characters other than printable ASCII");
    return text;
}

bool remoteTokenMatches(const std::string& expected, const std::string& offered) {
    if (expected.empty()) return false;
    unsigned difference = expected.size() == offered.size() ? 0u : 1u;
    for (std::size_t index = 0; index < expected.size(); ++index)
        difference |= static_cast<unsigned char>(expected[index])
            ^ static_cast<unsigned char>(index < offered.size() ? offered[index] : 0);
    return difference == 0;
}

json::Value RemoteBuild::toJson() const {
    return json::Value::Object{{"version", version}, {"commit", commit}, {"modified", modified},
                               {"platform", platform}, {"digest", digest}};
}

RemoteBuild RemoteBuild::fromJson(const json::Value& value) {
    return {value.at("version").string(), value.at("commit").string(), value.at("platform").string(),
            value.at("modified").boolean(), value.at("digest").string()};
}

fs::path executableDirectory() {
#ifdef _WIN32
    std::wstring buffer(32768, L'\0');
    buffer.resize(GetModuleFileNameW(nullptr, buffer.data(), static_cast<DWORD>(buffer.size())));
    return fs::path(buffer).parent_path();
#else
    std::error_code error;
    const auto self = fs::read_symlink("/proc/self/exe", error);
    return error ? fs::current_path() : self.parent_path();
#endif
}

RemoteBuild localRemoteBuild(const fs::path& binDir) {
    const auto& identity = core::buildIdentity();
    RemoteBuild build{identity.version, identity.sourceCommit, identity.platform, identity.sourceModified, {}};
    const auto folder = binDir.empty() ? executableDirectory() : binDir;
    core::Sha256Stream digest;
    for (const auto& relative : bundleFiles(folder)) {
        if (!identityFile(relative)) continue;
        digest.update(relative.generic_u8string() + " " + core::sha256File(folder / relative) + "\n");
    }
    build.digest = digest.finish();
    return build;
}

std::string remoteBuildMismatch(const RemoteBuild& coordinator, const RemoteBuild& worker) {
    if (coordinator.version != worker.version)
        return "version " + worker.version + " differs from the coordinator's " + coordinator.version;
    if (coordinator.commit != worker.commit)
        return "build commit " + worker.commit.substr(0, 12) + " differs from the coordinator's " + coordinator.commit.substr(0, 12);
    if (coordinator.platform != worker.platform)
        return "platform " + worker.platform + " differs from the coordinator's " + coordinator.platform;
    if (coordinator.digest != worker.digest)
        return "binaries differ from the coordinator's (build digest " + worker.digest.substr(0, 12) + " vs "
            + coordinator.digest.substr(0, 12) + ")";
    return {};
}

json::Value remoteMachineDescription() {
    std::string cpu = "unknown";
#ifdef _WIN32
    wchar_t name[256] = {};
    DWORD size = sizeof(name);
    if (RegGetValueW(HKEY_LOCAL_MACHINE, L"HARDWARE\\DESCRIPTION\\System\\CentralProcessor\\0",
                     L"ProcessorNameString", RRF_RT_REG_SZ, nullptr, name, &size) == ERROR_SUCCESS)
        cpu = core::narrow(name);
#else
    std::ifstream info("/proc/cpuinfo");
    for (std::string line; std::getline(info, line);)
        if (line.rfind("model name", 0) == 0) { cpu = line.substr(line.find(':') + 2); break; }
#endif
    while (!cpu.empty() && cpu.back() == ' ') cpu.pop_back();
    return json::Value::Object{{"host", core::currentHost()}, {"cpu", cpu},
        {"logical_cores", static_cast<double>(std::thread::hardware_concurrency())},
        {"platform", core::buildIdentity().platform}};
}

}  // namespace dynsyslab::workflow
