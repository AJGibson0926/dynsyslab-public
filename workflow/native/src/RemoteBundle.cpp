// The coordinator's bin folder as a zip bundle for a one-time worker bootstrap, its verification, and
// the PowerShell bootstrap script (Remote.hpp, docs/architecture/REMOTE_WORKERS.md).
#include <dynsyslab/workflow/Remote.hpp>

#include "RemoteSupport.hpp"

#include <dynsyslab/core/FileDigest.hpp>
#include <dynsyslab/core/Text.hpp>

#include <archive.h>
#include <archive_entry.h>

#include <fstream>
#include <functional>
#include <map>
#include <memory>
#include <stdexcept>
#include <vector>

namespace dynsyslab::workflow {

namespace fs = std::filesystem;
using namespace remote;

namespace {

constexpr const char* kManifestName = "bundle-manifest.json";

struct WriteHandle {
    archive* handle{archive_write_new()};
    ~WriteHandle() { if (handle) archive_write_free(handle); }
};
struct ReadHandle {
    archive* handle{archive_read_new()};
    ~ReadHandle() { if (handle) archive_read_free(handle); }
};

void addEntry(archive* zip, const std::string& name, std::uint64_t size, const std::function<void(archive*)>& write) {
    std::unique_ptr<archive_entry, decltype(&archive_entry_free)> entry(archive_entry_new(), archive_entry_free);
    archive_entry_set_pathname_utf8(entry.get(), name.c_str());
    archive_entry_set_size(entry.get(), static_cast<la_int64_t>(size));
    archive_entry_set_filetype(entry.get(), AE_IFREG);
    archive_entry_set_perm(entry.get(), 0644);
    if (archive_write_header(zip, entry.get()) != ARCHIVE_OK)
        throw std::runtime_error(std::string("bundle entry ") + name + ": " + archive_error_string(zip));
    write(zip);
}

void writeData(archive* zip, const char* data, std::size_t size) {
    if (size && archive_write_data(zip, data, size) < 0)
        throw std::runtime_error(std::string("bundle write: ") + archive_error_string(zip));
}

std::string quoted(const std::string& text) {  // PowerShell single-quoted literal
    std::string result = "'";
    for (const char item : text) { result += item; if (item == '\'') result += '\''; }
    return result + "'";
}

}  // namespace

json::Value createRemoteBundle(const fs::path& binDir, const fs::path& output) {
    const auto files = bundleFiles(binDir);
    json::Value::Array listed;
    for (const auto& relative : files)
        listed.emplace_back(json::Value::Object{{"path", relative.generic_u8string()},
            {"sha256", core::sha256File(binDir / relative)},
            {"size", static_cast<double>(fs::file_size(binDir / relative))}});
    const auto build = localRemoteBuild(binDir);
    const json::Value manifest = json::Value::Object{{"schema", "dynsyslab.remote-bundle/v1"},
        {"build", build.toJson()}, {"created_utc", utcNow()}, {"files", json::Value(listed)}};
    const auto manifestText = json::dump(manifest) + "\n";

    if (output.has_parent_path()) fs::create_directories(output.parent_path());
    auto partial = output;
    partial += core::wide(".partial-" + randomHex(4));
    {
        WriteHandle zip;
        archive_write_set_format_zip(zip.handle);
#ifdef _WIN32
        if (archive_write_open_filename_w(zip.handle, partial.c_str()) != ARCHIVE_OK)
#else
        if (archive_write_open_filename(zip.handle, partial.c_str()) != ARCHIVE_OK)
#endif
            throw std::runtime_error("cannot write " + partial.u8string());
        addEntry(zip.handle, kManifestName, manifestText.size(),
                 [&](archive* handle) { writeData(handle, manifestText.data(), manifestText.size()); });
        std::vector<char> block(1 << 20);
        for (const auto& relative : files) {
            const auto path = binDir / relative;
            addEntry(zip.handle, relative.generic_u8string(), fs::file_size(path), [&](archive* handle) {
                std::ifstream in(path, std::ios::binary);
                while (in) {
                    in.read(block.data(), static_cast<std::streamsize>(block.size()));
                    writeData(handle, block.data(), static_cast<std::size_t>(in.gcount()));
                }
            });
        }
        if (archive_write_close(zip.handle) != ARCHIVE_OK) throw std::runtime_error("cannot finish " + partial.u8string());
    }
    std::error_code error;
    fs::remove(output, error);
    fs::rename(partial, output);
    return json::Value::Object{{"schema", "dynsyslab.remote-bundle-file/v1"},
        {"path", fs::absolute(output).generic_u8string()}, {"sha256", core::sha256File(output)},
        {"size", static_cast<double>(fs::file_size(output))}, {"build", build.toJson()},
        {"files", static_cast<double>(files.size())}};
}

json::Value verifyRemoteBundle(const fs::path& zipOrFolder, const std::string& expectedSha256) {
    json::Value::Array problems;
    json::Value manifest;
    std::map<std::string, std::string> actual;  // path -> sha256
    if (fs::is_directory(zipOrFolder)) {
        manifest = readJsonFile(zipOrFolder / kManifestName);
        if (manifest.isNull()) problems.emplace_back(std::string(kManifestName) + " is missing or unreadable");
        for (const auto& file : manifest.at("files").array()) {
            const auto path = zipOrFolder / fs::u8path(file.at("path").string());
            if (fs::exists(path)) actual[file.at("path").string()] = core::sha256File(path);
        }
    } else {
        if (!fs::exists(zipOrFolder)) throw std::invalid_argument(zipOrFolder.u8string() + " does not exist");
        if (!expectedSha256.empty()) {
            const auto digest = core::sha256File(zipOrFolder);
            if (digest != expectedSha256) problems.emplace_back("zip SHA-256 " + digest + " is not the expected " + expectedSha256);
        }
        ReadHandle zip;
        archive_read_support_format_zip(zip.handle);
#ifdef _WIN32
        if (archive_read_open_filename_w(zip.handle, zipOrFolder.c_str(), 1 << 16) != ARCHIVE_OK)
#else
        if (archive_read_open_filename(zip.handle, zipOrFolder.c_str(), 1 << 16) != ARCHIVE_OK)
#endif
            throw std::runtime_error("cannot read " + zipOrFolder.u8string());
        archive_entry* entry = nullptr;
        std::vector<char> block(1 << 20);
        while (archive_read_next_header(zip.handle, &entry) == ARCHIVE_OK) {
            const char* name = archive_entry_pathname_utf8(entry);
            const std::string path = name ? name : "";
            core::Sha256Stream digest;
            std::string text;
            la_ssize_t got = 0;
            while ((got = archive_read_data(zip.handle, block.data(), block.size())) > 0) {
                digest.update(block.data(), static_cast<std::size_t>(got));
                if (path == kManifestName) text.append(block.data(), static_cast<std::size_t>(got));
            }
            if (got < 0) { problems.emplace_back("entry " + path + " is corrupt"); continue; }
            if (path == kManifestName) {
                try { manifest = json::parse(text); } catch (const std::exception&) {
                    problems.emplace_back(std::string(kManifestName) + " is not JSON");
                }
            } else actual[path] = digest.finish();
        }
        if (manifest.isNull() && problems.empty()) problems.emplace_back(std::string(kManifestName) + " is missing");
    }
    for (const auto& file : manifest.at("files").array()) {
        const auto path = file.at("path").string();
        const auto found = actual.find(path);
        if (found == actual.end()) problems.emplace_back("missing " + path);
        else if (found->second != file.at("sha256").string()) problems.emplace_back("digest differs: " + path);
    }
    return json::Value::Object{{"schema", "dynsyslab.remote-bundle-verification/v1"},
        {"path", fs::absolute(zipOrFolder).generic_u8string()}, {"ok", problems.empty()},
        {"problems", json::Value(problems)}, {"build", manifest.at("build")},
        {"files", static_cast<double>(manifest.at("files").array().size())}};
}

std::string remoteBootstrapScript(const std::string& coordinator, const std::string& tokenFile,
                                  std::size_t workers, const std::string& scratch) {
    const std::string url = coordinator.find("://") == std::string::npos ? "http://" + coordinator : coordinator;
    return
        "# DynSysLab remote worker bootstrap (docs/architecture/REMOTE_WORKERS.md). Run once on the worker machine.\n"
        "$ErrorActionPreference = 'Stop'\n"
        "$Coordinator = " + quoted(url) + "\n"
        "$TokenFile = " + quoted(tokenFile) + "\n"
        "$Scratch = " + quoted(scratch) + "\n"
        "$Headers = @{ '" + std::string(kRemoteTokenHeader) + "' = (Get-Content -Raw -LiteralPath $TokenFile).Trim() }\n"
        "$Info = Invoke-RestMethod -Method Get -Uri \"$Coordinator/v1/bundle/info\" -Headers $Headers\n"
        "$Root = Join-Path $env:LOCALAPPDATA 'DynSysLab\\remote-worker'\n"
        "$Dest = Join-Path $Root ('build-' + $Info.build.digest.Substring(0, 12))\n"
        "New-Item -ItemType Directory -Force -Path $Root | Out-Null\n"
        "$Zip = \"$Dest.zip\"\n"
        "Invoke-WebRequest -UseBasicParsing -Method Get -Uri \"$Coordinator/v1/bundle\" -Headers $Headers -OutFile $Zip\n"
        "$Hash = (Get-FileHash -Algorithm SHA256 -LiteralPath $Zip).Hash.ToLowerInvariant()\n"
        "if ($Hash -ne $Info.sha256) { Remove-Item -LiteralPath $Zip; throw \"bundle digest $Hash is not $($Info.sha256)\" }\n"
        "if (Test-Path -LiteralPath $Dest) { Remove-Item -Recurse -Force -LiteralPath $Dest }\n"
        "Expand-Archive -LiteralPath $Zip -DestinationPath $Dest\n"
        "Remove-Item -LiteralPath $Zip\n"
        "$Cli = Join-Path $Dest 'dynsyslab-cli.exe'\n"
        "& $Cli queue bundle verify $Dest\n"
        "if ($LASTEXITCODE -ne 0) { throw 'bundle verification failed' }\n"
        "Write-Host \"Installed in $Dest. Start the worker with:\"\n"
        "Write-Host \"& '$Cli' queue worker --coordinator " + coordinator.substr(coordinator.find("://") == std::string::npos
            ? 0 : coordinator.find("://") + 3) + " --token-file '$TokenFile' --workers " + std::to_string(workers)
        + " --scratch '$Scratch'\"\n";
}

}  // namespace dynsyslab::workflow
