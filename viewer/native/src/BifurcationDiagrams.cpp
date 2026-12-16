// The bifurcation diagram of each system: a parameter sweep of this archive, or of another one it lists.
#include "dynsyslab_viewer/DocumentView.hpp"

#include "DocumentPayload.hpp"
#include "SweepPayload.hpp"

#include <algorithm>
#include <fstream>
#include <stdexcept>

namespace dsl {
namespace {
namespace json = dynsyslab::core::json;
std::filesystem::path listFile(const std::filesystem::path& root) { return root / L"management" / L"sweep-archives.json"; }
}  // namespace

Payload documentPayload(const std::filesystem::path& source, const std::string& view) { return buildDocumentPayload(source, view); }

std::vector<std::filesystem::path> sweepArchives(const std::filesystem::path& archiveRoot) {
    std::vector<std::filesystem::path> out{archiveRoot};
    std::error_code error;
    if (!std::filesystem::is_regular_file(listFile(archiveRoot), error)) return out;
    try {
        const auto list = json::load(listFile(archiveRoot).wstring());
        for (const auto& folder : list.at("archives").array())
            if (auto path = std::filesystem::u8path(folder.string()); std::filesystem::is_directory(path / L"sweeps", error)) out.push_back(std::move(path));
    } catch (const std::exception&) {}   // not a list: this archive alone
    return out;
}

void addSweepArchive(const std::filesystem::path& archiveRoot, std::filesystem::path folder) {
    std::error_code error;
    if (folder.filename() == L"sweeps") folder = folder.parent_path();
    if (!std::filesystem::is_directory(folder / L"sweeps", error)) throw std::runtime_error("This folder has no sweeps in it");
    json::Value::Array folders;
    for (const auto& known : sweepArchives(archiveRoot)) {
        if (std::filesystem::equivalent(known, folder, error)) return;
        if (known != archiveRoot) folders.emplace_back(known.u8string());
    }
    folders.emplace_back(folder.u8string());
    std::filesystem::create_directories(listFile(archiveRoot).parent_path());
    std::ofstream output(listFile(archiveRoot), std::ios::binary);
    output << json::dump(json::Value::Object{{"schema", "dynsyslab.sweep-archives/v1"}, {"archives", std::move(folders)}}) << '\n';
    if (!output) throw std::runtime_error("The list of sweep archives could not be written");
}

// A file in the per-system pack can be produced by many sweeps. This picks a starting sheet; the composite loader and the page
// controls go through the data and jobs of the system from there.
std::map<std::string, std::filesystem::path> bifurcationDiagrams(const std::filesystem::path& archiveRoot) {
    struct Candidate { std::filesystem::path source; double points{}; bool oneAxis{}; };
    std::map<std::string, Candidate> available;
    std::error_code error;
    for (const auto& root : sweepArchives(archiveRoot)) {
        const auto sweeps = root / L"sweeps";
        if (!std::filesystem::is_directory(sweeps, error)) continue;
        const auto systems = sweepSystemsBySettings(root);
        for (const auto& entry : std::filesystem::directory_iterator(sweeps, error)) {
            const auto source = entry.path() / L"status.json";
            if (!std::filesystem::is_regular_file(source, error)) continue;
            try {
                const auto status = json::load(source.wstring());
                if (!isSweepStatus(status)) continue;
                const auto system = sweepSystemIdentifier(status, source, &systems);
                const auto key = system.empty() ? source.generic_u8string() : system;
                const Candidate candidate{source, status.at("points").at("done").number(), status.at("sweep").at("axes").array().size() == 1};
                const auto now = available.find(key);
                if (now == available.end() || candidate.oneAxis > now->second.oneAxis
                    || (candidate.oneAxis == now->second.oneAxis && (candidate.points > now->second.points
                        || (candidate.points == now->second.points && candidate.source < now->second.source))))
                    available[key] = candidate;
            } catch (const std::exception&) {}
        }
    }
    std::map<std::string, std::filesystem::path> out;
    for (const auto& [key, candidate] : available) out[key] = candidate.source;
    return out;
}

}  // namespace dsl
