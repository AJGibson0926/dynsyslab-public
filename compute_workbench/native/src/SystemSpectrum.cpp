#include "SystemSpectrum.hpp"

#include "dynsyslab_viewer/Json.hpp"

#include <dynsyslab/workflow/Postprocess.hpp>

#include <windows.h>

#include <map>
#include <stdexcept>
#include <string>

namespace dsl::compute {

bool knownSpectrum(const std::string& identifier) {
    static std::map<std::string, bool> known;   // the catalogue does not change while the program runs
    const auto found = known.find(identifier);
    if (found != known.end()) return found->second;
    bool result = false;
    try {
        dynsyslab::core::SystemConfiguration system;
        system.identifier = identifier;
        result = !dynsyslab::core::createSystem(system)->dynamicalKnowledge().eigenfunctions.empty();
    } catch (const std::exception&) {}   // a lattice model or a map: no catalogue of eigenfunctions
    return known[identifier] = result;
}

SystemSpectrum::SystemSpectrum()
    : root_(std::filesystem::temp_directory_path() / ("DynSysLab-spectrum-" + std::to_string(GetCurrentProcessId()))) {}

SystemSpectrum::~SystemSpectrum() {
    std::error_code ignored;
    std::filesystem::remove_all(root_, ignored);
}

std::filesystem::path SystemSpectrum::load(const dynsyslab::core::SystemConfiguration& system) const {
    auto key = system.identifier + '\n' + system.preset;
    for (const auto& [name, value] : system.parameters) key += '\n' + name + '=' + dsl::json::dump(dsl::json::Value(value));
    const std::lock_guard lock(guard_);
    auto& archive = loaded_[key];
    if (archive.empty()) archive = save(system, root_);
    return archive;
}

std::filesystem::path SystemSpectrum::save(const dynsyslab::core::SystemConfiguration& system, const std::filesystem::path& archives) {
    using J = dsl::json::Value;
    J::Object parameters;
    for (const auto& [name, value] : system.parameters) parameters[name] = value;
    const J job(J::Object{{"schema", "dynsyslab.compute-job/v1"}, {"kind", "postprocess"},
        {"label", system.identifier + " known spectrum"},
        {"system", J(J::Object{{"name", system.identifier}, {"preset", system.preset}, {"parameters", J(std::move(parameters))}})},
        {"methods", J(J::Array{J(J::Object{{"name", "eigenfunction_expansion"}, {"settings", J(J::Object{{"library", true}})}})})}});
    const auto result = dynsyslab::workflow::executePostprocess(dynsyslab::workflow::json::parse(dsl::json::dump(job)), archives);
    if (result.archives.empty()) throw std::runtime_error("The known eigenfunctions of this system could not be loaded");
    return result.archives.front();
}

}  // namespace dsl::compute
