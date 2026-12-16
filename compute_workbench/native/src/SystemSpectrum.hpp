#pragma once
// A system's known Koopman spectrum as an archive the Viewer can show: the pipeline's library load
// (post-processing method eigenfunction_expansion, "library": true), run into a temporary folder that goes with the program.
#include <dynsyslab/core/System.hpp>

#include <filesystem>
#include <map>
#include <mutex>
#include <string>

namespace dsl::compute {

// The catalogue holds eigenfunctions for this system. Call from the window thread.
bool knownSpectrum(const std::string& identifier);

class SystemSpectrum {
public:
    SystemSpectrum();
    ~SystemSpectrum();
    SystemSpectrum(const SystemSpectrum&) = delete;
    SystemSpectrum& operator=(const SystemSpectrum&) = delete;
    // The archive of the system with these parameters; computed once for each, safe on a background thread.
    std::filesystem::path load(const dynsyslab::core::SystemConfiguration& system) const;
    // The same archive among the user's own, so that a K-ROM can be made from it: an extracted K-ROM refers to its parent.
    static std::filesystem::path save(const dynsyslab::core::SystemConfiguration& system, const std::filesystem::path& archives);

private:
    std::filesystem::path root_;
    mutable std::mutex guard_;
    mutable std::map<std::string, std::filesystem::path> loaded_;   // by the system's name, preset and parameters
};

}  // namespace dsl::compute
