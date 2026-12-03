// The eigenvalues a stage starts from (SpectrumSource.hpp).
#include "SpectrumSource.hpp"

#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/LongPath.hpp>
#include <dynsyslab/core/SpectrumArchive.hpp>

#include <cmath>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace c = dynsyslab::core;

GivenSpectrum givenSpectrum(const json::Value& settings, const char* ownName, const std::filesystem::path& preceding,
                            double recordInterval, const std::string& method) {
    GivenSpectrum given;
    for (const char* key : {ownName, "spectrum_archive"})
        if (given.path.empty() && !settings.at(key).string().empty()) given.path = std::filesystem::u8path(settings.at(key).string());
    if (given.path.empty()) given.path = preceding;
    if (given.path.empty() || !std::filesystem::is_regular_file(c::extendedLengthPath(given.path)))
        throw std::invalid_argument(method + " requires a spectrum archive (settings \"" + ownName
                                    + "\" or \"spectrum_archive\", or a preceding spectral stage)");
    auto archive = c::readNpz(given.path);
    given.metadata = archive.metadataJson().empty() ? json::Value(json::Value::Object{}) : json::parse(archive.metadataJson());
    if (c::isKrom(archive)) {  // a child stores no spectrum of its own
        given.spectrum = c::loadKoopmanModel(given.path).spectrum();
        return given;
    }
    if (!c::hasSpectrumArrays(archive))
        throw std::invalid_argument(method + ": " + given.path.filename().u8string() + " holds no Koopman spectrum");
    if (!archive.contains("sample_interval")) {
        double interval = given.metadata.at("delta_t").number(0.0);
        if (!(interval > 0) && !archive.contains("continuous_eigenvalues")) interval = recordInterval;
        if (interval > 0) archive.arrays["sample_interval"] = c::NpyArray::fromDoubles({1}, {interval});
    }
    given.spectrum = c::readSpectrumArrays(archive);
    return given;
}

std::vector<std::vector<std::size_t>> modeGroupSetting(const json::Value& settings, std::size_t modes,
                                                       const std::string& method) {
    std::vector<std::vector<std::size_t>> result;
    for (const auto& group : settings.at("mode_groups").array()) {
        std::vector<std::size_t> row;
        for (const auto& value : group.array()) {
            const double index = value.number(-1.0);
            if (!(index >= 0) || std::floor(index) != index || index >= double(modes))
                throw std::invalid_argument(method + " mode_groups must hold mode indices below " + std::to_string(modes));
            row.push_back(static_cast<std::size_t>(index));
        }
        result.push_back(std::move(row));
    }
    return result;
}

void requireIntegrationStates(const SourceData& source, const std::string& method) {
    const auto meta = source.metadataJson.empty() ? json::Value{} : json::parse(source.metadataJson);
    if (meta.at("analysis_coordinates").string() == "archive" && storedInDimensionalUnits(meta))
        throw std::invalid_argument(method + " evaluates the system's observables on its integration coordinates; "
                                    "analysis_coordinates \"archive\" is not supported for a dimensional archive");
    if (!isStateRecord(meta))
        throw std::invalid_argument(method + " needs state trajectories of a system; " + source.path.filename().u8string()
                                    + " holds coordinates or measurements");
}

}  // namespace dynsyslab::workflow::postprocess_detail
