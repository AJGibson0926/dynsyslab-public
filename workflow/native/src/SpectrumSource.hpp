#pragma once
// The eigenvalues a stage starts from, read from another object: a krom (a root or a child, whose pairs come
// from its parents), or any archive with spectrum arrays (core/SpectrumArchive.hpp).
#include "PostprocessInternal.hpp"
#include <dynsyslab/core/Spectrum.hpp>

#include <filesystem>
#include <string>
#include <vector>

namespace dynsyslab::workflow::postprocess_detail {

struct GivenSpectrum {
    std::filesystem::path path;
    dynsyslab::core::Spectrum spectrum;
    json::Value metadata;
};
// The object named by the stage's own setting `ownName`, else by "spectrum_archive", else the preceding stage's
// output. An archive that stores multipliers without their sample interval takes it from its metadata
// (delta_t), else from the record.
[[nodiscard]] GivenSpectrum givenSpectrum(const json::Value& settings, const char* ownName,
                                          const std::filesystem::path& preceding, double recordInterval,
                                          const std::string& method);
// Setting "mode_groups": lists of mode indices below `modes`.
[[nodiscard]] std::vector<std::vector<std::size_t>> modeGroupSetting(const json::Value& settings, std::size_t modes,
                                                                     const std::string& method);
// Refuses a record whose samples are not the system's states in integration coordinates (a coordinate change, or
// dimensional values read with analysis_coordinates "archive"): the stage evaluates the system's observables on
// the samples and publishes functions of the state.
void requireIntegrationStates(const SourceData& source, const std::string& method);

}  // namespace dynsyslab::workflow::postprocess_detail
