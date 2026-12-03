#pragma once
// The post-processing method names and what kind each is, in one place: planning (Plan.cpp), dispatch
// (Postprocess.cpp) and pooling (PostprocessPooling.cpp) all read these, so the lists cannot drift.
#include <dynsyslab/core/Json.hpp>

#include <string>
#include <vector>

namespace dynsyslab::workflow::methods {

// Every method the native post-processor runs (an "extension" stage is accepted besides these).
[[nodiscard]] bool supported(const std::string& name);
[[nodiscard]] std::vector<std::string> names();  // all of them, sorted
// Methods that read all of a job's sources together (one archive per stage, not one per source).
[[nodiscard]] bool pooled(const std::string& name);
// The Koopman spectral fits (KoopmanSpectralPostprocess.cpp): EDMD/ResDMD/mpEDMD and relatives.
[[nodiscard]] bool spectralFit(const std::string& name);
// Methods that accept "use_previous_hankel" (a Hankel decomposition of a preceding stored matrix).
[[nodiscard]] bool usesHankel(const std::string& name);
// Fits and krom edits whose output carries eigenvalues a following sindy, boundary_eigenfunctions or
// eigenvalue_optimization may take (not reports that quote another object's).
[[nodiscard]] bool publishesSpectrum(const std::string& name);
// Fits that pool further records of the same system from settings "additional_sources" (and so accept
// "pool": true).
[[nodiscard]] bool readsAdditionalSources(const std::string& name);

// Per-source fits that analyse the stored (dimensional) values on "analysis_coordinates": "archive".
[[nodiscard]] bool readsArchiveCoordinates(const std::string& name);

// The settings a method reads, sorted; and an error for a setting it does not read or one of the wrong
// type (MethodSettings.cpp). Extension stages are not checked. Names starting with "_", "comment" and "note"
// are annotations.
[[nodiscard]] std::vector<std::string> settingNames(const std::string& method);
void checkSettings(const std::string& method, const core::json::Value& settings);

}  // namespace dynsyslab::workflow::methods
