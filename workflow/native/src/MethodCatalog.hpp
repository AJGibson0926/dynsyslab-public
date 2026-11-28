#pragma once
// The post-processing method names and what kind each is, in one place: planning (Plan.cpp), dispatch
// (Postprocess.cpp) and pooling (PostprocessPooling.cpp) all read these, so the lists cannot drift.
#include <string>

namespace dynsyslab::workflow::methods {

// Every method the native post-processor runs (an "extension" stage is accepted besides these).
[[nodiscard]] bool supported(const std::string& name);
// Methods that read all of a job's sources together (one archive per stage, not one per source).
[[nodiscard]] bool pooled(const std::string& name);
// The Koopman spectral fits (KoopmanSpectralPostprocess.cpp): EDMD/ResDMD/mpEDMD and relatives.
[[nodiscard]] bool spectralFit(const std::string& name);
// Methods that accept "use_previous_hankel" (a Hankel decomposition of a preceding stored matrix).
[[nodiscard]] bool usesHankel(const std::string& name);
// Fits that pool further records of the same system from settings "additional_sources" (and so accept
// "pool": true).
[[nodiscard]] bool readsAdditionalSources(const std::string& name);

}  // namespace dynsyslab::workflow::methods
