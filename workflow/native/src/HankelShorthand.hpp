#pragma once
#include "PostprocessInternal.hpp"

namespace dynsyslab::workflow::postprocess_detail {
// Rewrites Hankel methods that name physics observables into an explicit
// coordinate_transform {"kind":"channels"} step plus the same Hankel method
// reading that step's columns. Jobs already in explicit form are unchanged. Every source must read the same
// way (the same names are its columns). A later stage's use_previous_output still reads the job's own
// coordinate change: the change is repeated after the inserted one.
json::Value expandHankelCoordinateShorthand(const json::Value& postprocessJob);

// The stage the shorthand rewrote also pools records (settings "additional_sources"): they need the same
// channels as its lead. Publishes each member's coordinate change and returns the settings naming those
// archives instead, with the objects published. Settings without "additional_coordinates" are unchanged.
// Call it before the stage's StageScope, which then records the archives the fit reads.
struct PooledMembers { json::Value settings; std::vector<std::filesystem::path> objects; };
PooledMembers transformPooledMembers(const json::Value& settings, const std::filesystem::path& root, const std::string& label);
} // namespace dynsyslab::workflow::postprocess_detail
