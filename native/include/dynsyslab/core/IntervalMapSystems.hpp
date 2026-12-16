#pragma once
// The one-dimensional maps (IntervalMaps.hpp) as library systems of family "map" (IntervalMapSystems.cpp): listed in the
// system catalogue, resolved with their defaults and ranges, and iterated by map solves (workflow MapSolve.cpp).
#include <dynsyslab/core/System.hpp>

#include <string>

namespace dynsyslab::core {
[[nodiscard]] bool isIntervalMapSystem(const std::string& identifier);
[[nodiscard]] const SystemDescriptor& intervalMapSystemDescriptor(const std::string& identifier);
// Fills defaults, checks the ranges and the initial state (default: the map's standard start), sets the equations version.
[[nodiscard]] SystemConfiguration resolveIntervalMapSystem(const SystemConfiguration& requested);
}  // namespace dynsyslab::core
