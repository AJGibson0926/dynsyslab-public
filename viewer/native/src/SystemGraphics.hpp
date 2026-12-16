#pragma once

#include "dynsyslab_viewer/Model.hpp"

#include <string_view>

namespace dsl {

// Dispatches a trajectory to its system-specific movie generator. State
// names identify the geometric observables independently of column order.
inline bool hasSystemGraphics(std::string_view system) {
    return system == "reddy_szeri" || system == "reddyszeri";
}
Payload buildSystemGraphics(const std::string& source, std::string_view system,
    const std::vector<std::string>& names, const std::vector<double>& clock,
    const std::vector<double>& values);
}  // namespace dsl
