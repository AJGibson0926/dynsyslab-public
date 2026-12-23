#pragma once

#include <string>

namespace dynsyslab::core {

// The problem a settings group of the point store belongs to, as text that is equal for equal problems: the system with its
// swept values removed (older store entries kept the plan's base value there), the axes (path and scale: the plotted
// coordinate's meaning) and the section. Starts, time window, retained cycles, transient, solver and block size do not separate
// sweeps: they are one diagram. Numbers are compared at 12 significant digits, as the store's keys round them.
[[nodiscard]] std::string sweepProblem(const std::string& descriptionJson);

}  // namespace dynsyslab::core
