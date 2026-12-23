#pragma once
// Exploration and diagnostic modes of dynsyslab_connection_tests (connection_explore.cpp).
#include <string>

namespace connection_explore {
// Runs the mode `only` (argv as given to main); returns 0 when `only` is not an exploration mode.
int run(const std::string& only, int argc, char** argv);
}  // namespace connection_explore
