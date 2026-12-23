#pragma once

#include <optional>
#include <string>

namespace dsl {

struct SweepPointSelection {
    std::string source, axis;
    double parameter{}, ordinate{};
    std::optional<double> slice;
    std::optional<double> rangeStart;
    std::string archiveRoot;   // the archive that holds the sweep: the sweep's trajectory is found and computed there
};

}  // namespace dsl
