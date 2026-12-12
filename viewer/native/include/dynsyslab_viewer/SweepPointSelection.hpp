#pragma once

#include <optional>
#include <string>

namespace dsl {

struct SweepPointSelection {
    std::string source, axis;
    double parameter{}, ordinate{};
    std::optional<double> slice;
};

}  // namespace dsl
