// Which archives are loops along a target and their views. Apart from the plots, so the catalogue needs no plotting code.
#include "LoopAlongTargetPayload.hpp"

#include <algorithm>

namespace dsl {

namespace json = dynsyslab::core::json;

bool isAlongTarget(const json::Value& metadata) {
    std::size_t timed = 0;
    for (const auto& n : metadata.at("loop_names").array())
        if (!metadata.at("loop_robustness").at(n.string()).at("time").isNull() && ++timed >= 2) return true;
    return false;
}

std::vector<std::string> alongTargetViews() {
    return {"loop_margins", "loop_poles", "nyquist_surface", "nyquist", "loop_bode_surface", "loop_bode", "sensitivity_surface", "sensitivity"};
}

bool isAlongTargetView(const std::string& view) {
    const auto views = alongTargetViews();
    return std::find(views.begin(), views.end(), view) != views.end();
}

}  // namespace dsl
