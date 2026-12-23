#include "SystemViewDefaults.hpp"

#include <dynsyslab/core/Settings.hpp>

#include <algorithm>
#include <cctype>

namespace dsl {
namespace {

// The system's entry of resources/settings/views.json; null when it has none.
const dynsyslab::core::json::Value& entry(std::string system) {
    static const dynsyslab::core::json::Value none;
    std::transform(system.begin(), system.end(), system.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    for (auto& c : system) if (c == '-' && system != "rayleigh-plesset") c = '_';
    const auto& systems = dynsyslab::core::settings::value("views", "systems").object();
    const auto found = systems.find(system);
    return found == systems.end() ? none : found->second;
}

}  // namespace

void orderViewsForSystem(const std::string& system, std::vector<std::string>& views) {
    std::vector<std::string> ordered, wanted{dynsyslab::core::settings::text("views", "first")};
    for (const auto& view : entry(system).at("views").array()) wanted.push_back(view.string());
    for (const auto& view : wanted)
        if (std::find(views.begin(), views.end(), view) != views.end()) ordered.push_back(view);
    for (const auto& view : views)
        if (std::find(ordered.begin(), ordered.end(), view) == ordered.end()) ordered.push_back(view);
    views = std::move(ordered);
}

std::optional<std::pair<double, double>> systemCamera(const std::string& system) {
    const auto& camera = entry(system).at("camera").array();
    if (camera.size() != 2) return std::nullopt;
    return std::make_pair(camera[0].number(), camera[1].number());
}

}  // namespace dsl
