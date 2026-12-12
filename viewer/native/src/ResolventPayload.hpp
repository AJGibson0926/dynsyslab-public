#pragma once

#include "dynsyslab_viewer/Model.hpp"

namespace dsl {

struct ResolventMode {
    std::complex<double> value;
    std::string label;
};

struct ResolventWindow {
    double x0{}, x1{}, y0{}, y1{};
    [[nodiscard]] bool contains(std::complex<double> z) const;
};

struct ResolventSettings {
    std::vector<ResolventMode> modes;
    std::vector<std::size_t> selected;
    ResolventWindow detail;
    double innerRadius = 0.5, outerRadius = 1.035, cap = 250, colorMinimum = 2.5, colorMaximum = 250;
    double azimuth = -73, elevation = 59;
    bool equalHorizontalAxes = true, showColorbar = false;
    std::string gainScale = "linear", colorMap = "jet", colorScale = "log", camera = "oblique";
};

[[nodiscard]] bool isResolventView(const std::string& view);
[[nodiscard]] ResolventSettings readResolventSettings(const json::Value& document);
void writeResolventSettings(json::Value& document, const ResolventSettings& settings);

// Two views of the same declared finite normal spectrum (DocumentPayload.hpp).
Payload buildResolventPayload(const json::Value& document, const std::string& view,
                              const std::string& source);

}  // namespace dsl
