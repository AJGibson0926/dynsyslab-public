#include "EstimatorPayload.hpp"

#include "DisplayCoordinates.hpp"
#include "PayloadSampling.hpp"

#include <cmath>
#include <stdexcept>
#include <utility>

namespace dsl {
namespace {
using dynsyslab::core::NpyArray;
constexpr const char* kEstimateColor = "#DE9B00";
constexpr const char* kTruthColor = "#94a3b8";

Trace line(std::string label, const std::vector<double>& x, std::vector<double> y, std::string role = "data",
           std::string color = {}, std::string style = "solid") {
    Trace result;
    result.label = std::move(label); result.x = x; result.y = std::move(y);
    result.role = std::move(role); result.color = std::move(color); result.lineStyle = std::move(style);
    return result;
}

// The band |e| <= 2 sigma over the whole record, as a filled region behind the error.
Trace band(double sigma, double from, double to) {
    Trace region = line("\\pm 2\\sigma", {from, to, to, from, from}, {-2 * sigma, -2 * sigma, 2 * sigma, 2 * sigma, -2 * sigma},
                        "estimate_band", kEstimateColor);
    region.fillArea = true;
    region.opacity = 0.18;
    return region;
}

double multiplier(const DisplayCoordinateTransform& transform, std::size_t j) {
    return j < transform.stateMultipliers.size() ? transform.stateMultipliers[j] : 1.0;
}
}  // namespace

Payload estimatorPayload(const std::filesystem::path& source, const std::string& view,
                         const dynsyslab::core::NpzRecord& record, const json::Value& metadata) {
    const NpyArray* clock = select(record, {"estimator_time"}, 1);
    const NpyArray* measured = select(record, {"measurement_values"});
    const NpyArray* predicted = select(record, {"measurement_estimate"});
    if (!clock || !measured || !predicted || measured->shape.empty() || predicted->shape != measured->shape
        || measured->shape[0] != clock->shape[0])
        throw std::runtime_error("archive has no estimator measurement record");
    const std::size_t rows = clock->shape[0];
    const NpyArray* truth = select(record, {"estimator_true_state"}, 2);
    const NpyArray* estimate = select(record, {"state_estimate"}, 2);
    const bool states = truth && estimate && truth->shape == estimate->shape && truth->shape[0] == rows;
    const auto coordinates = displayCoordinateTransform(metadata, states ? truth->shape[1] : 0);
    const auto indices = displayIndices(rows, 200000);
    const auto time = transformDisplayTime(sampledVector(clock, rows, indices), coordinates);
    const auto column = [&](const NpyArray& array, std::size_t j) {
        return array.shape.size() == 2 ? sampledColumn(array, j, indices) : sampledVector(&array, array.elementCount(), indices);
    };
    Payload payload{source.u8string(), view, metadata.at("label").string(source.stem().u8string()), 2};
    if (states) {
        const NpyArray* variance = select(record, {"state_estimate_variance"}, 1);
        for (std::size_t j = 0; j < truth->shape[1]; ++j) {
            const double scale = multiplier(coordinates, j);
            const std::string name = j < coordinates.stateLabels.size() ? coordinates.stateLabels[j] : "x_{" + std::to_string(j + 1) + "}";
            auto x = column(*truth, j), xhat = column(*estimate, j);
            for (auto& v : x) v *= scale;
            for (auto& v : xhat) v *= scale;
            Figure both{"time", "Estimate and true state", coordinates.timeLabel, name + coordinates.suffix, false};
            both.traces.push_back(line("true state", time, x, "truth", kTruthColor));
            both.traces.push_back(line("estimate", time, xhat, "estimate", kEstimateColor, "dash"));
            payload.figures.push_back(std::move(both));
            std::vector<double> error(x.size());
            for (std::size_t k = 0; k < error.size(); ++k) error[k] = xhat[k] - x[k];
            Figure wrong{"time", "Estimation error", coordinates.timeLabel, "\\hat{" + name + "} - " + name, false};
            if (variance && j < variance->elementCount() && !time.empty()) {
                const double sigma = std::sqrt(std::max(0.0, variance->doubles().at(j))) * std::abs(scale);
                if (std::isfinite(sigma) && sigma > 0) wrong.traces.push_back(band(sigma, time.front(), time.back()));
            }
            wrong.traces.push_back(line("error", time, std::move(error), "data"));
            payload.figures.push_back(std::move(wrong));
        }
    }
    const std::size_t width = measured->shape.size() == 2 ? measured->shape[1] : 1;
    const NpyArray* innovation = select(record, {"innovation"});
    for (std::size_t j = 0; j < width; ++j) {
        const std::string name = width == 1 ? "y" : "y_{" + std::to_string(j) + "}";
        Figure figure{"time", "Measurement and estimator prediction", coordinates.timeLabel, name, false};
        figure.traces.push_back(line("measured", time, column(*measured, j), "data"));
        figure.traces.push_back(line("predicted", time, column(*predicted, j), "estimate", kEstimateColor, "dash"));
        payload.figures.push_back(std::move(figure));
        if (innovation && innovation->shape == measured->shape) {
            Figure residual{"time", "Innovation", coordinates.timeLabel, name + " - \\hat{" + name + "}", false};
            residual.traces.push_back(line("innovation", time, column(*innovation, j), "data"));
            payload.figures.push_back(std::move(residual));
        }
    }
    return payload;
}

}  // namespace dsl
