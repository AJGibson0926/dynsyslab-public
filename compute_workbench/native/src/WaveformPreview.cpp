#include "dynsyslab_compute/WaveformPreview.hpp"

#include "dynsyslab_viewer/Json.hpp"

#include <dynsyslab/core/Text.hpp>
#include <dynsyslab/workflow/Waveform.hpp>

#include <cmath>
#include <memory>
#include <stdexcept>

namespace dsl::compute {

void setWaveformPreview(dsl::PlotCanvas& preview, const std::string& encoded, double startTime, double stopTime) {
    if (!std::isfinite(startTime) || !std::isfinite(stopTime) || stopTime <= startTime) {
        startTime = 0.0;
        stopTime = 10.0;
    }
    try {
        const auto settings = dsl::json::parse(encoded.empty() ? "{}" : encoded);
        const bool physical = !settings.at("frequencies_hz").isNull() || !settings.at("frequency_hz").isNull();
        dsl::Trace input;
        input.y = dynsyslab::workflow::sampleWaveform(settings, startTime, stopTime, 400);
        if (input.y.size() < 2) throw std::invalid_argument("The waveform has no samples.");
        for (std::size_t i = 0; i < input.y.size(); ++i)
            input.x.push_back(startTime + (stopTime - startTime) * static_cast<double>(i) / static_cast<double>(input.y.size() - 1));
        dsl::Figure figure;
        figure.kind = "time";
        figure.xLabel = physical ? "t\\;(\\mathrm{s})" : "t";
        figure.yLabel = "$u(t)$";
        figure.legendPlacement = "none";
        figure.automaticInset = false;
        figure.traces.push_back(std::move(input));
        auto payload = std::make_shared<dsl::Payload>();
        payload->view = "waveform";
        payload->figures.push_back(std::move(figure));
        preview.setPayload(std::move(payload));
    } catch (const std::exception& error) {
        preview.setMessage(L"Planned input", dynsyslab::core::wide(error.what()));
    }
}

}  // namespace dsl::compute
