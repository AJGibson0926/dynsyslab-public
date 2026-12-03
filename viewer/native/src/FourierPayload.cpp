#include "FourierPayload.hpp"
#include "DisplayCoordinates.hpp"
#include "TrajectoryPresentation.hpp"

#include <dynsyslab/core/Extrema.hpp>
#include <dynsyslab/core/Fourier.hpp>
#include <dynsyslab/core/TimeSeriesArchive.hpp>

#include <algorithm>
#include <cstdio>
#include <memory>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace dsl {
namespace {

using dynsyslab::core::FourierOptions;
using dynsyslab::core::FourierTransform;
using dynsyslab::core::FourierWindow;
using dynsyslab::core::TimeSeries;
using dynsyslab::core::TimeSeriesArchiveSelection;

struct DisplaySeries {
    TimeSeries values;
    DisplayCoordinateTransform coordinates;
    std::string frequencyLabel, amplitudeLabel;
};

DisplaySeries loadDisplaySeries(const dynsyslab::core::NpzRecord& archive,
                                const json::Value& metadata, bool control) {
    // Prefer the input applied at every controller step, on the controller clock.
    const auto rows = [&](const char* name) {
        return archive.contains(name) && !archive.at(name).shape.empty() ? archive.at(name).shape[0] : 0;
    };
    const bool controllerClock = control && rows("applied_input") > 1
        && rows("applied_input") == rows("estimator_time");
    const TimeSeriesArchiveSelection selection = controllerClock
        ? TimeSeriesArchiveSelection{{"estimator_time"}, {"applied_input"}}
        : control
        ? TimeSeriesArchiveSelection{
            {"control_time", "time", "controlled_time", "free_time"},
            {"control_values", "controls", "controlled_controls",
             "controlled_controls_sample_aligned"}}
        : TimeSeriesArchiveSelection{
            {"time", "controlled_time", "control_time", "free_time"},
            {"values", "states", "controlled_states", "free_training_values"}};
    auto source = dynsyslab::core::loadTimeSeries(archive, selection);
    auto coordinates = displayCoordinateTransform(metadata, source.componentCount());
    // Control archives may carry only the control's coordinate tag; controller and dynamics share the time scaling.
    const auto controlCoordinates = metadata.at("control_coordinate_system").string(
        metadata.at("integration_form").string(metadata.at("coordinate_system").string()));
    const bool dimensionless = coordinates.coordinates == "dimensionless"
        || (control && controlCoordinates == "dimensionless");
    DisplaySeries result;
    result.frequencyLabel = dimensionless ? "frequency (cycles / tau)"
        : metadata.at("time_scale_to_seconds").number(0.0) > 0 ? "frequency (Hz)" : "frequency (cycles / time)";
    result.amplitudeLabel = !control ? "amplitude" : controlCoordinates == "dimensionless"
        ? "control amplitude (dimensionless)" : "control amplitude";
    const auto scale = [&](std::size_t component) {
        return control || component >= coordinates.stateMultipliers.size() ? 1.0 : coordinates.stateMultipliers[component];
    };
    bool identity = coordinates.timeMultiplier == 1.0;
    for (std::size_t c = 0; c < source.componentCount(); ++c) identity = identity && scale(c) == 1.0;
    if (identity) result.values = std::move(source);
    else {
        const std::size_t samples = source.sampleCount(), width = source.componentCount();
        std::vector<double> time(samples), values(samples * width);
        for (std::size_t k = 0; k < samples; ++k) {
            time[k] = source.time(k) * coordinates.timeMultiplier;
            for (std::size_t c = 0; c < width; ++c) values[k * width + c] = source.value(k, c) * scale(c);
        }
        result.values = TimeSeries(std::move(time), std::move(values), width);
    }
    result.coordinates = std::move(coordinates);
    return result;
}

// Peak-preserving thinning of `count` values to at most `limit` blocks: [first, last) of each block.
std::vector<std::pair<std::size_t, std::size_t>> blocks(std::size_t count, std::size_t limit) {
    const std::size_t size = std::max<std::size_t>(1, (count + limit - 1) / limit);
    std::vector<std::pair<std::size_t, std::size_t>> result;
    for (std::size_t first = 0; first < count; first += size) result.push_back({first, std::min(count, first + size)});
    return result;
}

Trace amplitudeTrace(const FourierTransform& transform, std::size_t component, std::size_t frame, bool control) {
    Trace result;
    result.label = "Fourier amplitude"; result.role = control ? "control_spectrum" : "spectrum";
    // Thinned only beyond 65536 bins, so an --x-range zoom keeps full resolution
    // (a 0.001 tau controller clock gives about 30000 bins).
    for (const auto& [first, last] : blocks(transform.binCount, 65536)) {
        std::size_t peak = first;
        for (std::size_t bin = first + 1; bin < last; ++bin)
            if (transform.amplitude(bin, component, frame) > transform.amplitude(peak, component, frame)) peak = bin;
        result.x.push_back(transform.frequencies[peak]);
        result.y.push_back(transform.amplitude(peak, component, frame));
    }
    return result;
}

// The band holding `mass` of a spectrum, at least 1.25 times the peak frequency.
std::optional<std::pair<double, double>> dominantBand(const std::vector<double>& frequencies,
                                                      const std::vector<double>& amplitudes, double mass = 0.995) {
    const auto band = dynsyslab::core::dominantFrequencyRange(frequencies, amplitudes, mass);
    if (band.size() == 2 && band[1] > band[0]) return std::make_pair(band[0], band[1]);
    return std::nullopt;
}

// What the windowed views of one component share.
struct Windowed {
    std::shared_ptr<const FourierTransform> transform;
    std::size_t component{};
    std::pair<double, double> band;   // frequencies shown first
    double largest{};                 // amplitude, away from zero frequency
    FourierView view;                 // with the window length used
    std::string title;                // of the window
};

Windowed windowedTransform(const DisplaySeries& shown, std::size_t component, const FourierView& view) {
    const auto& series = shown.values;
    Windowed out;
    out.component = component; out.view = view;
    auto options = series.fourier().windows(view.windowLength * shown.coordinates.timeMultiplier, view.overlap,
        dynsyslab::core::fourierWindowFromName(view.window), component);
    for (options.fftLength = 256; options.fftLength < 2 * options.windowLength;) options.fftLength *= 2;  // a smooth picture
    out.transform = series.fourier().transform(options);
    const auto& t = *out.transform;
    std::vector<double> peak(t.binCount);
    for (std::size_t frame = 0; frame < t.frameCount; ++frame)
        for (std::size_t bin = 0; bin < t.binCount; ++bin)
            peak[bin] = std::max(peak[bin], t.amplitude(bin, component, frame));
    for (const double value : peak) out.largest = std::max(out.largest, value);
    if (!(out.largest > 0)) out.largest = 1;
    // Where 95% of the power is: by amplitude, a train of sharp pulses would reach far past its main lines.
    auto power = peak;
    for (double& value : power) value *= value;
    out.band = dominantBand(t.frequencies, power, 0.95).value_or(std::make_pair(0.0, t.frequencies.back()));
    out.view.components = series.componentCount();
    out.view.windowLength = double(t.options.windowLength) * t.deltaTime / shown.coordinates.timeMultiplier;
    char text[96];
    std::snprintf(text, sizeof text, "%s window %.4g, %.0f%% overlap", view.window.c_str(),
                  double(t.options.windowLength) * t.deltaTime, 100 * (1 - double(t.options.hop) / double(t.options.windowLength)));
    out.title = text;
    return out;
}

// Amplitude over time and frequency, up to `highest`, as at most columns x rows cells (each the largest of its block).
Figure spectrogramFigure(const Windowed& w, const std::string& name, const DisplaySeries& shown, bool control,
                         double highest, std::size_t columns, std::size_t rows) {
    const auto& t = *w.transform;
    std::size_t bins = t.binCount;
    while (bins > 2 && t.frequencies[bins - 2] >= highest) --bins;
    const auto across = blocks(t.frameCount, columns), up = blocks(bins, rows);
    Figure figure{control ? "control_spectrogram" : "spectrogram", name + " spectrogram (" + w.title + ")",
                  shown.coordinates.timeLabel, shown.frequencyLabel, false};
    figure.valueScale = "log";
    figure.colorLabel = "amplitude";
    figure.ordinateLimits = w.band;
    Trace map;
    map.label = name + " spectrogram"; map.heatmap = true; map.encoding = "scalar";
    map.zShape = {int(up.size()), int(across.size())};
    // The outer edges of the cells, centred on their times and frequencies.
    const double step = t.frameCount > 1 ? t.times[1] - t.times[0] : t.windowDuration(), df = t.frequencies[1] - t.frequencies[0];
    map.x = {t.times.front() - 0.5 * step, t.times.back() + 0.5 * step};
    map.y = {0.0, t.frequencies[bins - 1] + 0.5 * df};
    for (const auto& [lowBin, highBin] : up)
        for (const auto& [first, last] : across) {
            double value = 1e-12 * w.largest;  // a floor the log scale can show
            for (std::size_t frame = first; frame < last; ++frame)
                for (std::size_t bin = lowBin; bin < highBin; ++bin) value = std::max(value, t.amplitude(bin, w.component, frame));
            map.z.push_back(value);
        }
    map.colorLimits = std::make_pair(1e-4 * w.largest, w.largest);  // 80 dB
    figure.traces.push_back(std::move(map));
    return figure;
}

Trace verticalLine(double x, double top) {
    Trace line; line.role = "window"; line.color = "#FFFFFF"; line.lineStyle = "dash"; line.lineWidthPoints = 2;
    line.x = {x, x}; line.y = {0, top};
    return line;
}

// The series with at most two samples per column: each block's smallest and largest.
Trace signalTrace(const TimeSeries& series, std::size_t component, const std::string& name) {
    Trace line; line.label = name; line.role = "data";
    for (const auto& [first, last] : blocks(series.sampleCount(), 1500)) {
        std::size_t low = first, high = first;
        for (std::size_t k = first; k < last; ++k) {
            if (series.value(k, component) < series.value(low, component)) low = k;
            if (series.value(k, component) > series.value(high, component)) high = k;
        }
        for (const auto k : {std::min(low, high), std::max(low, high)}) {
            if (!line.x.empty() && series.time(k) == line.x.back()) continue;
            line.x.push_back(series.time(k)); line.y.push_back(series.value(k, component));
        }
    }
    return line;
}

// One page per window position: the series with the window shaded, the window on the spectrogram, its spectrum.
void addWindowPages(Payload& payload, const Windowed& w, const std::string& name, const DisplaySeries& shown) {
    constexpr std::size_t kPages = 120;
    const auto& t = *w.transform;
    const auto signal = signalTrace(shown.values, w.component, name);
    const auto map = spectrogramFigure(w, name, shown, false, 1.25 * w.band.second, 240, 160);
    const double half = 0.5 * t.windowDuration();
    int page = 0;
    for (const auto& [frame, next] : blocks(t.frameCount, kPages)) {
        const double start = t.times[frame] - half, stop = t.times[frame] + half;
        Figure time{"time", name, shown.coordinates.timeLabel, name, false};
        time.traces.push_back(signal);
        time.automaticInset = false;
        time.spans.push_back({start, stop, "", "#D8242A"});
        Figure where = map;
        for (const double x : {start, stop}) where.traces.push_back(verticalLine(x, map.traces.front().y.back()));
        char text[96];
        std::snprintf(text, sizeof text, "%.5g to %.5g", start, stop);
        Figure spectrum{"fourier", name + " spectrum in the window " + text, shown.frequencyLabel, "amplitude", false};
        spectrum.valueScale = "linear";
        spectrum.traces.push_back(amplitudeTrace(t, w.component, frame, false));
        spectrum.focusX = w.band;
        spectrum.ordinateLimits = std::make_pair(0.0, w.largest);
        time.gridSpan = 2;
        for (auto* figure : {&time, &where, &spectrum}) {
            figure->dashboardPage = page;
            payload.figures.push_back(std::move(*figure));
        }
        payload.pageLabels.push_back(text);
        ++page;
    }
    payload.animation = Payload::Animation{0.25, true, false};
}

}  // namespace

bool isFourierView(const std::string& view) {
    return view == "fourier" || view == "control_fourier" || view == "spectrogram" || view == "control_spectrogram"
        || view == "time_frequency";
}

Payload buildFourierPayload(const std::filesystem::path& source, const std::string& view,
                            const dynsyslab::core::NpzRecord& archive, const json::Value& metadata,
                            const FourierView& settings) {
    const bool control = view.rfind("control_", 0) == 0, pages = view == "time_frequency";
    const auto shown = loadDisplaySeries(archive, metadata, control);
    Payload payload{source.u8string(), view, metadata.at("label").string(source.stem().u8string()), 2};
    if (!shown.coordinates.warning.empty()) payload.warnings.push_back(shown.coordinates.warning);
    const auto name = [&](std::size_t component) {
        return control ? "u" + std::to_string(component)
            : component < shown.coordinates.stateLabels.size() ? shown.coordinates.stateLabels[component]
            : "state " + std::to_string(component);
    };
    const std::size_t components = shown.values.componentCount();
    if (pages && settings.component >= components)
        throw std::invalid_argument("component " + std::to_string(settings.component) + " exceeds the series' "
                                    + std::to_string(components) + " components");
    if (pages) {
        const auto windowed = windowedTransform(shown, settings.component, settings);
        payload.fourier = windowed.view;
        addWindowPages(payload, windowed, name(settings.component), shown);
        decorateTrajectory(payload, metadata, shown.coordinates, {}, settings.component);
        return payload;
    }
    for (std::size_t component = 0; component < components; ++component) {
        if (view == "spectrogram" || view == "control_spectrogram") {
            const auto windowed = windowedTransform(shown, component, settings);
            if (!component) payload.fourier = windowed.view;
            payload.figures.push_back(spectrogramFigure(windowed, name(component), shown, control,
                windowed.transform->frequencies.back(), 800, 1024));
            continue;
        }
        FourierOptions options;
        options.removeMean = true;
        options.window = FourierWindow::hann;
        const auto transform = shown.values.fourier().transform(options);
        Figure figure{control ? "control_fourier" : "fourier", name(component) + " Fourier spectrum", shown.frequencyLabel,
                      shown.amplitudeLabel, false};
        figure.valueScale = "linear";  // log on request (--scale log or the Log toggle)
        figure.traces.push_back(amplitudeTrace(*transform, component, 0, control));
        if (control) figure.traces.back().label = name(component) + " amplitude";
        else figure.focusX = dominantBand(figure.traces.back().x, figure.traces.back().y);
        payload.figures.push_back(std::move(figure));
    }
    decorateTrajectory(payload, metadata, shown.coordinates, {});
    return payload;
}

}  // namespace dsl
