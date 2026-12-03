#include "CoordinateChangeKinds.hpp"
#include "CoordinateChannels.hpp"
#include "DerivativeSettings.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {

// kind "measured_derivatives": measured channels, optional measurement noise, and their time
// derivatives from a noise-robust differentiator. Coordinates are [y_1, y_1', y_2, y_2', ...] and
// coordinate_derivatives [y_1', y_1'', ...] (the same differentiator applied twice), so coordinate
// SINDy can use gamma_method "measured". Channels are catalog observables evaluated on a physical
// source (the simulated sensor) or columns of a coordinate archive.
dynsyslab::core::CoordinateSeries measuredDerivativeCoordinates(const SourceData& source, const json::Value& settings,
                                                     json::Value& meta, bool physicalSource) {
    namespace c = dynsyslab::core;
    const std::size_t n = source.samples();
    if (n < 5) throw std::invalid_argument("measured_derivatives needs at least 5 samples");
    const double dt = source.time()[1] - source.time()[0];
    for (std::size_t i = 2; i < n; ++i)
        if (!(std::abs((source.time()[i] - source.time()[i - 1]) - dt) <= 1e-6 * std::abs(dt) + 1e-14 * std::abs(source.time()[i])))
            throw std::invalid_argument("measured_derivatives needs uniformly sampled data");
    std::vector<std::vector<double>> channels, clean; std::vector<std::string> names;
    std::vector<std::vector<double>> reference;
    std::vector<std::string> observables;
    if (!settings.at("observable").isNull()) observables.push_back(settings.at("observable").string());
    for (const auto& v : settings.at("observables").array()) observables.push_back(v.string());
    if (!observables.empty()) {
        if (!physicalSource) throw std::invalid_argument("measured_derivatives observables need a physical state source; use columns");
        const auto system = c::createSystem(systemConfiguration(source));
        if (system->descriptor().stateDimension != source.dimension())
            throw std::invalid_argument("measured_derivatives observables need the system's full state");
        const auto catalog = system->observableCatalog();
        auto evaluate = [&](const std::string& name) {
            const auto& map = catalog.at(name);
            if (map.outputDimension() != 1) throw std::invalid_argument("measured_derivatives channels must be scalar: " + name);
            std::vector<double> y(n);
            for (std::size_t i = 0; i < n; ++i) y[i] = map.evaluateReal(&source.values()[i * source.dimension()]).front();
            return y;
        };
        for (const auto& name : observables) { channels.push_back(evaluate(name)); names.push_back(name); }
        for (const auto& v : settings.at("reference_derivatives").array()) reference.push_back(evaluate(v.string()));
    } else {
        const auto columns = timeSeriesColumnNames(source);
        for (const auto& v : settings.at("columns").array()) {
            const auto k = columnIndex(v, columns, "measured_derivatives");
            std::vector<double> y(n); for (std::size_t i = 0; i < n; ++i) y[i] = source.values()[i * source.dimension() + k];
            channels.push_back(y); names.push_back("q_" + std::to_string(k + 1));
        }
    }
    if (channels.empty()) throw std::invalid_argument("measured_derivatives needs observable(s) or columns");
    if (!reference.empty() && reference.size() != channels.size())
        throw std::invalid_argument("reference_derivatives needs one entry per channel");
    const auto derivative = parseDerivativeSpec(settings.at("derivative"));
    const auto noiseBase = parseNoiseSpec(settings.at("noise"));
    const auto valuesMode = settings.at("values").string("smoothed");
    if (valuesMode != "smoothed" && valuesMode != "measured") throw std::invalid_argument("measured_derivatives values must be smoothed or measured");
    const std::size_t m = channels.size();
    std::vector<double> values(n * 2 * m), rates(n * 2 * m);
    json::Value::Array noiseStd, derivativeError, valueError;
    for (std::size_t k = 0; k < m; ++k) {
        auto noise = noiseBase; noise.seed += 1000003u * k;
        const auto noisy = c::addMeasurementNoise(channels[k], dt, noise, settings.at("noise_scale").number(0));
        const auto first = c::differentiate(noisy, dt, derivative);
        const auto second = c::differentiate(first.derivative, dt, derivative);
        const auto& y = valuesMode == "measured" ? noisy : first.values;
        for (std::size_t i = 0; i < n; ++i) {
            values[i * 2 * m + 2 * k] = y[i]; values[i * 2 * m + 2 * k + 1] = first.derivative[i];
            rates[i * 2 * m + 2 * k] = first.derivative[i]; rates[i * 2 * m + 2 * k + 1] = second.derivative[i];
        }
        noiseStd.emplace_back(c::estimateWhiteNoiseStd(noisy));
        auto relative = [&](const std::vector<double>& a, const std::vector<double>& b) {
            const std::size_t skip = n / 50; double e = 0, r = 0;
            for (std::size_t i = skip; i + skip < n; ++i) { e += (a[i] - b[i]) * (a[i] - b[i]); r += b[i] * b[i]; }
            return r > 0 ? std::sqrt(e / r) : 0.0;
        };
        valueError.emplace_back(relative(y, channels[k]));
        if (!reference.empty()) derivativeError.emplace_back(relative(first.derivative, reference[k]));
    }
    json::Value record = json::Value::Object{};
    record.object()["noise"] = settings.at("noise"); record.object()["derivative"] = settings.at("derivative");
    record.object()["values"] = valuesMode; record.object()["noise_std_estimate"] = std::move(noiseStd);
    record.object()["relative_value_error"] = std::move(valueError);
    if (!reference.empty()) record.object()["relative_derivative_error"] = std::move(derivativeError);
    meta.object()["measured_derivative"] = std::move(record);
    meta.object()["derivative_evidence"] = "measured/" + derivative.method;
    if (settings.at("names").isNull()) {
        json::Value::Array out;
        for (const auto& name : names) { out.emplace_back(name); out.emplace_back(name + "_dot"); }
        meta.object()["coordinate_names"] = std::move(out);
    }
    return {c::TimeSeries(source.time(), values, 2 * m), c::TimeSeries(source.time(), rates, 2 * m)};
}

}  // namespace dynsyslab::workflow::postprocess_detail
