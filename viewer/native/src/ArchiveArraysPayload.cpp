// The "archive_arrays" view (ArchiveArraysPayload.hpp).
#include "ArchiveArraysPayload.hpp"

#include "PayloadSampling.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <set>
#include <stdexcept>
#include <variant>

namespace dsl {
namespace {
using dynsyslab::core::ArrayType;
using dynsyslab::core::NpyArray;
using Rows = std::vector<std::pair<std::string, std::string>>;

constexpr std::size_t kCurves = 8;        // a matrix with more columns is a heat map
constexpr std::size_t kSamples = 20000;   // per curve
constexpr std::size_t kCells = 400;       // per heat-map axis
constexpr std::size_t kFigures = 48;
constexpr std::size_t kTableRows = 14, kTableMaximum = 84;

std::string number(double value) {
    char text[32];
    std::snprintf(text, sizeof text, "%.6g", value);
    return text;
}

// Provenance and the system's own description are not results.
bool provenance(const std::string& key) {
    static const std::set<std::string> names{"data_object", "timing", "provenance", "run_provenance", "build",
        "environment", "execution_backend", "settings", "dataset_settings", "parameter_units", "dimensionless_groups",
        "dimensionless_group_units", "nondimensionalization", "controller_configuration", "training_preflight",
        "dataset_references", "analysis_coordinates"};
    return names.count(key) || key.rfind("system", 0) == 0 || key.rfind("resolved_", 0) == 0
        || key.rfind("source", 0) == 0 || key.rfind("equations_", 0) == 0;
}

void flatten(const json::Value& value, const std::string& name, int depth, Rows& rows) {
    if (rows.size() >= kTableMaximum || depth > 4) return;
    const auto& storage = value.storage();
    if (std::holds_alternative<double>(storage)) rows.emplace_back(name, number(value.number()));
    else if (std::holds_alternative<bool>(storage)) rows.emplace_back(name, value.boolean() ? "yes" : "no");
    else if (std::holds_alternative<json::Value::Object>(storage)) {
        for (const auto& [key, item] : value.object())
            if (depth > 0 || !provenance(key)) flatten(item, name.empty() ? key : name + "." + key, depth + 1, rows);
    } else if (std::holds_alternative<json::Value::Array>(storage) && value.array().size() <= 6)
        for (std::size_t i = 0; i < value.array().size(); ++i)
            flatten(value.array()[i], name + "[" + std::to_string(i) + "]", depth + 1, rows);
}

std::string shapeText(const NpyArray& array) {
    std::string text;
    for (const auto extent : array.shape) text += (text.empty() ? "" : " x ") + std::to_string(extent);
    return text;
}

struct Values {  // real values, or the parts of complex ones
    std::vector<double> real, imaginary;
    bool complex() const { return !imaginary.empty(); }
    double shown(std::size_t i) const { return complex() ? std::hypot(real[i], imaginary[i]) : real[i]; }
};

Values valuesOf(const NpyArray& array) {
    Values out;
    if (array.type != ArrayType::complex128) { out.real = array.doubles(); return out; }
    for (const auto z : array.complexDoubles()) { out.real.push_back(z.real()); out.imaginary.push_back(z.imag()); }
    return out;
}

Trace curve(std::string label, const std::vector<double>& x, const std::vector<double>& data,
            std::size_t column, std::size_t width) {
    Trace trace;
    trace.label = std::move(label); trace.lineStyle = "solid"; trace.marker = x.size() <= 64;
    for (const auto i : displayIndices(x.size(), kSamples)) {
        trace.x.push_back(x[i]); trace.y.push_back(data[i * width + column]);
    }
    return trace;
}

Figure heatmap(const std::string& name, const NpyArray& array, const Values& values) {
    const auto rows = displayIndices(array.shape[0], kCells), columns = displayIndices(array.shape[1], kCells);
    Trace trace; trace.label = name; trace.heatmap = true; trace.encoding = "scalar";
    trace.zShape = {static_cast<int>(rows.size()), static_cast<int>(columns.size())};
    for (const auto c : columns) trace.x.push_back(static_cast<double>(c));
    for (const auto r : rows) trace.y.push_back(static_cast<double>(r));
    for (const auto r : rows) for (const auto c : columns) trace.z.push_back(values.shown(r * array.shape[1] + c));
    Figure figure{"matrix", name, "column", "row", false};
    figure.colorLabel = values.complex() ? "modulus" : "value";
    figure.integerXTicks = true;
    figure.traces.push_back(std::move(trace));
    return figure;
}

}  // namespace

Payload buildArchiveArraysPayload(const std::filesystem::path& source, const dynsyslab::core::NpzRecord& record,
                                  const json::Value& metadata) {
    Payload payload{source.u8string(), "archive_arrays", metadata.at("label").string(source.stem().u8string()), 2};
    std::vector<double> clock;
    if (record.contains("time") && record.at("time").shape.size() == 1) {
        clock = record.at("time").doubles();
        const auto unordered = [](double a, double b) { return !(b > a); };
        if (clock.size() < 2 || std::adjacent_find(clock.begin(), clock.end(), unordered) != clock.end()) clock.clear();
    }
    Rows rows;
    if (std::holds_alternative<json::Value::Object>(metadata.storage())) flatten(metadata, "", 0, rows);
    std::vector<Figure> panels;
    for (const auto& [name, array] : record.arrays) {
        if (name == "metadata_json" || array.type == ArrayType::unicode || array.type == ArrayType::unknown) continue;
        if (name == "time" && !clock.empty()) continue;
        const std::size_t count = array.elementCount();
        if (!count) continue;
        if (array.shape.size() > 2) { rows.emplace_back(name, "array " + shapeText(array)); continue; }
        const auto values = valuesOf(array);
        if (count == 1) {
            rows.emplace_back(name, number(values.real[0]) + (values.complex() ? " + " + number(values.imaginary[0]) + " i" : ""));
            continue;
        }
        // A one-row or one-column matrix is a vector.
        const bool vector = array.shape.size() == 1 || array.shape[0] == 1 || array.shape[1] == 1;
        const std::size_t samples = vector ? count : array.shape[0], width = vector ? 1 : array.shape[1];
        if (width > kCurves || (width > 1 && values.complex())) { panels.push_back(heatmap(name, array, values)); continue; }
        const bool timed = samples == clock.size();
        std::vector<double> x = clock;
        if (!timed) { x.resize(samples); for (std::size_t i = 0; i < samples; ++i) x[i] = static_cast<double>(i); }
        Figure figure{"time", name, timed ? "time" : "index", name, false};
        figure.automaticInset = false; figure.integerXTicks = !timed;
        if (values.complex()) {
            figure.traces.push_back(curve("real part", x, values.real, 0, 1));
            figure.traces.push_back(curve("imaginary part", x, values.imaginary, 0, 1));
        } else for (std::size_t c = 0; c < width; ++c)
            figure.traces.push_back(curve(width > 1 ? "column " + std::to_string(c) : std::string{}, x, values.real, c, width));
        panels.push_back(std::move(figure));
    }
    for (std::size_t first = 0; first < rows.size(); first += kTableRows) {
        Figure table{"table", first ? "Metrics (continued)" : "Metrics", "", "", false};
        table.identity = first ? "Metrics " + std::to_string(first / kTableRows + 1) : "Metrics";
        for (std::size_t k = first; k < std::min(rows.size(), first + kTableRows); ++k) table.table.push_back(rows[k]);
        payload.figures.push_back(std::move(table));
    }
    for (auto& panel : panels) {
        if (payload.figures.size() >= kFigures) {
            payload.warnings.push_back("Only the first " + std::to_string(kFigures) + " panels are shown.");
            break;
        }
        payload.figures.push_back(std::move(panel));
    }
    if (payload.figures.empty()) throw std::runtime_error("archive has no numeric arrays or metrics");
    for (std::size_t i = 0; i < payload.figures.size(); ++i) payload.figures[i].dashboardPage = static_cast<int>(i / 4);
    return payload;
}

}  // namespace dsl
