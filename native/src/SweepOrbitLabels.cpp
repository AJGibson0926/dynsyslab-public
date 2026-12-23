// Label sidecars of sweep orbits and their rotation/mirror classes (SweepOrbitLabels.hpp).
#include <dynsyslab/core/SweepOrbitLabels.hpp>

#include <dynsyslab/core/FileDigest.hpp>
#include <dynsyslab/core/Settings.hpp>
#include <dynsyslab/core/SystemSettings.hpp>

#include <cmath>
#include <fstream>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
namespace fs = std::filesystem;

constexpr double kPi = 3.141592653589793238462643383279502884;

json::Value finite(double value) { return json::Value(std::isfinite(value) ? value : 0.0); }

json::Value numbers(const std::vector<double>& values) {
    json::Value::Array result;
    for (const double value : values) result.push_back(finite(value));
    return json::Value(std::move(result));
}

json::Value sizes(const std::vector<std::size_t>& values) {
    json::Value::Array result;
    for (const auto value : values) result.emplace_back(static_cast<double>(value));
    return json::Value(std::move(result));
}

void writeAtomically(const fs::path& path, const json::Value& document) {
    fs::create_directories(path.parent_path());
    auto temporary = path;
    temporary += L".tmp";
    {
        std::ofstream out(temporary, std::ios::binary | std::ios::trunc);
        out << json::dump(document);
        if (!out) throw std::runtime_error("cannot write " + temporary.u8string());
    }
    fs::rename(temporary, path);
}

}  // namespace

fs::path sweepLabelsPath(const fs::path& archiveRoot, const std::string& key) {
    return archiveRoot / L"sweep_labels" / fs::u8path(sha256Text(key).substr(0, 24) + ".json");
}

fs::path unnamedSweepClockPath(const fs::path& archiveRoot) { return archiveRoot / L"sweep_labels" / L"clock.json"; }

json::Value sweepClockProblem(const json::Value& description) {
    const auto& system = description.at("system");
    const auto name = system.at("name").string();
    json::Value::Object parameters;
    if (settings::has("systems/" + name))
        for (const auto& [key, value] : systemSettings(name).defaults.parameters)
            if (const auto* fixed = std::get_if<double>(&value)) parameters[key] = json::Value(*fixed);
    if (std::holds_alternative<json::Value::Object>(system.at("parameters").storage()))
        for (const auto& [key, value] : system.at("parameters").object()) parameters[key] = value;
    return json::Value::Object{{"system", name}, {"parameters", std::move(parameters)},
        {"frequency_hz", system.at("driver").at("frequency_hz").number(0.0)}};
}

fs::path sweepClockPath(const fs::path& archiveRoot, const json::Value& problem) {
    return archiveRoot / L"sweep_clocks" / fs::u8path(problem.at("system").string() + "-" + sha256Text(json::dump(problem)).substr(0, 16) + ".json");
}

void writeSweepLabels(const fs::path& path, const SweepOrbitLabels& labels) {
    if (fs::exists(path)) throw std::runtime_error(path.u8string() + " exists: labels are written once");
    json::Value::Array orbits;
    for (const auto& orbit : labels.orbits) {
        json::Value::Object item{{"row", static_cast<double>(orbit.row)}, {"coordinate", finite(orbit.coordinate)},
            {"period", static_cast<double>(orbit.period)}, {"bands", static_cast<double>(orbit.bands)},
            {"centroids", numbers(orbit.centroids)}, {"diameter", finite(orbit.diameter)},
            {"resonance", orbit.resonance}, {"multiplier", numbers({orbit.multiplierReal, orbit.multiplierImag})},
            {"exponent", finite(orbit.exponent)}, {"mean_angle", finite(orbit.meanAngle)},
            {"angle_span", finite(orbit.angleSpan)}, {"winding", finite(orbit.winding)},
            {"mirror_distance", finite(orbit.mirrorDistance)}};
        if (!orbit.error.empty()) item["error"] = orbit.error;
        if (orbit.hasRadices) item["radices"] = sizes(orbit.radices);
        if (orbit.start >= 0) item["start"] = static_cast<double>(orbit.start);
        orbits.emplace_back(std::move(item));
    }
    json::Value::Array angles;
    for (const auto angle : labels.angles) angles.emplace_back(static_cast<double>(angle));
    const json::Value document(json::Value::Object{{"schema", kSweepOrbitLabelsSchema}, {"source", labels.source},
        {"dimension", static_cast<double>(labels.dimension)}, {"angles", json::Value(std::move(angles))},
        {"seconds", finite(labels.seconds)}, {"orbits", json::Value(std::move(orbits))}});
    writeAtomically(path, document);
}

bool addSweepLabelRadices(const fs::path& path, const std::vector<std::vector<std::size_t>>& radices,
                          const std::vector<long>& starts) {
    std::error_code error;
    if (!fs::exists(path, error)) return false;
    auto document = json::load(path.wstring());
    if (document.at("schema").string() != kSweepOrbitLabelsSchema) return false;
    auto& orbits = document.at("orbits").array();
    if (orbits.size() != radices.size() || orbits.size() != starts.size()) throw std::invalid_argument(path.u8string() + ": one radix list per orbit is needed");
    for (const auto& item : orbits) if (item.object().count("radices")) return false;
    for (std::size_t i = 0; i < orbits.size(); ++i) {
        orbits[i].object()["radices"] = sizes(radices[i]);
        if (starts[i] >= 0) orbits[i].object()["start"] = static_cast<double>(starts[i]);
    }
    writeAtomically(path, document);
    return true;
}

std::optional<SweepOrbitLabels> readSweepLabels(const fs::path& path) {
    std::error_code error;
    if (!fs::exists(path, error)) return std::nullopt;
    const auto document = json::load(path.wstring());
    if (document.at("schema").string() != kSweepOrbitLabelsSchema) return std::nullopt;
    SweepOrbitLabels labels;
    labels.source = document.at("source").string();
    labels.dimension = static_cast<std::size_t>(document.at("dimension").number(0.0));
    for (const auto& angle : document.at("angles").array()) labels.angles.push_back(static_cast<std::size_t>(angle.number()));
    labels.seconds = document.at("seconds").number(0.0);
    for (const auto& item : document.at("orbits").array()) {
        SweepOrbitLabel orbit;
        orbit.row = static_cast<std::size_t>(item.at("row").number(0.0));
        orbit.coordinate = item.at("coordinate").number(0.0);
        orbit.period = static_cast<std::size_t>(item.at("period").number(0.0));
        orbit.bands = static_cast<std::size_t>(item.at("bands").number(1.0));
        for (const auto& value : item.at("centroids").array()) orbit.centroids.push_back(value.number());
        orbit.diameter = item.at("diameter").number(0.0);
        orbit.resonance = item.at("resonance").string();
        const auto& multiplier = item.at("multiplier").array();
        if (multiplier.size() == 2) { orbit.multiplierReal = multiplier[0].number(); orbit.multiplierImag = multiplier[1].number(); }
        orbit.exponent = item.at("exponent").number(0.0);
        orbit.meanAngle = item.at("mean_angle").number(0.0);
        orbit.angleSpan = item.at("angle_span").number(0.0);
        orbit.winding = item.at("winding").number(0.0);
        orbit.mirrorDistance = item.at("mirror_distance").number(-1.0);
        orbit.error = item.at("error").string();
        if (const auto& radices = item.at("radices"); !radices.isNull()) {
            orbit.hasRadices = true;
            for (const auto& value : radices.array()) orbit.radices.push_back(static_cast<std::size_t>(value.number()));
        }
        orbit.start = static_cast<long>(item.at("start").number(-1.0));
        if (orbit.bands == 0 || orbit.centroids.size() != orbit.bands * labels.dimension) orbit.bands = 0;
        labels.orbits.push_back(std::move(orbit));
    }
    return labels;
}

OrbitClass classifyOrbit(const SweepOrbitLabel& label) {
    OrbitClass result;
    if (label.resonance.empty()) return result;
    // Thresholds: a net quarter turn per twenty periods is rotation; a periodic orbit's time-averaged
    // angle is exact to the integration error (1e-4 rad separates it); a chaotic orbit counts as
    // asymmetric when its mirror image lies three typical sample spacings away (OrbitLabels.hpp).
    const bool periodic = label.resonance == "floquet";
    const int sign = label.meanAngle >= 0 ? 1 : -1;
    const bool asymmetric = periodic ? std::abs(label.meanAngle) > 1e-4 : label.mirrorDistance > 3.0;
    if (std::abs(label.winding) >= 0.0125) { result.family = 1; result.parity = label.winding > 0 ? 1 : -1; }
    else if (label.angleSpan >= 2 * kPi) { result.family = 2; result.parity = asymmetric ? sign : 0; }
    else { result.family = 0; result.parity = asymmetric ? sign : 0; }
    return result;
}

}  // namespace dynsyslab::core
