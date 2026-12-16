// Ergodic-average sidecars of sweep orbits and the root's fixed dictionary box (ErgodicPartition.hpp).
#include <dynsyslab/core/ErgodicPartition.hpp>

#include <dynsyslab/core/FileDigest.hpp>
#include <dynsyslab/core/Json.hpp>

#include <cmath>
#include <fstream>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
namespace fs = std::filesystem;

json::Value numbers(const std::vector<double>& values) {
    json::Value::Array result;
    for (const double value : values) result.emplace_back(std::isfinite(value) ? value : 0.0);
    return json::Value(std::move(result));
}

std::vector<double> readNumbers(const json::Value& value) {
    std::vector<double> result;
    for (const auto& item : value.array()) result.push_back(item.number());
    return result;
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

json::Value boxJson(const ErgodicBox& box) {
    return json::Value(json::Value::Object{{"lower", numbers(box.lower)}, {"upper", numbers(box.upper)}});
}

ErgodicBox readBox(const json::Value& value) { return {readNumbers(value.at("lower")), readNumbers(value.at("upper"))}; }
}  // namespace

fs::path sweepErgodicPath(const fs::path& archiveRoot, const std::string& key) {
    return archiveRoot / L"sweep_ergodic" / fs::u8path(sha256Text(key).substr(0, 24) + ".json");
}

fs::path sweepErgodicBoxPath(const fs::path& archiveRoot) { return archiveRoot / L"sweep_ergodic" / L"box.json"; }

void writeSweepErgodic(const fs::path& path, const SweepErgodic& sidecar) {
    if (fs::exists(path)) throw std::runtime_error(path.u8string() + " exists: ergodic averages are written once");
    json::Value::Array orbits;
    for (const auto& orbit : sidecar.orbits) {
        std::vector<double> re, im;
        for (const auto& a : orbit.averages.coefficients) { re.push_back(a.real()); im.push_back(a.imag()); }
        orbits.emplace_back(json::Value::Object{{"row", double(orbit.row)}, {"coordinate", orbit.coordinate},
            {"samples", double(orbit.averages.samples)}, {"error", orbit.averages.error}, {"re", numbers(re)}, {"im", numbers(im)}});
    }
    writeAtomically(path, json::Value(json::Value::Object{{"schema", kSweepErgodicSchema}, {"source", sidecar.source},
        {"box", boxJson(sidecar.box)}, {"max_wave", double(sidecar.maxWave)}, {"orbits", json::Value(std::move(orbits))}}));
}

std::optional<SweepErgodic> readSweepErgodic(const fs::path& path) {
    std::error_code error;
    if (!fs::exists(path, error)) return std::nullopt;
    const auto document = json::load(path.wstring());
    if (document.at("schema").string() != kSweepErgodicSchema) return std::nullopt;
    SweepErgodic sidecar;
    sidecar.source = document.at("source").string();
    sidecar.box = readBox(document.at("box"));
    sidecar.maxWave = std::size_t(document.at("max_wave").number(0.0));
    for (const auto& item : document.at("orbits").array()) {
        SweepErgodicOrbit orbit;
        orbit.row = std::size_t(item.at("row").number(0.0));
        orbit.coordinate = item.at("coordinate").number(0.0);
        orbit.averages.samples = std::size_t(item.at("samples").number(0.0));
        orbit.averages.error = item.at("error").number(2.0);
        const auto re = readNumbers(item.at("re")), im = readNumbers(item.at("im"));
        if (re.size() == im.size())
            for (std::size_t k = 0; k < re.size(); ++k) orbit.averages.coefficients.emplace_back(re[k], im[k]);
        sidecar.orbits.push_back(std::move(orbit));
    }
    return sidecar;
}

void writeErgodicBox(const fs::path& path, const ErgodicBox& box, std::size_t maxWave) {
    writeAtomically(path, json::Value(json::Value::Object{{"schema", "dynsyslab.sweep-ergodic-box/v1"},
        {"box", boxJson(box)}, {"max_wave", double(maxWave)}}));
}

std::optional<std::pair<ErgodicBox, std::size_t>> readErgodicBox(const fs::path& path) {
    std::error_code error;
    if (!fs::exists(path, error)) return std::nullopt;
    const auto document = json::load(path.wstring());
    if (document.at("schema").string() != "dynsyslab.sweep-ergodic-box/v1") return std::nullopt;
    return std::make_pair(readBox(document.at("box")), std::size_t(document.at("max_wave").number(0.0)));
}

}  // namespace dynsyslab::core
