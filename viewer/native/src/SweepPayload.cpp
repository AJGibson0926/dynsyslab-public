// Live bifurcation diagram of a parameter sweep (dynsyslab.sweep-status/v1, SweepPayload.hpp): the
// section samples of the sweep's orbits, value against the first axis, one page per value of a second
// axis. The orbits come from the point store (core/SweepPointIndex.hpp), so samples another sweep
// computed and this one reused are drawn too, and samples of other sweeps that share a chunk are not.
// The Viewer arranges the numbers the sweeps computed; it computes nothing new.
#include "SweepPayload.hpp"
#include "Sweep3D.hpp"

#include "SweepActivity.hpp"
#include "SweepDisplayData.hpp"
#include "SweepOverviewCache.hpp"
#include "SweepColouring.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/SectionSampling.hpp>
#include <dynsyslab/core/SweepPointIndex.hpp>
#include <dynsyslab/core/SweepPack.hpp>
#include <dynsyslab/core/SweepResults.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <variant>
#include <cstdlib>
#include <cstdio>
#include <initializer_list>
#include <limits>
#include <future>
#include <iomanip>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <unordered_map>
#include <utility>

namespace dsl {
namespace {
namespace json = dynsyslab::core::json;
namespace fs = std::filesystem;
std::string number(double value, int digits = 4) {
    std::ostringstream out; out << std::setprecision(digits) << value; return out.str();
}

std::string duration(double seconds) {
    if (!(seconds >= 0.0)) return "-";
    const auto total = static_cast<long long>(std::llround(seconds));
    std::ostringstream out;
    if (total >= 3600) out << total / 3600 << " h " << (total % 3600) / 60 << " min";
    else if (total >= 60) out << total / 60 << " min " << total % 60 << " s";
    else out << total << " s";
    return out.str();
}

// Orbits to draw: chunk archive (absolute) -> orbit row -> group (start index or sweep number).
using Selection = std::map<std::wstring, std::map<std::size_t, std::size_t>>;

// A single long run indexed as a one-point orbit (sweep index-archives): coordinate and samples kept.

struct Selected {
    Selection orbits;
    std::map<std::wstring, SweepRunArchive> runs;   // which of `orbits` are solution archives
    std::vector<std::string> groups;  // labels of the union view's groups (sweeps), in order
    bool fromIndex = false;
};

// Numbers rounded to 12 significant digits, as the point store's keys round them (SweepKeys.cpp).
json::Value rounded(const json::Value& value) {
    if (const auto* number = std::get_if<double>(&value.storage())) {
        char text[40];
        std::snprintf(text, sizeof(text), "%.12g", *number);
        const double result = std::strtod(text, nullptr);
        return json::Value(result == 0.0 ? 0.0 : result);
    }
    if (const auto* array = std::get_if<json::Value::Array>(&value.storage())) {
        json::Value::Array result;
        for (const auto& item : *array) result.push_back(rounded(item));
        return json::Value(std::move(result));
    }
    if (const auto* object = std::get_if<json::Value::Object>(&value.storage())) {
        json::Value::Object result;
        for (const auto& [key, item] : *object) result[key] = rounded(item);
        return json::Value(std::move(result));
    }
    return value;
}

// A settings group's problem: the system with its swept values removed (older store entries kept the
// plan's base value there), the axes (path and scale: the plotted coordinate's meaning) and the
// section. Starts, time window, retained cycles, transient, solver and block size do not separate
// sweeps: they are one diagram.
std::string problemOf(const std::string& descriptionJson) {
    const auto description = json::parse(descriptionJson);
    json::Value holder(json::Value::Object{{"system", description.at("system")}});
    for (const auto& axis : description.at("axes").array()) {
        const auto path = axis.array().empty() ? std::string() : axis.array().front().string();
        if (path.empty()) continue;
        try { json::setPath(holder, path, json::Value{}); } catch (const std::exception&) {}
    }
    json::Value::Object section;
    for (const auto& [name, value] : description.at("section").object())
        if (name != "cycles_per_block" && name != "transient" && name != "segments") section[name] = value;
    return json::dump(rounded(json::Value(json::Value::Object{{"system", holder.at("system")},
        {"axes", description.at("axes")}, {"section", json::Value(std::move(section))}})));
}

// The label a sweep's status file gives it, else its id. An indexed sweep from another archive root
// is found beside its chunks (<root>/sweeps/<id>/chunks/...).
std::string sweepName(const fs::path& root, const std::string& id, const std::string& chunkPath) {
    std::vector<fs::path> candidates{dynsyslab::core::sweepStatusPath(root, id)};
    const auto folder = (root / fs::u8path(chunkPath)).lexically_normal().parent_path().parent_path();
    if (folder.filename() == fs::u8path(id)) candidates.push_back(folder / L"status.json");
    for (const auto& status : candidates)
        try {
            const auto label = json::load(status.wstring()).at("label").string();
            if (!label.empty()) return label;
        } catch (const std::exception&) {}
    return id;
}

// Every orbit of every settings group with the shown sweep's problem, grouped by the sweep that
// computed it, sweeps in the order they first published (so a colour stays with its sweep).
void selectProblem(dynsyslab::core::SweepPointIndex& index, const fs::path& root, const std::string& key,
                   Selected& result) {
    const auto groups = index.settingsGroups();
    std::string problem;
    for (const auto& group : groups) if (group.settingsKey == key) problem = problemOf(group.descriptionJson);
    if (problem.empty()) return;
    std::vector<dynsyslab::core::SweepDisplayReference> orbits;
    for (const auto& group : groups)
        if (group.settingsKey == key || problemOf(group.descriptionJson) == problem)
            for (auto& orbit : index.displayReferences(group.settingsKey)) orbits.push_back(std::move(orbit));
    // Long runs (sweep index-archives) count only while they are members of their label: indexing a
    // label again with fewer archives (a narrower glob) removes the others from the drawing.
    std::map<std::string, std::set<std::string>> runMembers;
    for (const auto& orbit : orbits)
        if (!orbit.runOrbitKey.empty() && !runMembers.count(orbit.sweepId)) {
            auto& keys = runMembers[orbit.sweepId];
            for (const auto& [member, record] : index.members(orbit.sweepId)) keys.insert(member.orbitKey);
        }
    orbits.erase(std::remove_if(orbits.begin(), orbits.end(), [&](const auto& orbit) {
        if (orbit.runOrbitKey.empty()) return false;
        const auto& keys = runMembers[orbit.sweepId];
        return !keys.empty() && !keys.count(orbit.runOrbitKey);
    }), orbits.end());
    std::map<std::string, std::string> first, chunkOf;
    for (const auto& orbit : orbits) {
        auto& when = first[orbit.sweepId];
        const auto& stamp = orbit.createdUtc;
        std::string legacy;
        if (stamp.size() == 16 && stamp[8] == 'T' && stamp.back() == 'Z') {
            legacy = stamp.substr(0, 4) + '-' + stamp.substr(4, 2) + '-' + stamp.substr(6, 2)
                + 'T' + stamp.substr(9, 2) + ':' + stamp.substr(11, 2) + ':' + stamp.substr(13, 3);
        }
        const auto& orderedStamp = legacy.empty() ? stamp : legacy;
        if (when.empty() || orderedStamp < when) when = orderedStamp;
        chunkOf.emplace(orbit.sweepId, orbit.chunkPath);
    }
    std::vector<std::pair<std::string, std::string>> order;
    for (const auto& [id, when] : first) order.emplace_back(when, id);
    std::sort(order.begin(), order.end());
    std::map<std::string, std::size_t> number;
    for (const auto& [when, id] : order) { number[id] = result.groups.size(); result.groups.push_back(sweepName(root, id, chunkOf[id])); }
    std::unordered_map<std::string, Selection::iterator> chunks;
    for (const auto& orbit : orbits) {
        // Many orbits share a chunk. Resolve its absolute path and find the
        // display entry once, then add row numbers directly.
        const auto [cached, inserted] = chunks.try_emplace(orbit.chunkPath);
        if (inserted) {
            auto file = (root / fs::u8path(orbit.chunkPath)).lexically_normal().wstring();
            cached->second = result.orbits.try_emplace(std::move(file)).first;
        }
        auto& [file, rows] = *cached->second;
        rows[orbit.orbitRow] = number[orbit.sweepId];
        if (!orbit.runOrbitKey.empty()) result.runs[file] = {orbit.coordinate, orbit.sampleCount};
    }
}

Selected selectOrbits(const json::Value& status, const std::string& view, std::vector<std::string>& warnings) {
    Selected result;
    const fs::path root = fs::u8path(status.at("archive_root").string());
    const auto database = root / L"job_manager" / L"state.sqlite";
    if (root.empty() || !fs::exists(database)) return result;
    try {
        dynsyslab::core::SweepPointIndex index(database);
        if (view == "sweep_composite") {
            auto key = status.at("sweep").at("settings_key").string();
            if (key.empty())   // a sweep indexed after it ran (sweep index): its members name the group
                for (const auto& [member, record] : index.members(status.at("sweep_id").string()))
                    if (record) { key = record->settingsKey; break; }
            if (!key.empty()) selectProblem(index, root, key, result);
        } else if (view == "sweep_union") {
            const auto key = status.at("sweep").at("settings_key").string();
            if (key.empty()) return result;
            std::map<std::string, std::size_t> sweeps;
            for (const auto& orbit : index.bySettings(key)) {
                const auto found = sweeps.emplace(orbit.sweepId, sweeps.size()).first;
                if (found->second == result.groups.size()) result.groups.push_back(orbit.sweepId);
                result.orbits[(root / fs::u8path(orbit.chunkPath)).lexically_normal().wstring()][orbit.orbitRow] = found->second;
            }
        } else {
            for (const auto& [member, record] : index.members(status.at("sweep_id").string()))
                if (record)
                    result.orbits[(root / fs::u8path(record->chunkPath)).lexically_normal().wstring()][record->orbitRow]
                        = member.startIndex;
        }
        result.fromIndex = !result.orbits.empty();
    } catch (const std::exception& error) {
        warnings.push_back(std::string("point store unreadable: ") + error.what());
    }
    return result;
}

}  // namespace

const std::vector<std::string>& sweepPalette() {
    // Fixed categorical order (start 0, 1, ...), the published explorer's: blue, orange, aqua,
    // yellow, magenta, green, violet, red, then repeated.
    static const std::vector<std::string> palette{"#257de0", "#f47230", "#00a888", "#f2a600",
                                                  "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"};
    return palette;
}

std::string sweepColor(std::size_t index) {
    const auto& palette = sweepPalette();
    const auto& base = palette[index % palette.size()];
    const std::size_t round = index / palette.size();
    if (round == 0) return base;
    // Further rounds: the same hues darker, lighter, darker still, ... so every series has its own colour.
    static const double mix[]{-0.40, 0.45, -0.62, 0.68, -0.20, 0.25};
    const double amount = mix[(round - 1) % (sizeof(mix) / sizeof(mix[0]))];
    std::string out = "#";
    for (int channel = 0; channel < 3; ++channel) {
        const double value = std::stoi(base.substr(1 + 2 * channel, 2), nullptr, 16);
        const double mixed = amount < 0 ? value * (1.0 + amount) : value + (255.0 - value) * amount;
        char hex[3];
        std::snprintf(hex, sizeof(hex), "%02x", static_cast<int>(std::lround(std::clamp(mixed, 0.0, 255.0))));
        out += hex;
    }
    return out;
}

static std::vector<double> curveNumbers(const json::Value& values) {
    std::vector<double> out;
    out.reserve(values.array().size());
    const auto missing = std::numeric_limits<double>::quiet_NaN();
    for (const auto& value : values.array()) out.push_back(value.number(missing));
    return out;
}

static void appendSweepCurves(Figure::SweepCurves& result, const json::Value& data, bool q) {
    const auto sharedX = curveNumbers(data.at("x"));
    std::size_t fileSeries = 0;
    std::size_t acceptedPoints = 0;
    for (const auto& series : data.at("curves").array()) {
        if (fileSeries == 160) break;
        auto x = series.at("x").isNull() ? sharedX : curveNumbers(series.at("x"));
        if (x.size() < 2 || x.size() > 8192 || acceptedPoints + x.size() > 120000) continue;
        auto y = curveNumbers(series.at("y"));
        if (y.size() != x.size()) continue;
        double period = series.at("period").number();
        if (!q && !period) {
            const auto label = series.at("label").string();
            unsigned legacyPeriod = 0;
            if (std::sscanf(label.c_str(), "P%u", &legacyPeriod) == 1) period = legacyPeriod;
        }
        if (!q && (!(period >= 1 && period <= 32) || period != std::floor(period))) continue;
        acceptedPoints += x.size();
        ++fileSeries;
        result.series.push_back({std::move(x), std::move(y), curveNumbers(series.at("spectral_radius")),
            q ? 0 : static_cast<std::size_t>(period)});
    }
}

static std::shared_ptr<const Figure::SweepCurves> loadSweepCurves(const fs::path& folder,
                                                                const json::Value& sweep) {
    auto result = std::make_shared<Figure::SweepCurves>();
    result->label = "Computed curves";
    for (const auto* filename : {L"sweep-curves.json", L"sweep-q-curves.json"}) {
        const auto path = folder / filename;
        try {
            std::error_code error;
            if (fs::file_size(path, error) > 16000000 || error) continue;
            const auto data = json::load(path.wstring());
            if (data.at("schema").string() != "dynsyslab.sweep-curves/v1"
                || data.at("settings_key").string() != sweep.at("settings_key").string()) continue;
            const auto kind = data.at("kind").string();
            const bool q = kind == "q_curves";
            if (std::wstring_view(filename) == L"sweep-q-curves.json" && !q) continue;
            const auto& axes = sweep.at("axes").array();
            if (axes.size() != 1 || (!q && kind != "periodic_curves" && kind != "map_p_curves")) continue;
            if (kind == "periodic_curves" && (axes[0].at("path").string() != "system.driver.amplitude"
                || data.at("amplitude_scale").number(1.0) != axes[0].at("scale").number(1.0)
                || data.at("wrap_period").number() != sweep.at("wrap_period").number()
                || data.at("value_component").number() != sweep.at("value_component").number()
                || sweep.at("sampling").string("stroboscopic") != "stroboscopic")) continue;
            appendSweepCurves(*result, data, q);
        } catch (const std::exception&) { continue; }
    }
    return result->series.empty() ? nullptr : result;
}

Payload buildMapShadowPayload(const json::Value& document, const std::string& source) {
    const auto& p = document.at("p_curves");
    const auto& q = document.at("q_curves");
    auto curves = std::make_shared<Figure::SweepCurves>();
    curves->label = "Map shadow curves";
    appendSweepCurves(*curves, p, false);
    appendSweepCurves(*curves, q, true);
    const auto parameters = curveNumbers(q.at("x"));
    const auto& samples = document.at("samples").array();
    if (curves->series.empty() || samples.size() != parameters.size() || samples.empty() || samples.size() > 8192)
        throw std::invalid_argument("Invalid map shadow-curve document");
    Trace scatter;
    scatter.color = "#72869b";
    scatter.opacity = 0.55;
    for (std::size_t i = 0; i < samples.size(); ++i) {
        const auto column = curveNumbers(samples[i]);
        if (column.size() > 512) throw std::invalid_argument("Too many map samples at one parameter");
        for (double y : column) if (std::isfinite(parameters[i]) && std::isfinite(y)) {
            scatter.x.push_back(parameters[i]);
            scatter.y.push_back(y);
        }
    }
    const auto family = document.at("family").at("name").string();
    const auto title = family == "myrberg" ? "Myrberg map"
        : family == "negative_sine" ? "Negative sine map" : "Logistic map";
    Payload payload{source, "map_shadow_curves", title, 1};
    Figure figure{"sweep_bifurcation", title, family == "logistic" ? "Parameter r" : "Parameter c", "State x", false};
    figure.traces.push_back(std::move(scatter));
    figure.sweepCurves = std::move(curves);
    figure.showSweepCurves = true;
    payload.figures.push_back(std::move(figure));
    return payload;
}

bool isSweepStatus(const json::Value& document) {
    return document.at("schema").string() == dynsyslab::core::kSweepStatusSchema;
}

Payload buildSweepPayload(const json::Value& status, const std::string& source, const std::string& requestedView, bool statusOnly, const std::function<void(Payload)>& publish) {
    const auto started = std::chrono::steady_clock::now();
    const auto timePhase = [&](const char* name) {
        if (std::getenv("DYNSYSLAB_SWEEP_PROFILE")) std::fprintf(stderr, "Sweep %s at %.0f ms\n", name,
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count());
    };
    // "<view>[:<mode>][+clock][+log]" picks the first colour mode and toggles (exports, `render --view`).
    const auto colon = requestedView.find(':');
    const std::string requested = requestedView.substr(0, colon);
    const std::string options = colon == std::string::npos ? std::string() : requestedView.substr(colon + 1);
    const std::string view = requested == "sweep_bifurcation_mono" || requested == "sweep_union"
        || requested == "sweep_composite" ? requested : "sweep_bifurcation";
    const auto folder = fs::u8path(source).parent_path();
    const auto& sweep = status.at("sweep");
    const auto& axes = sweep.at("axes").array();
    const std::string xLabel = axes.empty() ? "parameter" : axes[0].at("label").string("parameter");
    const std::string yLabel = sweep.at("value_label").string("value");
    const std::string sampling = sweep.at("sampling").string("stroboscopic");
    const auto component = static_cast<std::size_t>(sweep.at("value_component").number(0.0));
    const double wrap = sweep.at("wrap_period").number(0.0);
    const auto curves = loadSweepCurves(folder, sweep);
    Payload payload{source, view, status.at("label").string("sweep"), 1};

    auto selected = statusOnly ? Selected{} : selectOrbits(status, view, payload.warnings);
    if (!statusOnly && !selected.fromIndex) {  // a sweep before the point store: every row of its listed chunks
        for (const auto& result : status.at("results").array())
            selected.orbits[(folder / fs::u8path(result.string())).lexically_normal().wstring()];
    }
    if (!statusOnly) timePhase("orbit selection");
    // The orbits to draw, each with its archive, then their colours in every mode (SweepColouring.hpp).
    const fs::path root = fs::u8path(status.at("archive_root").string());
    struct Shown { std::size_t source{}, row{}, group{}, first{}; };
    std::vector<SweepSampleSource> sources;
    std::vector<Shown> shown;
    std::vector<SweepOrbitRef> refs;
    struct Metadata { SweepChunkPtr record; std::optional<SweepRunArchive> run; std::string error, packedSha256; };
    std::vector<std::wstring> files;
    for (const auto& [file, rows] : selected.orbits) files.push_back(file);
    std::vector<Metadata> metadata(files.size());
    std::map<std::wstring, std::pair<SweepChunkPtr, std::string>> packed;
    if (files.size() >= 16) for (auto& [path, record, sha256] : dynsyslab::core::readPackedSweepMetadata(fs::u8path(source)))
        packed.emplace(path.wstring(), std::make_pair(
            std::make_shared<const dynsyslab::core::SweepChunkRecord>(std::move(record)), std::move(sha256)));
    const auto readMetadata = [&](std::size_t i) {
        auto& result = metadata[i];
        const auto run = selected.runs.find(files[i]);
        if (run != selected.runs.end()) result.run = run->second;
        if (!result.run) if (const auto found = std::as_const(packed).find(files[i]); found != packed.end()) {
            result.record = found->second.first;
            result.packedSha256 = found->second.second;
            return;
        }
        try { result.record = sweepChunkMetadata(fs::path(files[i]), result.run); }
        catch (const std::exception& error) { result.error = error.what(); }
    };
    if (files.size() < 16) {
        for (std::size_t i = 0; i < files.size(); ++i) readMetadata(i);
    } else {
        std::array<std::future<void>, 4> workers;
        for (std::size_t worker = 0; worker < workers.size(); ++worker)
            workers[worker] = std::async(std::launch::async, [&, worker] {
                for (auto i = worker; i < files.size(); i += workers.size()) readMetadata(i);
            });
        for (auto& worker : workers) worker.get();
    }
    std::size_t i = 0;
    for (const auto& [file, rows] : selected.orbits) {
        const auto& [record, runArchive, error, packedSha256] = metadata[i++];
        if (!record) { payload.warnings.push_back("unreadable chunk: " + error); continue; }
        sources.push_back({fs::path(file), runArchive, record, {}, packedSha256});
        std::string key;
        if (!root.empty()) {
            key = fs::path(file).lexically_relative(root).generic_u8string();
            if (runArchive) key += "|" + std::to_string(runArchive->samples);
        }
        const std::size_t width = std::max<std::size_t>(1, record->axisCount);
        std::size_t first = 0;
        for (std::size_t row = 0; row < record->orbitCount(); ++row) {
            const std::size_t count = static_cast<std::size_t>(record->sampleCounts[row]);
            std::size_t group = row < record->orbitStarts.size() ? static_cast<std::size_t>(record->orbitStarts[row]) : 0;
            const auto found = rows.find(row);
            if (selected.fromIndex && found == rows.end()) { first += count; continue; }
            if (selected.fromIndex) group = found->second;
            if (view == "sweep_bifurcation_mono") group = 0;
            shown.push_back({sources.size() - 1, row, group, first});
            refs.push_back({key, row, !runArchive
                ? record->sweepId + "#" + std::to_string(static_cast<long long>(record->orbitStarts[row])) : std::string(),
                record->orbitCoordinates[row * width]});
            first += count;
        }
    }
    if (!statusOnly) timePhase("archive metadata");
    std::vector<Figure::SweepMode> modes(1);
    const auto colours = colourSweepOrbits(root, refs, modes);
    std::size_t groups = 1;
    for (std::size_t o = 0; o < shown.size(); ++o) {
        const auto& item = shown[o]; const auto& colour = colours[o];
        SweepOrbitStyle style;
        style.category = {static_cast<std::uint16_t>(std::min<std::size_t>(item.group, 65535)),
            sweepAddressCategory(colour, 0), colour.labelled ? colour.band : std::uint16_t{0},
            colour.labelled ? colour.resonance : std::uint16_t{0}, colour.labelled ? colour.attractor : std::uint16_t{0}};
        style.addressBase = colour.addressBase; style.bands = colour.bands; style.shift = colour.shift;
        sources[item.source].rows.push_back({item.row, item.group, item.first, style});
        groups = std::max(groups, item.group + 1);
    }
    if (!statusOnly) timePhase("colour labels");
    const auto& points = status.at("points");
    const std::string state = status.at("state").string("unknown");
    // Progress rides in the title, so no box covers the data.
    const std::string progress = state + " " + number(points.at("done").number(0.0), 10) + "/"
        + number(points.at("total").number(0.0), 10)
        + (state == "completed" ? std::string{} : ", ETA " + duration(status.at("eta_seconds").number(-1.0)));
    std::string title = (sampling == "poincare" ? "Poincare section" : "Stroboscopic samples")
        + std::string(" vs ") + xLabel;
    if (view == "sweep_union") title = "All known orbits, " + title;
    if (view == "sweep_composite") title = "All sweeps of this problem, " + title;
    const auto clock = readSweepClock(root);
    std::size_t firstMode = kModeSweep;
    for (const auto& [name, index] : std::initializer_list<std::pair<const char*, std::size_t>>{{"address", kModeAddress},
             {"bands", kModeBands}, {"resonance", kModeResonance}, {"attractor", kModeAttractor}})
        if (options.rfind(name, 0) == 0) firstMode = index;
    // The overview is a Viewer-local display product, separate from the scientific archive.
    const std::string overviewKey = root.empty() || axes.size() != 1 ? std::string{}
        : fs::u8path(source).lexically_normal().generic_u8string() + '|' + view;
    const bool groupActivity = view == "sweep_composite" || view == "sweep_union";
    SweepSheetCatalog activitySheets;
    if (!statusOnly && groupActivity) {
        try { activitySheets = readSweepSheetCatalog(root, status); }
        catch (const std::exception&) {}
    }
    const auto assemble = [&](Payload& target, SweepDisplayPages pages, bool loading) {
        std::uint64_t samples = 0;
        for (const auto& entry : pages) samples += entry.second.data->count;
        if (pages.empty()) pages[0.0];  // an empty plot with the axes and progress while nothing is published
        const bool legend = groups > 1 || view == "sweep_composite";
        int page = 0;
        for (auto& [value, display] : pages) {
            auto& traces = display.traces;
            Figure figure{"sweep_bifurcation", title, xLabel, yLabel, false};
            display.data->indexing = loading;
            if (pages.size() == 1) display.data->overviewKey = overviewKey;
            if (statusOnly && !overviewKey.empty()) {
                display.data->startupOverview = readSweepOverview(overviewKey, display.data->bounds);
                if (display.data->startupOverview) display.data->count = display.data->startupOverview->visible;
            }
            figure.sweepData = display.data;
            figure.sweepWrapPeriod = wrap;
            figure.sweepCurves = curves;
            figure.showSweepCurves = options.find("+curves") != std::string::npos;
            figure.legendPlacement = legend ? "bottom" : "none";
            figure.automaticInset = false;
            if (pages.size() > 1) {
                const std::string second = axes.size() > 1 ? axes[1].at("label").string("axis 2") : "axis 2";
                target.pageLabels.push_back(second + " = " + number(value, 6));
                figure.dashboardPage = page;
                figure.title += ", " + second + " = " + number(value, 6);
            }
            if (loading) figure.title += " (updating samples)";
            if (view != "sweep_union") figure.title += " (" + progress + ")";
            figure.sweepModes = modes;
            figure.sweepMode = firstMode;
            figure.sweepClock = clock.marks;
            figure.sweepAccumulation = clock.accumulation;
            figure.sweepStripes = options.find("+clock") != std::string::npos && !clock.marks.empty();
            figure.sweepLogAxis = options.find("+log") != std::string::npos && clock.accumulation.has_value();
            figure.sweepRunsOpen = options.find("+runs") != std::string::npos;
            if (axes.size() == 1 || (axes.size() == 2 && samples > 0)) {
                figure.sweepRefinementSource = status.at("sweep_id").string();
                if (axes.size() == 2) figure.sweepRefinementSlice = value;
            }
            if (!root.empty() && !axes.empty() && !sweep.at("settings_key").string().empty())
                figure.sweepVolumeSource = std::make_shared<SweepVolumeSource>(SweepVolumeSource{
                    root, sweep.at("settings_key").string(), axes[0].at("path").string(),
                    axes[0].at("scale").number(1.0), figure.sweepRefinementSlice, wrap, component});
            auto& provenance = figure.sweepModes[kModeSweep];
            provenance.name = "Sweep";
            if (traces.empty()) traces[0];
            for (auto& [group, trace] : traces) {
                trace.label = !legend ? (sampling == "poincare" ? "section crossings" : "stroboscopic samples")
                    : view == "sweep_composite" ? (group < selected.groups.size() ? selected.groups[group] : "sweep " + std::to_string(group))
                    : view == "sweep_union" ? "sweep " + (group < selected.groups.size() ? selected.groups[group] : std::to_string(group))
                    : "start " + std::to_string(group);
                trace.marker = true;
                trace.lineStyle = "none";  // a scatter: samples are never joined
                trace.color = sweepColor(group);
                if (provenance.labels.size() <= group) { provenance.labels.resize(group + 1); provenance.colors.resize(group + 1, "#b8b8b8"); }
                provenance.labels[group] = trace.label;
                provenance.colors[group] = trace.color;
                trace.opacity = 0.7;
                figure.traces.push_back(std::move(trace));
            }
            for (std::size_t g = 0; g < provenance.labels.size(); ++g) if (!provenance.labels[g].empty()) provenance.legend.push_back(g);
            // The compact key names up to six sources.
            for (std::size_t k = 0; k < provenance.legend.size() && k < 6; ++k) {
                auto name = provenance.labels[provenance.legend[k]];
                if (name.size() > 28) name = name.substr(0, 26) + "..";
                provenance.key.push_back({{provenance.colors[provenance.legend[k]]}, name});
            }
            if (provenance.legend.size() > 6)
                provenance.key.push_back({{}, "+" + std::to_string(provenance.legend.size() - 6) + " more"});
            if (statusOnly) addSweepActivitySnapshot(figure, status, root);
            else addSweepActivity(figure, status, root, groupActivity, {}, &activitySheets);
            target.figures.push_back(std::move(figure));
            ++page;
        }
        if (!samples && !loading) target.warnings.push_back("no orbit of this sweep is published yet");
    };
    // The cached overview covers the full domain while index metadata is opened.
    // Wrapped sections open exact spatial indexes on demand, so refreshing the
    // fitted frame can stream the packed values without building every index.
    SweepView cachedBounds;
    const auto cachedOverview = !statusOnly && !overviewKey.empty() ? readSweepOverview(overviewKey, cachedBounds) : nullptr;
    std::shared_ptr<SweepRaster> fit;
    SweepView fitBounds;
    auto pages = buildSweepDisplay(sources, component, wrap, payload.warnings, {});
    if (!statusOnly) timePhase("exact indexes");
    const auto* indexed = pages.size() == 1 ? pages.begin()->second.data.get() : nullptr;
    if (publish && indexed && !overviewKey.empty() && wrap > 0 && options.find("+log") == std::string::npos) {
        // A label backfill can change the colors while the sample count stays the
        // same. Reuse the fitted tiles for that case as well as newly published points.
        const bool fitMissing = !cachedOverview && indexed->count >= 100000;
        const bool fitStale = cachedOverview && (cachedOverview->visible != indexed->count
            || cachedOverview->sourceRevision != indexed->revision);
        if (fitMissing || (indexed->count > 5000000 && fitStale)) {
            try {
                std::array<std::vector<std::uint32_t>, 5> palettes;
                for (std::size_t g = 0; g < groups; ++g)
                    palettes[0].push_back(static_cast<std::uint32_t>(std::stoul(sweepColor(g).substr(1), nullptr, 16)));
                for (std::size_t m = 1; m < modes.size() && m < palettes.size(); ++m)
                    for (const auto& color : modes[m].colors)
                        palettes[m].push_back(static_cast<std::uint32_t>(std::stoul(color.substr(1), nullptr, 16)));
                const auto publishFit = [&](const auto& image) {
                    SweepDisplayPages ready;
                    auto& display = ready[0];
                    display.data->startupOverview = image;
                    display.data->bounds = fitBounds;
                    display.data->count = image->visible;
                    for (const auto& input : sources) for (const auto& row : input.rows) display.traces[row.group];
                    auto frame = payload;
                    assemble(frame, std::move(ready), true);
                    publish(std::move(frame));
                };
                fit = buildWrappedSweepFit(sources, component, wrap, palettes, overviewKey, fitBounds,
                    cachedOverview ? &cachedBounds : nullptr, [&](auto early) {
                        timePhase("current point coverage");
                        publishFit(early);
                    });
                if (fit) {
                    timePhase("current fit");
                    publishFit(fit);
                    writeSweepOverview(overviewKey, fitBounds, *fit);
                }
            } catch (const std::exception&) {
                // The exact path handles older formats and reports unreadable chunks.
            }
        }
    }
    if (pages.size() == 1) {
        auto& data = *pages.begin()->second.data;
        if (fit) {
            const auto bounds = data.bounds;
            const auto fittedView = fit->request.projection.view;
            if (data.count == fit->visible && fittedView.x0 <= bounds.x0 && bounds.x1 <= fittedView.x1
                && fittedView.y0 <= bounds.y0 && bounds.y1 <= fittedView.y1) {
                // The ready fit includes every published sample at display resolution.
                // Opening the exact trees enables deep zoom without a second fit.
                auto fitted = std::make_shared<SweepRaster>(*fit);
                fitted->sourceRevision = data.revision;
                data.bounds = fitBounds;
                data.startupOverview = fitted;
                writeSweepOverview(overviewKey, fitBounds, *fitted);
            }
        } else if (cachedOverview && cachedOverview->sourceRevision == data.revision) {
            data.bounds = cachedBounds;
            data.startupOverview = cachedOverview;
        }
    }
    assemble(payload, std::move(pages), statusOnly);
    return payload;
}

std::optional<double> sweepUpdateCounter(const fs::path& statusFile) {
    try { return json::load(statusFile.wstring()).at("update_counter").number(-1.0); }
    catch (const std::exception&) { return std::nullopt; }
}

std::optional<double> sweepGroupCounter(const fs::path& statusFile, const SweepSheetCatalog* sheet) {
    try {
        const auto status = json::load(statusFile.wstring());
        auto root = fs::u8path(status.at("archive_root").string());
        if (root.empty() || !fs::is_directory(root / L"sweeps")) root = statusFile.parent_path().parent_path().parent_path();
        double total = 0.0;
        std::error_code error;
        if (sheet && !sheet->currentSweepIds.empty()) {
            for (const auto& id : sheet->currentSweepIds)
                if (const auto counter = sweepUpdateCounter(dynsyslab::core::sweepStatusPath(root, id)))
                    total += std::max(0.0, *counter);
        } else {
            for (const auto& entry : fs::directory_iterator(root / L"sweeps", error))
                if (const auto counter = sweepUpdateCounter(entry.path() / L"status.json"))
                    total += std::max(0.0, *counter);
        }
        // A completed label backfill can change colours even when no samples were
        // published. Batch sidecar arrivals by their directory's modification time.
        const auto modified = fs::last_write_time(root / L"sweep_labels", error);
        if (!error) total += static_cast<double>(
            std::chrono::duration_cast<std::chrono::seconds>(modified.time_since_epoch()).count() / 30);
        return total;
    } catch (const std::exception&) { return std::nullopt; }
}

bool SweepRefresh::observe(const std::string& source, double counter) {
    const bool changed = source == source_ && counter != counter_;
    source_ = source; counter_ = counter;
    return changed;
}

}  // namespace dsl
