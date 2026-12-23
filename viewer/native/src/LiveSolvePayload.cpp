#include "LiveSolvePayload.hpp"

#include "ArchiveSystem.hpp"
#include "DisplayCoordinates.hpp"
#include "ObservablePayload.hpp"
#include "SystemGraphics.hpp"
#include "dynsyslab_viewer/CurveSeparation.hpp"
#include "dynsyslab_viewer/MathText.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/DiscreteFourier.hpp>
#include <dynsyslab/core/System.hpp>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <numeric>
#include <set>
#include <stdexcept>

namespace dsl {
namespace {

constexpr std::size_t kOverlays = 96, kSystems = 4, kStates = 4;
constexpr const char* kColors[]{"#007180", "#653FAF", "#B34F18", "#2165C2", "#AA2E66", "#387323"};   // a cluster's on the Solver's boards

// Samples of one trajectory, a row (time, states) each: some of the whole, and all of the last few.
struct Table {
    std::size_t width = 0;
    std::vector<double> values;
    std::size_t rows() const { return width ? values.size() / (width + 1) : 0; }
    double at(std::size_t row, std::size_t column) const { return values[row * (width + 1) + column]; }
    std::vector<double> column(std::size_t which) const {
        std::vector<double> out(rows());
        for (std::size_t k = 0; k < out.size(); ++k) out[k] = at(k, which);
        return out;
    }
};
struct Trajectory { std::size_t run = 0, cluster = 0, index = 0; Table whole, end; };

std::optional<std::pair<Table, Table>> readPreview(const std::filesystem::path& path) {
    std::ifstream file(path, std::ios::binary | std::ios::ate);
    if (!file) return {};
    const auto count = static_cast<std::size_t>(file.tellg()) / sizeof(double);
    if (count < 3) return {};
    std::vector<double> data(count);
    file.seekg(0);
    file.read(reinterpret_cast<char*>(data.data()), static_cast<std::streamsize>(count * sizeof(double)));
    if (!file || !(data[0] >= 1) || !(data[1] >= 1 && data[1] <= 64)) return {};
    const auto rows = static_cast<std::size_t>(data[0]), width = static_cast<std::size_t>(data[1]), split = 2 + rows * (width + 1);
    if (split > count || (count - split) % (width + 1)) return {};
    const auto cut = data.begin() + static_cast<std::ptrdiff_t>(split);
    return std::pair{Table{width, {data.begin() + 2, cut}}, Table{width, {cut, data.end()}}};
}

std::size_t clusterOf(const json::Value& run, std::size_t trajectory) {
    std::size_t last = 0, cluster = 0;
    for (const auto& size : run.at("clusters").array()) {
        last += static_cast<std::size_t>(size.number());
        if (trajectory < last) return cluster;
        ++cluster;
    }
    return 0;
}

bool within(const LiveSolveNode& node, const json::Value& run, std::size_t r, std::size_t trajectory) {
    return (node.run == LiveSolveNode::all || node.run == r) && (node.run != LiveSolveNode::all || node.batch.empty() || run.at("batch").string() == node.batch)
        && (node.cluster == LiveSolveNode::all || node.cluster == clusterOf(run, trajectory))
        && (node.trajectory == LiveSolveNode::all || node.trajectory == trajectory);
}

std::vector<Trajectory> load(const json::Value& document, const std::filesystem::path& folder, const LiveSolveNode& node, bool& limited) {
    std::vector<std::pair<std::size_t, std::size_t>> wanted;
    const auto& runs = document.at("runs").array();
    for (std::size_t r = 0; r < runs.size(); ++r)
        for (const auto& k : runs[r].at("previews").array())
            if (const auto trajectory = static_cast<std::size_t>(k.number()); within(node, runs[r], r, trajectory)) wanted.emplace_back(r, trajectory);
    limited = wanted.size() > kOverlays;
    std::vector<Trajectory> out;
    const auto shown = std::min(wanted.size(), kOverlays);
    for (std::size_t k = 0; k < shown; ++k) {
        const auto [r, trajectory] = wanted[k * wanted.size() / shown];   // spread over all of them
        auto preview = readPreview(folder / ("trajectory-" + std::to_string(r) + "-" + std::to_string(trajectory) + ".f64"));
        if (preview && preview->first.width == runs[r].at("names").array().size())
            out.push_back({r, clusterOf(runs[r], trajectory), trajectory, std::move(preview->first), std::move(preview->second)});
    }
    return out;
}

// The states' symbols and the clock's, from the system's own labels.
struct Symbols { std::vector<std::string> states; std::string time; };
Symbols symbolsOf(const json::Value& run, bool sweeps) {
    const auto& names = run.at("names").array();
    const auto system = run.at("system").string();
    auto coordinates = run.at("coordinate_system").string();
    if (coordinates != "dimensional" && coordinates != "dimensionless") {
        coordinates = "dimensional";
        for (const auto& known : dynsyslab::core::availableSystems()) if (known.identifier == system) coordinates = known.preferredCoordinates;
    }
    const auto given = displayCoordinateTransform(json::Value(json::Value::Object{{"system", system}, {"coordinate_system", coordinates}}), names.size());
    Symbols out{{}, sweeps ? "\\mathrm{sweep}" : given.timeLabel};
    for (std::size_t k = 0; k < names.size(); ++k) {
        auto label = k < given.stateLabels.size() ? given.stateLabels[k] : std::string{};
        if (label.empty() || label.rfind("state ", 0) == 0) {
            label = names[k].string();
            std::replace(label.begin(), label.end(), '_', ' ');
            if (label.rfind("Field site ", 0) == 0) label = "u(x_{" + label.substr(11) + "})";
        }
        out.states.push_back(axisSymbol(label));
    }
    return out;
}

// The shade of trajectory `k` of `count` in its cluster's colour, or a colour of its own when only one cluster is shown.
std::string shade(std::size_t k, std::size_t count) {
    const double hue = 6 * (count < 2 ? 0.52 : 0.02 + 0.8 * double(k) / double(count - 1)), value = 0.72, low = 0.12;
    const int sector = static_cast<int>(hue);
    const double part = hue - sector, up = low + (value - low) * part, down = value - (value - low) * part;
    const double rgb[6][3]{{value, up, low}, {down, value, low}, {low, value, up}, {low, down, value}, {up, low, value}, {value, low, down}};
    char text[8];
    std::snprintf(text, sizeof text, "#%02x%02x%02x", int(255 * rgb[sector % 6][0]), int(255 * rgb[sector % 6][1]), int(255 * rgb[sector % 6][2]));
    return text;
}

Trace curve(std::string color, std::vector<double> x, std::vector<double> y) {
    Trace trace;
    trace.color = std::move(color);
    trace.x = std::move(x);
    trace.y = std::move(y);
    trace.marker = trace.x.size() == 1;
    trace.lineWidthPoints = 1.4;
    return trace;
}

// The amplitude of one state over the end of the run against the angular frequency, with a Hann window (F. J. Harris, Proc.
// IEEE 66:51-83, 1978) scaled so that a sine of amplitude A stands A high.
std::optional<std::pair<std::vector<double>, std::vector<double>>> amplitudes(const Table& end, std::size_t state) {
    const auto count = end.rows();
    if (count < 8) return {};
    const double delta = (end.at(count - 1, 0) - end.at(0, 0)) / double(count - 1);
    if (!(delta > 0) || !std::isfinite(delta)) return {};
    for (std::size_t k = 1; k < count; ++k) if (std::abs(end.at(k, 0) - end.at(0, 0) - double(k) * delta) > 1e-5 * delta * double(count)) return {};
    const auto samples = end.column(state + 1);
    if (!std::all_of(samples.begin(), samples.end(), [](double v) { return std::isfinite(v); })) return {};
    constexpr double turn = 6.283185307179586;
    const double mean = std::accumulate(samples.begin(), samples.end(), 0.0) / double(count);
    std::vector<std::complex<double>> signal;
    double weights = 0;
    for (std::size_t k = 0; k < count; ++k) {
        const double weight = 0.5 - 0.5 * std::cos(turn * double(k) / double(count - 1));
        weights += weight;
        signal.emplace_back(weight * (samples[k] - mean));
    }
    const auto transform = dynsyslab::core::discreteFourierTransform(signal);
    std::pair<std::vector<double>, std::vector<double>> out;
    for (std::size_t k = 1; k <= count / 2; ++k) {
        out.first.push_back(turn * double(k) / (double(count) * delta));
        out.second.push_back((count % 2 == 0 && k == count / 2 ? 1.0 : 2.0) * std::abs(transform[k]) / weights);
    }
    return out;
}

// The frequencies that carry the motion, from zero to a quarter past the last of them.
void focusFrequencies(Figure& figure) {
    double top = 0, last = 0, end = 0;
    for (const auto& t : figure.traces) for (const double y : t.y) top = std::max(top, y);
    for (const auto& t : figure.traces) for (std::size_t k = 0; k < t.x.size(); ++k) {
        end = std::max(end, t.x[k]);
        if (t.y[k] > 5e-3 * top) last = std::max(last, t.x[k]);
    }
    if (last > 0 && 1.25 * last < end) figure.focusX = {0.0, 1.25 * last};
}

void addSystem(Payload& payload, const std::vector<const Trajectory*>& group, const Symbols& symbols, const std::string& name, bool alone) {
    const auto width = group.front()->whole.width;
    std::set<std::size_t> clusters;
    for (const auto* t : group) clusters.insert(t->cluster);
    std::set<std::size_t> named;
    const auto paint = [&](std::size_t k) { return clusters.size() > 1 ? std::string(kColors[group[k]->cluster % std::size(kColors)]) : shade(k, group.size()); };
    const auto add = [&](Figure& figure, std::size_t k, std::vector<double> x, std::vector<double> y) {
        auto trace = curve(paint(k), std::move(x), std::move(y));
        if (group.size() > 8) { trace.lineWidthPoints = 1.0; trace.opacity = 0.7; }
        if (clusters.size() > 1 && named.insert(group[k]->cluster).second) trace.label = "Cluster " + std::to_string(group[k]->cluster + 1);
        figure.traces.push_back(std::move(trace));
    };
    const std::string prefix = alone ? "" : name + ": ";
    Figure phase{"phase", prefix + "Phase space", symbols.states[0], width > 1 ? symbols.states[1] : "\\mathrm{next}\;" + symbols.states[0], false};
    for (std::size_t k = 0; k < group.size(); ++k) {
        const auto& whole = group[k]->whole;
        auto x = whole.column(1);
        auto time = whole.column(0);
        if (width > 1) add(phase, k, std::move(x), whole.column(2));
        else if (x.size() > 1) { std::vector<double> next(x.begin() + 1, x.end()); x.pop_back(); time.pop_back(); add(phase, k, std::move(x), std::move(next)); }
        else continue;
        // Coloured by time, as an archived trajectory's phase plot is (TrajectoryPresentation.cpp), with a dot where it starts.
        auto& trace = phase.traces.back();
        trace.encoding = "time";
        trace.colorValues = std::move(time);
        trace.label.clear();
        if (!trace.x.empty() && !trace.y.empty()) phase.references.push_back({trace.x.front(), trace.y.front(), k == 0 ? "IC" : "", false});
    }
    if (!phase.traces.empty()) phase.colorLabel = symbols.time;
    phase.automaticInset = false;
    payload.figures.push_back(std::move(phase));
    if (group.size() == 1) {
        Figure time{"time", prefix + "Time domain", symbols.time, width == 1 ? symbols.states[0] : "", false};
        for (std::size_t s = 0; s < std::min(width, kStates); ++s) {
            auto trace = curve(kColors[s], group[0]->whole.column(0), group[0]->whole.column(s + 1));
            trace.label = symbols.states[s];
            time.traces.push_back(std::move(trace));
        }
        time.automaticInset = false;
        if (width == 2) (void)splitOrdinates(time);
        payload.figures.push_back(std::move(time));
    } else if (width == 2) {
        // One plot for any number of initial conditions: the first state on the left ordinate in solid lines, the second on the
        // right in dashed ones, each initial condition in its own colour.
        Figure time{"time", alone ? "" : name, symbols.time, symbols.states[0], false};
        for (std::size_t s = 0; s < 2; ++s)
            for (std::size_t k = 0; k < group.size(); ++k) {
                auto trace = curve(paint(k), group[k]->whole.column(0), group[k]->whole.column(s + 1));
                if (group.size() > 8) { trace.lineWidthPoints = 1.0; trace.opacity = 0.7; }
                if (s == 1) trace.lineStyle = "dash";
                time.traces.push_back(std::move(trace));
            }
        time.automaticInset = false;
        if (putOnRightOrdinate(time, group.size(), symbols.states[1])) time.legendPlacement = "none";
        payload.figures.push_back(std::move(time));
    } else for (std::size_t s = 0; s < std::min(width, kStates); ++s) {
        Figure time{"time", alone ? "" : name, symbols.time, symbols.states[s], false};
        for (std::size_t k = 0; k < group.size(); ++k) {
            auto trace = curve(paint(k), group[k]->whole.column(0), group[k]->whole.column(s + 1));
            if (group.size() > 8) { trace.lineWidthPoints = 1.0; trace.opacity = 0.7; }
            time.traces.push_back(std::move(trace));
        }
        time.automaticInset = false;
        payload.figures.push_back(std::move(time));
    }
    Figure frequency{"fourier", prefix + "Frequency domain", "\\omega", group.size() == 1 ? "A(\\omega)" : "A_{" + symbols.states[0] + "}(\\omega)", false};
    for (std::size_t k = 0; k < group.size(); ++k)
        for (std::size_t s = 0; s < (group.size() == 1 ? std::min(width, kStates) : 1); ++s)
            if (auto found = amplitudes(group[k]->end, s)) {
                auto trace = curve(group.size() == 1 ? kColors[s] : paint(k), std::move(found->first), std::move(found->second));
                if (group.size() == 1 && width > 1) trace.label = symbols.states[s];
                if (group.size() > 8) { trace.lineWidthPoints = 1.0; trace.opacity = 0.7; }
                frequency.traces.push_back(std::move(trace));
            }
    frequency.automaticInset = false;
    focusFrequencies(frequency);
    if (frequency.traces.empty()) return;
    if (payload.figures.size() % 2 == 0) frequency.gridSpan = 2;
    payload.figures.push_back(std::move(frequency));
}

Payload waiting(const std::string& source, const std::string& view, const std::string& title, const std::string& what) {
    Payload payload{source, view, title, 1};
    Figure figure{"phase", "Phase space", "", "", false};
    figure.notes.push_back(what);
    payload.figures.push_back(std::move(figure));
    return payload;
}

}  // namespace

Payload buildLiveSolvePayload(const json::Value& document, const std::string& view, const std::string& source, const LiveSolveNode& node) {
    const auto title = document.at("title").string("Live solve");
    bool limited = false;
    const auto trajectories = load(document, std::filesystem::u8path(source).parent_path(), node, limited);
    const auto& runs = document.at("runs").array();
    if (trajectories.empty()) return waiting(source, view, title,
        document.at("finished").boolean() ? "No samples were kept" : "Waiting for the first samples");
    if (view == "system_graphics") {
        const auto& shown = trajectories.front();
        std::vector<std::string> names;
        for (const auto& name : runs[shown.run].at("names").array()) names.push_back(name.string());
        std::vector<double> samples;
        for (std::size_t row = 0; row < shown.whole.rows(); ++row)
            for (std::size_t s = 0; s < names.size(); ++s) samples.push_back(shown.whole.at(row, s + 1));
        return buildSystemGraphics(source, runs[shown.run].at("system").string(), names, shown.whole.column(0), samples);
    }
    Payload payload{source, view, title, 2};
    payload.defaultFontScale = 1.45;
    std::map<std::size_t, std::vector<const Trajectory*>> systems;
    for (const auto& t : trajectories) systems[t.run].push_back(&t);
    std::size_t shown = 0;
    for (const auto& [run, group] : systems) {
        if (shown++ == kSystems) break;
        addSystem(payload, group, symbolsOf(runs[run], document.at("discrete_clock").boolean()), runs[run].at("label").string("System"), systems.size() == 1);
    }
    if (limited) payload.warnings.push_back("96 of the selected trajectories are drawn");
    if (systems.size() > kSystems) payload.warnings.push_back("The first 4 systems are drawn; select another one to see it");
    return payload;
}

Payload buildLiveSolveObservables(const CatalogItem& item, const std::filesystem::path& projectRoot,
                                  const std::filesystem::path& archiveRoot, const std::optional<PhaseSpaceDomain>& domain) {
    const auto document = json::load(std::filesystem::u8path(item.source).wstring());
    const auto node = liveSolveNode(item);
    struct Archive { std::string path, label; };
    std::vector<Archive> archives;
    const auto& runs = document.at("runs").array();
    for (std::size_t r = 0; r < runs.size(); ++r) {
        const auto& paths = runs[r].at("archives").array();
        for (std::size_t k = 0; k < paths.size(); ++k)
            if (within(node, runs[r], r, k)) archives.push_back({paths[k].string(), "Trajectory " + std::to_string(k + 1)});
    }
    if (archives.empty() && node.run == LiveSolveNode::all)
        for (const auto& path : document.at("archives").array()) archives.push_back({path.string(), std::filesystem::u8path(path.string()).stem().u8string()});
    if (archives.empty()) throw std::runtime_error(document.at("finished").boolean()
        ? "This solve kept no archive of these trajectories" : "The observables can be shown when the solve has finished");
    Payload result{item.source, "observable_workspace", "Observables", 2};
    const auto shown = std::min(archives.size(), kOverlays);
    for (std::size_t k = 0; k < shown; ++k) {
        const auto& archive = archives[k * archives.size() / shown];
        const auto file = stateTrajectory(std::filesystem::u8path(archive.path), projectRoot, archiveRoot);
        const auto record = dynsyslab::core::readNpz(file);
        auto own = buildObservablePayload(file, "observable_workspace", record, json::parse(record.metadataJson()), domain);
        if (archives.size() == 1) return own;
        for (auto& figure : own.figures)   // the solutions, without each one's auxiliary curves
            figure.traces.erase(std::remove_if(figure.traces.begin(), figure.traces.end(), [](const auto& t) { return t.role != "data"; }), figure.traces.end());
        appendObservablePayload(result, std::move(own), archive.label, shade(k, shown));
    }
    return result;
}
}  // namespace dsl
