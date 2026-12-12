#include "Sweep3D.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/ArchiveSelection.hpp>
#include <dynsyslab/core/CampaignRegistry.hpp>
#include <dynsyslab/core/SweepPointIndex.hpp>

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <utility>

namespace dsl {
namespace {
namespace core = dynsyslab::core;
namespace fs = std::filesystem;

using Parameters = std::map<std::string, double>;
const double missing = std::numeric_limits<double>::quiet_NaN();

struct Settings {
    json::Value system;
    std::string section, coordinateSystem;
    Parameters fixed;
    std::vector<std::pair<std::string, double>> swept;
};

Settings decode(const std::string& text) {
    const auto record = json::parse(text);
    Settings result;
    result.system = record.at("system");
    auto section = record.at("section").object();
    for (const char* key : {"cycles_per_block", "transient", "segments"}) section.erase(key);
    result.section = json::dump(section);
    result.coordinateSystem = record.at("time").at("coordinate_system").string("dimensional");
    for (const std::string block : {"parameters", "driver"})
        for (const auto& [key, value] : std::as_const(result.system).at(block).object())
            if (const double number = value.number(missing); std::isfinite(number))
                result.fixed.emplace("system." + block + "." + key, number);
    for (const auto& axis : record.at("axes").array()) {
        const auto& values = axis.array();
        if (values.empty()) continue;
        const auto path = values[0].string();
        result.swept.emplace_back(path, values.size() > 1 ? values[1].number(1.0) : 1.0);
        result.fixed.erase(path);
    }
    return result;
}

bool sameNumber(double lhs, double rhs) {
    return std::abs(lhs - rhs) <= 1e-12 * std::max({1.0, std::abs(lhs), std::abs(rhs)});
}

bool sweeps(const Settings& settings, const std::string& path) {
    return std::any_of(settings.swept.begin(), settings.swept.end(), [&](const auto& item) { return item.first == path; });
}

double coordinate(const Settings& settings, const json::Value::Array& values, const std::string& path) {
    for (std::size_t i = 0; i < settings.swept.size(); ++i)
        if (settings.swept[i].first == path)
            return i < values.size() ? values[i].number(missing) * settings.swept[i].second : missing;
    const auto found = settings.fixed.find(path);
    return found == settings.fixed.end() ? missing : found->second;
}

std::vector<SweepVolumeAxis> depthAxes(const Settings& anchor, const std::string& horizontal) {
    const bool pendulum = anchor.system.at("name").string() == "nonlinear_pendulum";
    std::map<std::string, SweepVolumeAxis> choices;
    const auto add = [&](const std::string& path) {
        if (path == horizontal) return;
        if (path == "system.parameters.damping_n_m_s" && pendulum)
        {
            const auto mass = coordinate(anchor, {}, "system.parameters.mass_kg");
            const auto length = coordinate(anchor, {}, "system.parameters.length_m");
            const auto inertia = mass * length * length;
            choices[path] = {path, "Damping β", std::isfinite(inertia) && inertia > 0 ? 1.0 / inertia : 1.0};
        }
        else if (path == "system.driver.frequency_hz")
            choices[path] = {path, "Driving angular frequency ω (rad/s)", 6.283185307179586};
        else if (path == "system.driver.amplitude")
            choices[path] = {path, "Driving amplitude", 1.0};
        else if (!pendulum && (path.rfind("system.parameters.", 0) == 0 || path.rfind("system.driver.", 0) == 0))
            choices[path] = {path, path.substr(path.find_last_of('.') + 1), 1.0};
    };
    if (pendulum) {
        add("system.parameters.damping_n_m_s");
        add("system.driver.frequency_hz");
        add("system.driver.amplitude");
    } else {
        for (const auto& [path, value] : anchor.fixed) add(path);
        for (const auto& [path, scale] : anchor.swept) add(path);
    }
    std::vector<SweepVolumeAxis> axes;
    if (const auto damping = choices.find("system.parameters.damping_n_m_s"); damping != choices.end()) {
        axes.push_back(damping->second);
        choices.erase(damping);
    }
    for (const auto& item : choices) axes.push_back(item.second);
    return axes;
}

struct Orbit {
    std::size_t row{}, count{}, group{};
    double horizontal{}, depth{};
};

}  // namespace

SweepSheetCatalog readSweepSheetCatalog(const fs::path& root, const json::Value& status) {
    SweepSheetCatalog catalog;
    const auto& sweep = status.at("sweep");
    const auto& axes = sweep.at("axes").array();
    const auto database = root / L"job_manager" / L"state.sqlite";
    if (axes.size() != 1 || root.empty() || !fs::is_regular_file(database)) return catalog;
    const auto horizontal = axes.front().at("path").string();
    const auto currentId = status.at("sweep_id").string();
    core::CampaignRegistry registry(database);
    core::SweepPointIndex index(database);
    std::map<std::string, Settings> published;
    for (const auto& group : index.settingsGroups())
        published.emplace(group.settingsKey, decode(group.descriptionJson));
    const auto settingsFor = [&](const json::Value& candidate) -> std::optional<Settings> {
        const auto& info = candidate.at("sweep");
        const auto& dimensions = info.at("axes").array();
        if (dimensions.size() != 1 || dimensions.front().at("path").string() != horizontal
            || !sameNumber(dimensions.front().at("scale").number(1), axes.front().at("scale").number(1))
            || info.at("sampling").string() != sweep.at("sampling").string()
            || info.at("value_component").number() != sweep.at("value_component").number()
            || !sameNumber(info.at("wrap_period").number(), sweep.at("wrap_period").number())) return {};
        const auto known = published.find(info.at("settings_key").string());
        if (known != published.end()) return known->second;
        // The registry has the fixed parameters even before a sweep publishes.
        // Section geometry is needed for Poincaré sweeps, so those use published descriptors.
        if (info.at("sampling").string() != "stroboscopic") return {};
        const auto plan = registry.plan(candidate.at("sweep_id").string());
        if (!plan) return {};
        auto pending = decode(plan->planJson);
        pending.fixed.erase(horizontal);
        pending.swept = {{horizontal, dimensions.front().at("scale").number(1)}};
        return pending;
    };

    const auto anchor = settingsFor(status);
    if (!anchor) return catalog;
    for (auto& axis : depthAxes(*anchor, horizontal)) {
        const double fixed = coordinate(*anchor, {}, axis.path);
        if (std::isfinite(fixed))
            catalog.axes.push_back({std::move(axis), fixed, {}});
    }
    struct RankedChoice {
        SweepSheetCatalog::Choice choice;
        double points;
        bool anchor;
    };
    std::vector<std::vector<RankedChoice>> choices(catalog.axes.size());
    const auto matches = [&](const Settings& other, const std::string& varied) {
        if (anchor->fixed.size() != other.fixed.size()) return false;
        return std::all_of(anchor->fixed.begin(), anchor->fixed.end(), [&](const auto& item) {
            return item.first == varied || sameNumber(coordinate(other, {}, item.first), item.second);
        });
    };

    std::error_code error;
    for (const auto& entry : fs::directory_iterator(root / L"sweeps", error)) {
        const auto path = entry.path() / L"status.json";
        try {
            const auto candidate = json::load(path.wstring());
            const auto other = settingsFor(candidate);
            if (!other || other->system.at("name").string() != anchor->system.at("name").string()
                || other->coordinateSystem != anchor->coordinateSystem) continue;
            const auto& info = candidate.at("sweep");
            const bool bothPublished = published.count(info.at("settings_key").string())
                && published.count(sweep.at("settings_key").string());
            if (bothPublished && other->section != anchor->section) continue;
            const auto id = candidate.at("sweep_id").string();
            if (matches(*other, {})) catalog.currentSweepIds.insert(id);
            const double points = candidate.at("points").at("done").number();
            for (std::size_t i = 0; i < catalog.axes.size(); ++i) {
                const auto& axis = catalog.axes[i].parameter;
                const double value = coordinate(*other, {}, axis.path);
                if (!std::isfinite(value) || !matches(*other, axis.path)) continue;
                choices[i].push_back({{value, path}, points, id == currentId});
            }
        } catch (const std::exception&) {}
    }
    for (std::size_t i = 0; i < catalog.axes.size(); ++i) {
        auto& ranked = choices[i];
        std::sort(ranked.begin(), ranked.end(), [](const auto& a, const auto& b) {
            if (a.anchor != b.anchor) return a.anchor > b.anchor;
            if (a.points != b.points) return a.points > b.points;
            return a.choice.source < b.choice.source;
        });
        auto& unique = catalog.axes[i].choices;
        for (auto& candidate : ranked)
            if (std::none_of(unique.begin(), unique.end(), [&](const auto& entry) {
                return sameNumber(entry.value, candidate.choice.value);
            })) unique.push_back(std::move(candidate.choice));
        std::sort(unique.begin(), unique.end(), [](const auto& a, const auto& b) { return a.value < b.value; });
    }
    return catalog;
}

SweepVolume readSweepVolume(const SweepVolumeSource& source, std::size_t depth,
                            const std::function<bool()>& cancelled, bool omitAnchor) {
    core::SweepPointIndex index(source.root / "job_manager" / "state.sqlite");
    const auto groups = index.settingsGroups();
    const auto chosen = std::find_if(groups.begin(), groups.end(), [&](const auto& group) {
        return group.settingsKey == source.settings;
    });
    if (chosen == groups.end()) throw std::runtime_error("No compatible archived sweep settings");
    auto anchor = decode(chosen->descriptionJson);
    if (source.slice && anchor.swept.size() > 1)
        anchor.fixed[anchor.swept[1].first] = *source.slice * anchor.swept[1].second;
    SweepVolume volume;
    volume.axes = depthAxes(anchor, source.horizontal);
    const bool sectional = depth == kSweepSection;
    if (!sectional && volume.axes.empty()) return volume;
    volume.selected = sectional ? kSweepSection : depth % volume.axes.size();
    const auto* axis = sectional ? nullptr : &volume.axes[volume.selected];
    if (axis) {
        const double value = coordinate(anchor, {}, axis->path) * axis->displayScale;
        if (std::isfinite(value)) volume.anchorDepth = value;
    }
    if (axis && axis->path == "system.parameters.damping_n_m_s") {
        const auto beta = coordinate(anchor, {}, axis->path) * axis->displayScale;
        if (std::isfinite(beta) && beta >= 0) volume.damping = beta;
    }

    auto fixed = anchor.fixed;
    fixed.erase(source.horizontal);
    if (axis) fixed.erase(axis->path);
    if (axis) {
        std::optional<core::CampaignRegistry> registry;
        const auto activeSection = json::parse(anchor.section);
        const double component = source.valueComponent.value_or(
            static_cast<std::size_t>(activeSection.at("value_component").number()));
        const double wrap = source.wrapPeriod > 0 ? source.wrapPeriod : activeSection.at("wrap_period").number();
        std::error_code fsError;
        for (const auto& entry : fs::directory_iterator(source.root / "sweeps", fsError)) {
            if (cancelled && cancelled()) return {};
            try {
                const auto status = json::load((entry.path() / "status.json").wstring());
                const auto id = status.at("sweep_id").string();
                const auto& sweep = status.at("sweep");
                const auto& axes = sweep.at("axes").array();
                if (id.empty() || axes.size() != 1 || sweep.at("sampling").string() != activeSection.at("sampling").string()
                    || sweep.at("value_component").number() != component
                    || !sameNumber(sweep.at("wrap_period").number(), wrap)) continue;
                const auto path = axes.front().at("path").string();
                const bool perpendicular = path == axis->path;
                if (!perpendicular && path != source.horizontal) continue;
                const auto key = sweep.at("settings_key").string();
                const auto group = std::find_if(groups.begin(), groups.end(), [&](const auto& item) {
                    return item.settingsKey == key;
                });
                Settings settings;
                if (group != groups.end()) {
                    settings = decode(group->descriptionJson);
                    if (settings.section != anchor.section) continue;
                } else {
                    if (!registry) registry.emplace(source.root / "job_manager" / "state.sqlite");
                    const auto plan = registry->plan(id);
                    if (!plan) continue;
                    settings = decode(plan->planJson);
                    settings.swept.emplace_back(path, axes.front().at("scale").number(1));
                    settings.fixed.erase(path);
                }
                if (settings.system.at("name").string() != anchor.system.at("name").string()
                    || settings.coordinateSystem != anchor.coordinateSystem
                    || std::any_of(fixed.begin(), fixed.end(), [&](const auto& item) {
                        return !sameNumber(coordinate(settings, {}, item.first), item.second);
                    })) continue;
                const double q = perpendicular ? coordinate(settings, {}, source.horizontal) / source.horizontalScale
                    : coordinate(settings, {}, axis->path) * axis->displayScale;
                if (!std::isfinite(q)) continue;
                const double scale = axes.front().at("scale").number(1)
                    * (perpendicular ? axis->displayScale : 1 / source.horizontalScale);
                Figure::SweepRun run;
                run.sweepId = id;
                run.label = status.at("label").string(id);
                run.status = status.at("state").string();
                run.x0 = axes.front().at("first").number();
                run.x1 = axes.front().at("last").number();
                if (run.x0 > run.x1) std::swap(run.x0, run.x1);
                const auto& points = status.at("points");
                const double total = points.at("total").number();
                run.fraction = total > 0 ? points.at("done").number() / total : 0;
                volume.jobSlices.emplace(id, SweepVolume::JobSlice{q, scale, perpendicular, std::move(run)});
            } catch (const std::exception&) {}
        }
    }
    std::map<std::string, std::vector<Orbit>> files;
    std::map<std::string, std::size_t> series;
    std::set<std::pair<bool, double>> sheets;
    std::size_t orbits = 0;
    for (const auto& group : groups) {
        if (cancelled && cancelled()) return {};
        if (group.system != chosen->system) continue;
        const auto settings = decode(group.descriptionJson);
        if (settings.section != anchor.section || settings.coordinateSystem != anchor.coordinateSystem) continue;
        // Hold all omitted parameters to their current values. A perpendicular
        // sweep fixes the original horizontal parameter and runs along depth.
        const bool parallel = sweeps(settings, source.horizontal);
        const bool perpendicular = axis && sweeps(settings, axis->path);
        if (!parallel && !perpendicular) continue;
        if (omitAnchor && axis && parallel && !perpendicular && volume.anchorDepth
            && sameNumber(coordinate(settings, {}, axis->path) * axis->displayScale, *volume.anchorDepth))
            continue;
        if (std::any_of(settings.swept.begin(), settings.swept.end(), [&](const auto& item) {
            return item.first != source.horizontal && (!axis || item.first != axis->path) && !fixed.count(item.first);
        })) continue;
        if (std::any_of(fixed.begin(), fixed.end(), [&](const auto& item) {
            return !sweeps(settings, item.first) && !sameNumber(coordinate(settings, {}, item.first), item.second);
        })) continue;
        for (const auto& row : index.bySettings(group.settingsKey)) {
            const auto coordinates = json::parse(row.coordinatesJson).array();
            if (std::any_of(fixed.begin(), fixed.end(), [&](const auto& item) {
                return !sameNumber(coordinate(settings, coordinates, item.first), item.second);
            })) continue;
            const auto x = coordinate(settings, coordinates, source.horizontal) / source.horizontalScale;
            const double z = axis ? coordinate(settings, coordinates, axis->path) * axis->displayScale : 0.0;
            if (!std::isfinite(x) || !std::isfinite(z) || !row.sampleCount) continue;
            const auto id = series.try_emplace(row.sweepId, series.size()).first->second;
            if (!perpendicular) sheets.emplace(false, z);
            if (!parallel) sheets.emplace(true, x);
            // Indexed long runs use solution archives instead of sweep chunks.
            const std::string file = row.branchKey == "solution_archive" ? row.chunkPath + "|run" : row.chunkPath;
            files[file].push_back({row.orbitRow, row.sampleCount, id, x, z});
            volume.sampleCount += row.sampleCount;
            ++orbits;
        }
    }
    for (const auto& [perpendicular, coordinate] : sheets)
        volume.sheets.push_back({coordinate, perpendicular});
    constexpr std::size_t budget = 180000;
    const auto stride = std::max<std::size_t>(1, (orbits + 29999) / 30000);
    const auto samplesPerOrbit = std::clamp((budget * 4 / 5) / std::max<std::size_t>(1, orbits / stride), std::size_t(1), std::size_t(256));
    const auto section = json::parse(anchor.section);
    const double wrap = source.wrapPeriod > 0 ? source.wrapPeriod : section.at("wrap_period").number();
    volume.wrapPeriod = wrap;
    const auto component = source.valueComponent.value_or(static_cast<std::size_t>(section.at("value_component").number()));
    std::map<std::size_t, std::size_t> seen;
    for (const auto& [file, rows] : files) {
        if (cancelled && cancelled()) return {};
        std::vector<const Orbit*> sampled;
        for (const auto& row : rows)
            if (seen[row.group]++ % stride == 0) sampled.push_back(&row);
        if (sampled.empty() || volume.samples.size() >= budget) continue;
        try {
            const bool run = file.size() >= 4 && file.compare(file.size() - 4, 4, "|run") == 0;
            const auto path = source.root / fs::u8path(run ? file.substr(0, file.size() - 4) : file);
            const auto arrays = core::readNpzSelectedStored(path, run
                ? std::vector<std::string>{"values"} : std::vector<std::string>{"value", "sample_count"});
            const auto& data = arrays.at(run ? "values" : "value");
            const auto values = data.doubles();
            std::vector<std::size_t> offsets{0};
            if (!run) for (const auto count : arrays.at("sample_count").doubles())
                offsets.push_back(offsets.back() + static_cast<std::size_t>(count));
            const auto width = run && data.shape.size() == 2 ? data.shape[1] : 1;
            if (!width || (run && component >= width)) continue;
            for (const auto* candidate : sampled) {
                if (volume.samples.size() >= budget) break;
                const auto& row = *candidate;
                if (!run && row.row + 1 >= offsets.size()) continue;
                const auto length = run ? std::min(row.count, values.size() / width)
                    : std::min(row.count, offsets[row.row + 1] - offsets[row.row]);
                const auto first = run ? values.size() / width - length : offsets[row.row];
                if (first + length > values.size() / width) continue;
                const auto count = std::min({length, samplesPerOrbit, budget - volume.samples.size()});
                for (std::size_t i = 0; i < count; ++i) {
                    auto value = values[(first + i * length / count) * width + (run ? component : 0)];
                    if (run && wrap > 0) value = std::remainder(value, wrap);
                    if (std::isfinite(value)) volume.samples.push_back({{row.horizontal, row.depth, value}, row.group});
                }
            }
        } catch (const std::exception&) { ++volume.unreadableChunks; }
    }
    return volume;
}

}  // namespace dsl
