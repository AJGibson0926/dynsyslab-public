// Live bifurcation diagram of a parameter sweep (dynsyslab.sweep-status/v1, SweepPayload.hpp): the
// section samples of the sweep's orbits, value against the first axis, one page per value of a second
// axis. The orbits come from the point store (core/SweepPointIndex.hpp), so samples another sweep
// computed and this one reused are drawn too, and samples of other sweeps that share a chunk are not.
// The Viewer arranges the numbers the sweeps computed; it computes nothing new.
#include "SweepTheoryMarks.hpp"
#include "SweepPayload.hpp"
#include "dynsyslab_viewer/SweepFigure.hpp"
#include "Sweep3D.hpp"

#include "SweepActivity.hpp"
#include "SweepDisplayData.hpp"
#include "SweepOverviewCache.hpp"
#include "SweepColouring.hpp"
#include "SweepColourRefresh.hpp"
#include "SweepCatalogRead.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/SectionSampling.hpp>
#include <dynsyslab/core/SweepPointIndex.hpp>
#include <dynsyslab/core/SweepPack.hpp>
#include <dynsyslab/core/SweepProblem.hpp>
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

std::set<std::string> equivalentSettings(sqlite3* catalog, const std::string& key) {
    auto anchor = sweepCatalogQuery(catalog,
        "SELECT system,description_json FROM sweep_settings WHERE settings_key=?");
    if (!anchor || sqlite3_bind_text(anchor.get(), 1, key.c_str(), -1, SQLITE_TRANSIENT) != SQLITE_OK
        || sqlite3_step(anchor.get()) != SQLITE_ROW) return {};
    const auto system = catalogText(anchor.get(), 0);
    const auto problem = dynsyslab::core::sweepProblem(catalogText(anchor.get(), 1));
    auto groups = sweepCatalogQuery(catalog,
        "SELECT settings_key,description_json FROM sweep_settings WHERE system=?");
    if (!groups || sqlite3_bind_text(groups.get(), 1, system.c_str(), -1, SQLITE_TRANSIENT) != SQLITE_OK)
        return {};
    std::set<std::string> equivalent;
    int code{};
    while ((code = sqlite3_step(groups.get())) == SQLITE_ROW) {
        if (dynsyslab::core::sweepProblem(catalogText(groups.get(), 1)) == problem)
            equivalent.insert(catalogText(groups.get(), 0));
    }
    if (code != SQLITE_DONE) throw std::runtime_error(sqlite3_errmsg(catalog));
    return equivalent;
}

// The composite's representative status can change as a new sweep publishes.
// Reuse a previous representative's overview only when it plots the same
// problem and observable. Use its key for fit tiles as well as the first frame.
std::shared_ptr<const SweepRaster> compositeOverview(const json::Value& status, const fs::path& root,
    std::string& key, SweepView& bounds, bool previewOnly) {
    if (key.empty()) return {};
    if (auto cached = readSweepOverview(key, bounds, previewOnly)) return cached;
    const auto& sweep = status.at("sweep");
    const auto settingsKey = sweep.at("settings_key").string();
    const auto database = root / "job_manager" / "state.sqlite";
    std::error_code error;
    if (settingsKey.empty() || !fs::is_regular_file(database, error)) return {};
    try {
        const auto catalog = openSweepCatalog(root);
        const auto equivalent = equivalentSettings(catalog.get(), settingsKey);
        if (equivalent.empty()) return {};

        for (const auto& entry : fs::directory_iterator(root / "sweeps", error)) {
            const auto path = entry.path() / "status.json";
            if (!fs::is_regular_file(path, error)) continue;
            try {
                const auto sibling = json::load(path.wstring());
                const auto& other = sibling.at("sweep");
                if (!equivalent.count(other.at("settings_key").string())
                    || other.at("axes").array().size() != 1
                    || other.at("value_component").number() != sweep.at("value_component").number()
                    || other.at("wrap_period").number() != sweep.at("wrap_period").number()) continue;
                auto candidate = path.lexically_normal().generic_u8string() + "|sweep_composite";
                if (candidate == key) continue;
                if (auto cached = readSweepOverview(candidate, bounds, previewOnly)) {
                    key = std::move(candidate);
                    return cached;
                }
            } catch (const std::exception&) {}
        }
    } catch (const std::exception&) {}
    return {};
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
void selectProblem(sqlite3* catalog, const fs::path& root, const std::string& key,
                   Selected& result) {
    const auto settings = equivalentSettings(catalog, key);
    if (settings.empty()) return;
    // Orbits that repeat another at the same parameters are not drawn twice (SweepPointIndex::recordCycles); a store that no
    // newer program has opened yet has no list of them.
    const std::string drawn = "SELECT chunk_path,sweep_id,created_utc,CASE WHEN branch_key='solution_archive' THEN orbit_key ELSE '' END,"
        " orbit_row,sample_count,coordinate FROM sweep_points WHERE settings_key=?";
    const bool listed = [&] {
        const auto table = sweepCatalogQuery(catalog, "SELECT 1 FROM sqlite_master WHERE name='sweep_repeats'");
        return table && sqlite3_step(table.get()) == SQLITE_ROW;
    }();
    auto query = sweepCatalogQuery(catalog, (listed ? drawn + " AND orbit_key NOT IN (SELECT orbit_key FROM sweep_repeats)" : drawn).c_str());
    auto members = sweepCatalogQuery(catalog, "SELECT orbit_key FROM sweep_members WHERE sweep_id=?");
    if (!query || !members) throw std::runtime_error(sqlite3_errmsg(catalog));
    // Consolidated sweeps (SweepPointIndex::setBatch) are one: the sweep an orbit came from no longer matters.
    std::unordered_map<std::string, std::pair<std::string, std::string>> batches;
    if (auto batch = sweepCatalogQuery(catalog, "SELECT sweep_id,batch,label FROM sweep_batches"))
        while (sqlite3_step(batch.get()) == SQLITE_ROW)
            batches[catalogText(batch.get(), 0)] = {catalogText(batch.get(), 1), catalogText(batch.get(), 2)};
    struct Group { std::string id, first, firstCompact, chunk, label; };
    std::vector<Group> groups;
    std::unordered_map<std::string, std::size_t> groupNumbers;
    std::unordered_map<std::string, Selection::iterator> chunks;
    std::map<std::string, std::set<std::string>> runMembers;
    for (const auto& setting : settings) {
        sqlite3_reset(query.get());
        sqlite3_bind_text(query.get(), 1, setting.c_str(), -1, SQLITE_TRANSIENT);
        int code{};
        while ((code = sqlite3_step(query.get())) == SQLITE_ROW) {
            const auto id = catalogText(query.get(), 1);
            const auto run = catalogText(query.get(), 3);
            if (!run.empty()) {
                // Reindexing a set of long runs can remove some previous members.
                const auto [entry, inserted] = runMembers.try_emplace(id);
                if (inserted) {
                    sqlite3_reset(members.get());
                    sqlite3_bind_text(members.get(), 1, id.c_str(), -1, SQLITE_TRANSIENT);
                    int member{};
                    while ((member = sqlite3_step(members.get())) == SQLITE_ROW)
                        entry->second.insert(catalogText(members.get(), 0));
                    if (member != SQLITE_DONE) throw std::runtime_error(sqlite3_errmsg(catalog));
                }
                if (!entry->second.empty() && !entry->second.count(run)) continue;
            }
            const auto path = catalogText(query.get(), 0);
            const bool newGroup = groupNumbers.try_emplace(id, groups.size()).second;
            if (newGroup) {
                const auto batch = batches.find(id);
                if (batch == batches.end()) groups.push_back({id, {}, {}, path, {}});
                else {
                    const auto [one, first] = groupNumbers.try_emplace("batch " + batch->second.first, groups.size());
                    if (first) groups.push_back({batch->second.first, {}, {}, path, batch->second.second});
                    groupNumbers[id] = one->second;
                }
            }
            const auto number = groupNumbers.at(id);
            if (const auto* stored = sqlite3_column_text(query.get(), 2)) {
                const std::string_view stamp(reinterpret_cast<const char*>(stored),
                    static_cast<std::size_t>(sqlite3_column_bytes(query.get(), 2)));
                auto& dates = groups[number];
                const bool compact = stamp.size() == 16 && stamp[8] == 'T' && stamp.back() == 'Z';
                auto& first = compact ? dates.firstCompact : dates.first;
                if (!stamp.empty() && (first.empty() || stamp < first)) first = stamp;
            }
            const auto [cached, inserted] = chunks.try_emplace(path);
            if (inserted) cached->second = result.orbits.try_emplace(
                (root / fs::u8path(path)).lexically_normal().wstring()).first;
            auto& [file, rows] = *cached->second;
            rows[static_cast<std::size_t>(sqlite3_column_int64(query.get(), 4))] = number;
            if (!run.empty()) result.runs[file] = {
                sqlite3_column_double(query.get(), 6), static_cast<std::size_t>(sqlite3_column_int64(query.get(), 5))};
        }
        if (code != SQLITE_DONE) throw std::runtime_error(sqlite3_errmsg(catalog));
    }
    std::vector<std::pair<std::pair<std::string, std::string>, std::size_t>> order;
    for (std::size_t i = 0; i < groups.size(); ++i) {
        auto& group = groups[i];
        const auto& raw = group.firstCompact;
        if (!raw.empty()) {
            // Both formats sort chronologically within their own representation.
            // Normalize the minimum once per sweep before comparing across formats.
            auto stamp = raw.substr(0, 4) + '-' + raw.substr(4, 2) + '-' + raw.substr(6, 2)
                + 'T' + raw.substr(9, 2) + ':' + raw.substr(11, 2) + ':' + raw.substr(13, 3);
            if (group.first.empty() || stamp < group.first) group.first = std::move(stamp);
        }
        order.push_back({{group.first, group.id}, i});
    }
    std::sort(order.begin(), order.end());
    std::vector<std::size_t> palette(groups.size());
    for (const auto& entry : order) {
        const auto& group = groups[entry.second];
        palette[entry.second] = result.groups.size();
        result.groups.push_back(group.label.empty() ? sweepName(root, group.id, group.chunk) : group.label);
    }
    for (auto& [file, rows] : result.orbits) for (auto& [row, group] : rows) group = palette[group];
}

Selected selectOrbits(const json::Value& status, const std::string& view, std::vector<std::string>& warnings) {
    Selected result;
    const fs::path root = fs::u8path(status.at("archive_root").string());
    const auto database = root / L"job_manager" / L"state.sqlite";
    if (root.empty() || !fs::exists(database)) return result;
    try {
        if (view == "sweep_composite") {
            const auto catalog = openSweepCatalog(root);
            if (!catalog) return result;
            // The same WAL snapshot supplies settings, selected rows, and the
            // moving membership of archived long runs.
            if (sqlite3_exec(catalog.get(), "BEGIN", nullptr, nullptr, nullptr) != SQLITE_OK)
                throw std::runtime_error(sqlite3_errmsg(catalog.get()));
            auto key = status.at("sweep").at("settings_key").string();
            if (key.empty()) {
                auto anchor = sweepCatalogQuery(catalog.get(),
                    "SELECT p.settings_key FROM sweep_members m JOIN sweep_points p ON p.orbit_key=m.orbit_key"
                    " WHERE m.sweep_id=? ORDER BY m.point,m.start_index LIMIT 1");
                if (anchor) {
                    const auto id = status.at("sweep_id").string();
                    sqlite3_bind_text(anchor.get(), 1, id.c_str(), -1, SQLITE_TRANSIENT);
                    if (sqlite3_step(anchor.get()) == SQLITE_ROW) key = catalogText(anchor.get(), 0);
                }
            }
            if (!key.empty()) selectProblem(catalog.get(), root, key, result);
        } else if (view == "sweep_union") {
            dynsyslab::core::SweepPointIndex index(database);
            const auto key = status.at("sweep").at("settings_key").string();
            if (key.empty()) return result;
            std::map<std::string, std::size_t> sweeps;
            for (const auto& orbit : index.bySettings(key)) {
                const auto found = sweeps.emplace(orbit.sweepId, sweeps.size()).first;
                if (found->second == result.groups.size()) result.groups.push_back(orbit.sweepId);
                result.orbits[(root / fs::u8path(orbit.chunkPath)).lexically_normal().wstring()][orbit.orbitRow] = found->second;
            }
        } else {
            dynsyslab::core::SweepPointIndex index(database);
            for (const auto& [member, record] : index.members(status.at("sweep_id").string()))
                if (record)
                    result.orbits[(root / fs::u8path(record->chunkPath)).lexically_normal().wstring()][record->orbitRow]
                        = member.startIndex;
        }
        result.fromIndex = !result.orbits.empty();
    } catch (const std::exception& error) {
        warnings.push_back(std::string("point store unreadable: ") + error.what());
        result = {};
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

static void appendSweepCurves(SweepFigure::SweepCurves& result, const json::Value& data, bool q,
                              bool hasReflectedCritical = false) {
    const auto sharedX = curveNumbers(data.at("x"));
    std::size_t fileSeries = 0;
    std::array<std::size_t, 2> acceptedPoints{};
    for (const auto& series : data.at("curves").array()) {
        if (fileSeries == 160) break;
        const auto label = series.at("label").string();
        const bool reflected = q && label.size() > 1 && label.front() == 'K'
            && std::all_of(label.begin() + 1, label.end(), [](char digit) { return digit >= '0' && digit <= '9'; });
        if (reflected && !hasReflectedCritical) continue;
        auto& familyPoints = acceptedPoints[reflected];
        auto x = series.at("x").isNull() ? sharedX : curveNumbers(series.at("x"));
        if (x.size() < 2 || x.size() > 8192 || familyPoints + x.size() > 120000) continue;
        auto y = curveNumbers(series.at("y"));
        if (y.size() != x.size()) continue;
        double period = series.at("period").number();
        if (!q && !period) {
            unsigned legacyPeriod = 0;
            if (std::sscanf(label.c_str(), "P%u", &legacyPeriod) == 1) period = legacyPeriod;
        }
        if (!q && (!(period >= 1 && period <= 32) || period != std::floor(period))) continue;
        familyPoints += x.size();
        ++fileSeries;
        result.series.push_back({std::move(x), std::move(y), curveNumbers(series.at("spectral_radius")),
            q ? 0 : static_cast<std::size_t>(period), reflected});
    }
}

static std::shared_ptr<const SweepFigure::SweepCurves> loadSweepCurves(const fs::path& folder,
                                                                const json::Value& sweep) {
    auto result = std::make_shared<SweepFigure::SweepCurves>();
    result->label = "Computed curves";
    for (const auto* filename : {L"sweep-curves.json", L"sweep-q-curves.json", L"sweep-prediction.json"}) {
        const auto path = folder / filename;
        try {
            std::error_code error;
            if (fs::file_size(path, error) > 16000000 || error) continue;
            const auto data = json::load(path.wstring());
            if (data.at("schema").string() != "dynsyslab.sweep-curves/v1"
                || data.at("settings_key").string() != sweep.at("settings_key").string()) continue;
            const auto kind = data.at("kind").string();
            const bool prediction = kind == "prediction";   // analytic query predict_bifurcation
            const bool q = kind == "q_curves" || prediction;
            if (std::wstring_view(filename) == L"sweep-q-curves.json" && !q) continue;
            const auto& axes = sweep.at("axes").array();
            if (axes.size() != 1 || (!q && kind != "periodic_curves" && kind != "map_p_curves")) continue;
            if (kind == "periodic_curves" && (axes[0].at("path").string() != "system.driver.amplitude"
                || data.at("amplitude_scale").number(1.0) != axes[0].at("scale").number(1.0)
                || data.at("wrap_period").number() != sweep.at("wrap_period").number()
                || data.at("value_component").number() != sweep.at("value_component").number()
                || sweep.at("sampling").string("stroboscopic") != "stroboscopic")) continue;
            appendSweepCurves(*result, data, q);
            if (prediction) result->label = "Predicted curves";
        } catch (const std::exception&) { continue; }
    }
    return result->series.empty() ? nullptr : result;
}

// Curves computed for other sweeps of the problem, for the kinds (P, Q) that `curves` lacks. On return `ids` holds the sweeps used.
static void addSiblingCurves(std::shared_ptr<const SweepFigure::SweepCurves>& curves, const fs::path& root, std::vector<std::string>& ids) {
    auto shared = curves ? std::make_shared<SweepFigure::SweepCurves>(*curves) : std::make_shared<SweepFigure::SweepCurves>();
    shared->label = "Computed curves";
    const auto has = [&](bool q) {
        return std::any_of(shared->series.begin(), shared->series.end(), [q](const auto& series) { return (series.period == 0) == q; });
    };
    std::vector<std::string> used;
    for (const auto& id : ids) {
        const bool haveP = has(false), haveQ = has(true);
        if (haveP && haveQ) break;
        const auto directory = root / "sweeps" / fs::u8path(id);
        if (!fs::exists(directory / "sweep-curves.json") && !fs::exists(directory / "sweep-q-curves.json")) continue;
        try {
            const auto sibling = json::load((directory / "status.json").wstring());
            if (const auto overlays = loadSweepCurves(directory, sibling.at("sweep"))) {
                used.push_back(id);
                for (const auto& series : overlays->series)
                    if (series.period == 0 ? !haveQ : !haveP) shared->series.push_back(series);
            }
        } catch (const std::exception&) {}
    }
    ids = std::move(used);
    if (!shared->series.empty()) curves = std::move(shared);
}

Payload buildMapShadowPayload(const json::Value& document, const std::string& source) {
    const auto& p = document.at("p_curves");
    const auto& q = document.at("q_curves");
    const auto family = document.at("family").at("name").string();
    const auto& critical = q.at("critical_points").array();
    const bool reflected = family == "negative_sine" && q.at("family").at("name").string() == family
        && critical.size() == 2 && critical[0].number() > 0.0 && critical[1].number() == -critical[0].number();
    auto curves = std::make_shared<SweepFigure::SweepCurves>();
    curves->label = "Map shadow curves";
    appendSweepCurves(*curves, p, false);
    appendSweepCurves(*curves, q, true, reflected);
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
    const auto title = family == "myrberg" ? "Myrberg map"
        : family == "negative_sine" ? "Negative sine map" : "Logistic map";
    Payload payload{source, "map_shadow_curves", title, 1};
    Figure figure{"sweep_bifurcation", title, family == "logistic" ? "Parameter r" : "Parameter c", "State x", false};
    figure.traces.push_back(std::move(scatter));
    figure.sweep().sweepCurves = std::move(curves);
    figure.sweep().showSweepCurves = true;
    payload.figures.push_back(std::move(figure));
    return payload;
}

bool isSweepStatus(const json::Value& document) {
    return document.at("schema").string() == dynsyslab::core::kSweepStatusSchema;
}

Payload buildSweepPayload(const json::Value& status, const std::string& source, const std::string& requestedView, bool startupFrame) {
    // "startup" among the options asks for the first frame alone, as the Viewer's window shows it before the full load.
    const bool statusOnly = startupFrame || requestedView.find(":startup") != std::string::npos;
    const auto started = std::chrono::steady_clock::now();
    const auto timePhase = [&](const char* name) {
        if (std::getenv("DYNSYSLAB_SWEEP_PROFILE")) std::fprintf(stderr, "Sweep %s at %.0f ms\n", name,
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count());
    };
    // "<view>[:<mode>][+clock][+log][+constants]" picks the first colour mode and toggles (exports, `render --view`).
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
    timePhase("start");
    auto curves = loadSweepCurves(folder, sweep);   // a millisecond: the curve buttons are there from the first frame
    timePhase("curves");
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
    struct PackedSummary { SweepChunkPtr record; std::string identity; };
    struct Metadata {
        SweepChunkPtr record;
        std::optional<SweepRunArchive> run;
        std::string error, packedIdentity;
    };
    std::vector<std::wstring> files;
    for (const auto& [file, rows] : selected.orbits) files.push_back(file);
    std::vector<Metadata> metadata(files.size());
    std::map<std::wstring, PackedSummary> packed;
    if (files.size() >= 16) for (auto& chunk : dynsyslab::core::readPackedSweepMetadata(fs::absolute(fs::u8path(source))))
        packed.emplace(chunk.path.wstring(), PackedSummary{
            std::make_shared<const dynsyslab::core::SweepChunkRecord>(std::move(chunk.record)),
            sweepPackedIdentity(chunk.sha256, chunk.bytes, chunk.modifiedUnixNanoseconds)});
    if (files.size() >= 16) restoreSweepChunkMetadata(source);
    const auto readMetadata = [&](std::size_t i) {
        auto& result = metadata[i];
        const auto run = selected.runs.find(files[i]);
        if (run != selected.runs.end()) result.run = run->second;
        if (!result.run) if (const auto found = std::as_const(packed).find(files[i]); found != packed.end()) {
            result.record = found->second.record;
            result.packedIdentity = found->second.identity;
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
        const auto& [record, runArchive, error, packedIdentity] = metadata[i++];
        if (!record) { payload.warnings.push_back("unreadable chunk: " + error); continue; }
        sources.push_back({fs::path(file), runArchive, record, {}, packedIdentity});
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
    if (files.size() >= 16) keepSweepChunkMetadata(source, sources);
    if (!statusOnly) timePhase("archive metadata");
    std::vector<SweepFigure::SweepMode> modes(1);
    std::size_t groups = 1;
    for (const auto& item : shown) {
        auto& input = sources[item.source];
        SweepOrbitStyle style;
        style.category[0] = static_cast<std::uint16_t>(std::min<std::size_t>(item.group, 65535));
        input.rows.push_back({item.row, item.group, item.first, style});
        groups = std::max(groups, item.group + 1);
    }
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
    const auto clock = readSweepClock(root, sweep.at("settings_key").string());
    const bool drive = !axes.empty() && axes[0].at("path").string() == "system.driver.amplitude";
    const auto marks = drive ? sweepTheoryMarks(root, sweep.at("settings_key").string(), axes[0].at("scale").number(1.0))
                             : std::vector<SweepFigure::SweepMark>{};
    std::size_t firstMode = kModeSweep;
    for (const auto& [name, index] : std::initializer_list<std::pair<const char*, std::size_t>>{{"address", kModeAddress},
             {"bands", kModeBands}, {"resonance", kModeResonance}, {"attractor", kModeAttractor}, {"ergodic", kModeErgodic}})
        if (options.rfind(name, 0) == 0) firstMode = index;
    // The overview is a Viewer-local display product, separate from the scientific archive.
    std::string overviewKey = root.empty() || axes.size() != 1 ? std::string{}
        : fs::u8path(source).lexically_normal().generic_u8string() + '|' + view;
    SweepView cachedBounds;
    const auto cachedOverview = overviewKey.empty() ? nullptr : view == "sweep_composite"
        ? compositeOverview(status, root, overviewKey, cachedBounds, statusOnly)
        : readSweepOverview(overviewKey, cachedBounds, statusOnly);
    const bool groupActivity = view == "sweep_composite" || view == "sweep_union";
    SweepSheetCatalog activitySheets;
    if (!statusOnly) {
        try { activitySheets = readSweepSheetCatalog(root, status); }
        catch (const std::exception&) {}
    } else if (cachedOverview) {
        // A single settings lookup supplies the default depth axis before the
        // full slice catalog catches up to the first painted overview.
        try { activitySheets.axes = readSweepAxisHints(root, status); }
        catch (const std::exception&) {}
    }
    // What a window showed of this view last time stands in for what the archive has not told yet: the sweeps' names, their
    // siblings' curves, the colours of every mode and the exponents. The buttons are then all there from the first frame.
    const auto stored = overviewKey + "|colours";
    dynsyslab::core::SweepFirstFrame firstFrame;
    dynsyslab::core::SweepColourLatest latest;
    const bool restored = statusOnly && cachedOverview && readSweepFirstFrame(stored, firstFrame) && readSweepColourLatest(stored, latest);
    std::vector<std::string> curveSweeps = std::move(firstFrame.curveSweeps);
    if (statusOnly && groupActivity) addSiblingCurves(curves, root, curveSweeps);
    if (!statusOnly && groupActivity) {
        for (const auto& id : activitySheets.currentSweepIds) if (id != status.at("sweep_id").string()) curveSweeps.push_back(id);
        addSiblingCurves(curves, root, curveSweeps);
    }
    // Progressive frames from this build share one coherent job-board snapshot.
    Figure activity;
    if (statusOnly) addSweepActivitySnapshot(activity, status, root);
    else addSweepActivity(activity, status, root, groupActivity, {}, &activitySheets);
    std::shared_ptr<const SweepFigure::SweepLyapunov> lyapunov;   // from the stored labels, once they are read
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
                display.data->startupOverview = cachedOverview;
                if (cachedOverview) {
                    display.data->bounds = cachedBounds;
                    display.data->count = cachedOverview->visible;
                }
            }
            figure.sweep().sweepData = display.data;
            figure.sweep().sweepWrapPeriod = wrap;
            figure.sweep().sweepCurves = curves;
            figure.sweep().sweepLyapunov = lyapunov;
            figure.sweep().showSweepCurves = options.find("+curves") != std::string::npos;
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
            figure.sweep().sweepModes = modes;
            figure.sweep().sweepColoursPending = modes.size() < 2;   // the other colour modes follow
            figure.sweep().sweepMode = firstMode;
            figure.sweep().sweepClock = clock.marks;
            figure.sweep().sweepAccumulation = clock.accumulation;
            figure.sweep().sweepCascade = clock.cascade;
            figure.sweep().sweepConstants = options.find("+constants") != std::string::npos && (clock.cascade || !marks.empty());
            figure.sweep().sweepMarks = marks;
            if (drive) figure.sweep().sweepParameterFloor = 0.0;
            figure.sweep().sweepStripes = options.find("+clock") != std::string::npos && !clock.marks.empty();
            figure.sweep().sweepLogAxis = options.find("+log") != std::string::npos && clock.accumulation.has_value();
            figure.sweep().sweepRunsOpen = options.find("+runs") != std::string::npos;
            if (axes.size() == 1 || (axes.size() == 2 && samples > 0)) {
                figure.sweep().sweepRefinementSource = status.at("sweep_id").string();
                if (axes.size() == 2) figure.sweep().sweepRefinementSlice = value;
            }
            if (!root.empty() && !axes.empty() && !sweep.at("settings_key").string().empty())
                figure.sweep().sweepVolumeSource = std::make_shared<SweepVolumeSource>(SweepVolumeSource{
                    root, sweep.at("settings_key").string(), axes[0].at("path").string(),
                    axes[0].at("scale").number(1.0), figure.sweep().sweepRefinementSlice, wrap, component, activitySheets.axes,
                    fs::u8path(source)});
            auto& provenance = figure.sweep().sweepModes[kModeSweep];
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
            if (restored) provenance = firstFrame.sweeps;
            else if (!statusOnly && pages.size() == 1 && !overviewKey.empty() && root != fs::path{})
                dynsyslab::core::writeSweepFirstFrame(stored, {provenance, curveSweeps});
            figure.sweep().sweepRuns = activity.sweep().sweepRuns;
            figure.sweep().sweepJobs = activity.sweep().sweepJobs;
            figure.sweep().sweepQueueDatabase = activity.sweep().sweepQueueDatabase;
            figure.sweep().sweepPageEta = activity.sweep().sweepPageEta;
            figure.sweep().sweepSystemEta = activity.sweep().sweepSystemEta;
            target.figures.push_back(std::move(figure));
            ++page;
        }
        if (!samples && !loading) target.warnings.push_back("no orbit of this sweep is published yet");
    };
    SweepColourState colourState{};
    const auto colours = statusOnly ? std::vector<SweepOrbitColour>{}
        : windowSweepColours(root, overviewKey.empty() ? std::string{} : stored, refs, modes, colourState);
    if (restored) {
        for (auto& mode : latest.snapshot.modes) modes.push_back(std::move(mode));
        lyapunov = sweepLyapunovProfile(latest.coordinates, latest.snapshot.colours);
    }
    std::vector<std::size_t> nextRow(sources.size());
    for (std::size_t o = 0; o < shown.size(); ++o) {
        const auto& item = shown[o];
        const auto& colour = colours[o];
        auto& style = sources[item.source].rows[nextRow[item.source]++].style;
        style.category[1] = sweepAddressCategory(colour, 0);
        style.category[2] = colour.labelled ? colour.band : std::uint16_t{0};
        style.category[3] = colour.labelled ? colour.resonance : std::uint16_t{0};
        style.category[4] = colour.labelled ? colour.attractor : std::uint16_t{0};
        style.category[kModeErgodic] = colour.ergodic;
        style.addressBase = colour.addressBase;
        style.bands = colour.bands;
        style.shift = colour.shift;
    }
    if (!statusOnly && colourState != SweepColourState::pending) {
        std::vector<double> coordinates;
        for (const auto& ref : refs) coordinates.push_back(ref.coordinate);
        lyapunov = sweepLyapunovProfile(coordinates, colours);
    }
    if (!statusOnly) timePhase("colour labels");
    auto pages = buildSweepDisplay(sources, component, wrap, payload.warnings);
    if (!statusOnly) timePhase("sample columns");
    // The overview of an earlier session stands in until the plot has drawn the present samples.
    if (pages.size() == 1) pages.begin()->second.data->startupOverview = cachedOverview;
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
    if (source != source_) begun_ = -1.0;
    source_ = source; counter_ = counter;
    return changed;
}

bool SweepRefresh::due(double seconds, double processor, double share, double longest) {
    if (begun_ >= 0 && share > 0 && seconds - begun_ < std::min(longest, (processor - used_) / share)) return false;
    begun_ = seconds; used_ = processor;
    return true;
}

}  // namespace dsl
