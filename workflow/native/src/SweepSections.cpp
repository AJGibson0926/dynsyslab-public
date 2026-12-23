// The torus view of one point of a bifurcation sweep: the attractor the point lies on (and, when asked, the coexisting ones) of
// the driven system at the point's parameter, sampled on a grid of drive phases, and its periodic orbits with their Floquet
// multipliers. Contract "dynsyslab.torus-sections/1" (docs/architecture/TORUS_SECTIONS.md). Methods: core/TorusSections.hpp
// (Kuznetsov, Elements of Applied Bifurcation Theory, 3rd ed.; Parker & Chua, Practical Numerical Algorithms for Chaotic
// Systems, 1989; Feigenbaum 1978, J. Stat. Phys. 19:25). What is computed is stored with the sweep and read back.
#include <dynsyslab/workflow/Solve.hpp>
#include <dynsyslab/workflow/Sweep.hpp>

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/AttractorCensus.hpp>
#include <dynsyslab/core/OrbitBranches.hpp>
#include <dynsyslab/core/Settings.hpp>
#include <dynsyslab/core/SweepResults.hpp>
#include <dynsyslab/core/TorusSections.hpp>

#include "SolveSettings.hpp"
#include "SweepDesign.hpp"
#include "SweepPointJob.hpp"
#include "SweepSeeds.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <optional>
#include <stdexcept>
#include <thread>

namespace dynsyslab::workflow {
namespace {

namespace fs = std::filesystem;
std::size_t setting(const char* name) { return static_cast<std::size_t>(core::settings::number("torus-sections", std::string("solver.") + name)); }
constexpr std::size_t kOrbitPeriods = 24;   // a periodic attractor repeats: more periods say nothing new

double angleGap(double a, double b, double wrap) { return std::abs(a - b - wrap * std::round((a - b) / wrap)); }

json::Value::Array numbers(const std::vector<double>& values) {
    json::Value::Array out;
    out.reserve(values.size());
    for (const double v : values) out.emplace_back(v);
    return out;
}

json::Value gridJson(const core::SectionGrid& grid) {
    return json::Value::Object{{"phases", double(grid.phases)}, {"dimension", double(grid.dimension)},
                               {"periods", double(grid.periods())}, {"states", numbers(grid.states)}};
}

struct Attractor { core::SectionGrid grid; std::vector<std::vector<double>> section; std::optional<core::ForcedOrbit> orbit;
    std::size_t seed{}; bool shown{}; };   // its start, and whether the diagram has it in this very column

class Point {
public:
    Point(const core::ODESystem& system, const core::SinusoidalDriver& driver, core::StroboscopicSettings settings,
          std::size_t periods, std::size_t phases, double wrap, std::size_t component)
        : system_(system), driver_(driver), settings_(std::move(settings)), periods_(periods), phases_(phases), wrap_(wrap),
          component_(component) {}

    double gap(const std::vector<double>& a, const std::vector<double>& b) const {
        double sum = 0;
        for (std::size_t i = 0; i < a.size(); ++i) {
            const double d = i == component_ ? angleGap(a[i], b[i], wrap_) : a[i] - b[i];
            sum += d * d;
        }
        return std::sqrt(sum);
    }
    double gap(const std::vector<double>& a, const Attractor& b) const {
        double best = std::numeric_limits<double>::infinity();
        for (const auto& q : b.section) best = std::min(best, gap(a, q));
        return best;
    }
    Attractor settle(const std::vector<double>& start, std::size_t settlePeriods) const {
        auto settled = core::settleAttractor(system_, driver_, settings_, start, settlePeriods, setting("longest_attractor_period"), wrap_);
        Attractor out;
        out.grid = settled.orbit
            ? core::recordOrbitGrid(system_, driver_, settings_, *settled.orbit, std::min(periods_, kOrbitPeriods), phases_, wrap_)
            : core::recordSectionGrid(system_, driver_, settings_, settled.state, 0, periods_, phases_, wrap_);
        out.section = out.grid.section(0.0);
        out.orbit = std::move(settled.orbit);
        return out;
    }
    // Two periodic ones share a point; two chaotic ones (finite clouds) lie over each other.
    bool same(const Attractor& a, const Attractor& b) const {
        if (a.orbit.has_value() != b.orbit.has_value()) return false;
        if (a.orbit) return core::sameForcedOrbit(*a.orbit, *b.orbit, settings_, wrap_);
        const auto cloud = [&](const Attractor& x, std::vector<double>& states) {
            for (const auto& p : x.section) states.insert(states.end(), p.begin(), p.end());
            return detail::sectionCloud(states.data(), x.section.size(), x.grid.dimension, component_, wrap_);
        };
        std::vector<double> p, q;
        return detail::sameCloud(cloud(a, p), cloud(b, q), component_, wrap_, 0);
    }

    // An orbit without a period that lies along a stable one and comes no further from it is still on its way there: at a
    // fold, pitchfork or flip the distance falls only like a power of the number of periods, not geometrically.
    bool closingIn(const Attractor& irregular, const Attractor& sink) const {
        if (irregular.orbit || !sink.orbit || irregular.section.empty()) return false;
        return gap(irregular.section.back(), sink) <= gap(irregular.section.front(), sink) + 1e-9
            && std::all_of(irregular.section.begin(), irregular.section.end(), [&](const auto& p) { return gap(p, sink) < 1e-2; });
    }

    // A stable orbit cannot lie inside another attractor: an irregular set around it is a long transient towards it.
    bool inside(const Attractor& sink, const Attractor& irregular) const {
        if (!sink.orbit || irregular.orbit) return false;
        double extent = 0;
        for (const auto& q : irregular.section) extent = std::max(extent, gap(q, irregular.section.back()));
        return std::all_of(sink.section.begin(), sink.section.end(), [&](const auto& p) { return gap(p, irregular) < 0.05 * extent; });
    }

private:
    const core::ODESystem& system_;
    const core::SinusoidalDriver& driver_;
    core::StroboscopicSettings settings_;
    std::size_t periods_, phases_;
    double wrap_;
    std::size_t component_;
};

// Written with the sweep, outside the archive index (core/SweepResults.hpp), as an ordinary solution archive: `time`, `values`
// (one row per time) and `metadata_json` with the job that repeats it. `sections_json` is this contract's reply.
void store(const fs::path& path, const json::Value& reply, const Attractor& selected, const json::Value& job,
           const std::vector<double>& start, double period) {
    const auto& grid = selected.grid;
    const std::size_t rows = grid.states.size() / grid.dimension;
    std::vector<double> time(rows);
    for (std::size_t i = 0; i < rows; ++i) time[i] = period * double(i) / double(grid.phases);
    auto resolved = job;
    json::Value::Array initial;
    for (std::size_t i = 0; i < grid.dimension; ++i) initial.emplace_back(grid.states[i]);
    resolved.at("initial_conditions") = json::Value::Object{{"mode", "explicit"}, {"count", 1.0},
        {"values", json::Value::Array{json::Value(std::move(initial))}}};
    for (const auto* field : {"output_times", "transient_cycles", "retained_cycles", "samples_per_cycle", "cycle_frequency_hz",
                              "retained_start"}) resolved.at("time").object().erase(field);
    resolved.at("time").at("start") = 0.0;
    resolved.at("time").at("stop") = time.back();
    resolved.at("time").at("output_step") = period / double(grid.phases);
    core::NpzRecord record;
    record.arrays["time"] = core::NpyArray::fromDoubles({rows}, time);
    record.arrays["values"] = core::NpyArray::fromDoubles({rows, grid.dimension}, grid.states);
    record.arrays["sections_json"] = core::NpyArray::fromString(json::dump(reply));
    record.arrays["metadata_json"] = core::NpyArray::fromString(json::dump(json::Value(json::Value::Object{
        {"method", "torus_sections"}, {"contract", reply.at("contract")}, {"parameter", reply.at("parameter")},
        {"settled_from", numbers(start)}, {"run_provenance", json::Value::Object{{"resolved_job", resolved}}}})));
    std::error_code error;
    if (fs::exists(path, error)) return;
    fs::create_directories(path.parent_path());
    core::writeNpzAtomic(path, record);
}

// The attractor whose section passes nearest to the picked value comes first and is marked, with its orbit.
void selectPicked(json::Value& reply, double picked, double wrap, std::size_t component) {
    auto& attractors = reply.at("attractors").array();
    const auto sections = [](const json::Value& grid) {   // the states at the sweep's own drive phase
        const auto n = std::size_t(grid.at("dimension").number()), stride = std::size_t(grid.at("phases").number()) * n;
        const auto& states = grid.at("states").array();
        std::vector<std::vector<double>> out;
        for (std::size_t at = 0; at + stride < states.size(); at += stride) {
            out.emplace_back();
            for (std::size_t i = 0; i < n; ++i) out.back().push_back(states[at + i].number());
        }
        return out;
    };
    double best = std::numeric_limits<double>::infinity();
    std::size_t chosen = 0;
    for (std::size_t i = 0; i < attractors.size(); ++i)
        for (const auto& p : sections(attractors[i].at("grid")))
            if (const double gap = angleGap(p[component], picked, wrap); gap < best) { best = gap; chosen = i; }
    std::rotate(attractors.begin(), attractors.begin() + std::ptrdiff_t(chosen), attractors.begin() + std::ptrdiff_t(chosen) + 1);
    for (std::size_t i = 0; i < attractors.size(); ++i) attractors[i].at("selected") = i == 0;
    const auto own = sections(attractors.front().at("grid"));
    for (auto& orbit : reply.at("orbits").array()) {
        bool selected = orbit.at("period").number() == attractors.front().at("period").number();
        if (selected) {
            const auto start = sections(orbit.at("loop")).front();
            selected = std::any_of(own.begin(), own.end(), [&](const auto& p) {
                double sum = 0;
                for (std::size_t i = 0; i < p.size(); ++i) sum += std::pow(i == component ? angleGap(p[i], start[i], wrap) : p[i] - start[i], 2);
                return std::sqrt(sum) < 1e-5;
            });
        }
        orbit.at("selected") = selected;
    }
}

// Where the periodic attractors flip, fold or fork as the swept parameter changes, and the orbits at this parameter that they
// are tied to there (core/OrbitBranches.hpp).
void nearbyBifurcations(const detail::SweepPointJob& point, const core::StroboscopicSettings& settings, double parameter,
                        const std::vector<Attractor>& attractors, std::vector<core::OrbitBifurcation>& events, std::vector<core::ForcedOrbit>& partners) {
    const auto family = detail::pointFamily(point);
    core::OrbitBranchOptions options;
    options.window = core::settings::number("torus-sections", "bifurcations.window") * point.span;
    options.maxPeriod = setting("longest_attractor_period");
    options.wrap = point.wrap;
    if (!(options.window > 0)) return;
    std::size_t followed = 0;
    const auto most = static_cast<std::size_t>(core::settings::number("torus-sections", "bifurcations.attractors"));
    for (const auto& attractor : attractors) {
        if (!attractor.orbit || followed++ >= most) continue;
        try {
            auto found = core::orbitBranches(family, settings, *attractor.orbit, parameter, options);
            for (auto& event : found.bifurcations)
                if (std::none_of(events.begin(), events.end(), [&](const auto& known) { return known.kind == event.kind
                        && known.orbit.period == event.orbit.period && std::abs(known.parameter - event.parameter) < 1e-6 * options.window
                        && core::sameForcedOrbit(known.orbit, event.orbit, settings, point.wrap, 1e-7); })) events.push_back(std::move(event));
            for (auto& partner : found.partners) partners.push_back(std::move(partner));   // sectionOrbits keeps each once
        } catch (const std::exception&) {}      // the orbits themselves are shown all the same
    }
    std::sort(events.begin(), events.end(), [](const auto& a, const auto& b) { return a.parameter < b.parameter; });
}

// A grid over the section: the angle over one turn, the rate over the range of the attractors at every phase (what the pane shows) and
// a little beyond it.
struct StateGrid {
    std::size_t columns{}, rows{};
    double low{}, high{};
    std::vector<std::vector<double>> states;
};
StateGrid stateGrid(const std::vector<Attractor>& attractors, double wrap, std::size_t component, std::size_t columns, std::size_t rows) {
    StateGrid out{columns, rows, std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity(), {}};
    const std::size_t rate = 1 - component;
    for (const auto& a : attractors) for (std::size_t i = rate; i < a.grid.states.size(); i += a.grid.dimension) { out.low = std::min(out.low, a.grid.states[i]); out.high = std::max(out.high, a.grid.states[i]); }
    const double reach = std::max(1.0, out.high - out.low) * core::settings::number("torus-sections", "basins.beyond");
    out.low -= reach; out.high += reach;
    out.states.reserve(columns * rows);
    for (std::size_t j = 0; j < rows; ++j)
        for (std::size_t i = 0; i < columns; ++i) {
            std::vector<double> state(2);
            state[component] = -wrap / 2 + wrap * (double(i) + 0.5) / double(columns);
            state[rate] = out.low + (out.high - out.low) * (double(j) + 0.5) / double(rows);
            out.states.push_back(std::move(state));
        }
    return out;
}

bool hasBasins(const core::ODESystem& system, double wrap) {
    return system.descriptor().stateDimension == 2 && std::abs(wrap - 6.283185307179586) < 1e-9 && core::supportsTaylorPeriodMap(system);
}

core::EntryTimes entries(const core::ODESystem& system, const core::SinusoidalDriver& driver, const std::vector<Attractor>& attractors,
                         std::size_t component, const std::vector<std::vector<double>>& starts) {
    std::vector<core::Attractor> known;
    for (const auto& a : attractors) known.push_back({a.orbit ? "periodic" : "chaotic", a.orbit ? a.orbit->period : 0, a.section, {}, 0});
    core::TaylorSettings settings;
    settings.angles = {component};
    const core::TaylorPeriodMap map(system, driver, settings);
    core::EntryOptions entry;
    entry.radius = core::settings::number("torus-sections", "basins.radius");
    entry.maxPeriods = std::size_t(core::settings::number("torus-sections", "basins.longest"));
    entry.threads = std::max(1u, std::thread::hardware_concurrency() / 2);
    return core::attractorEntryTimes(map, known, starts, entry);
}

// Which attractor each state of a grid settles on (core/AttractorCensus.hpp); -1: not settled in time. Null when the period map
// is not available.
json::Value basinsJson(const core::ODESystem& system, const core::SinusoidalDriver& driver, const std::vector<Attractor>& attractors,
                       double wrap, std::size_t component) {
    if (!hasBasins(system, wrap)) return {};
    const auto grid = stateGrid(attractors, wrap, component, std::size_t(core::settings::number("torus-sections", "basins.columns")),
                                std::size_t(core::settings::number("torus-sections", "basins.rows")));
    const auto found = entries(system, driver, attractors, component, grid.states);
    json::Value::Array labels;
    labels.reserve(found.label.size());
    for (const int label : found.label) labels.emplace_back(double(label));
    return json::Value::Object{{"columns", double(grid.columns)}, {"rows", double(grid.rows)}, {"low", grid.low}, {"high", grid.high}, {"labels", std::move(labels)}};
}

}  // namespace

json::Value sweepTorusSections(const fs::path& archiveRoot, const json::Value& request) {
    const double parameter = request.at("parameter").number(std::numeric_limits<double>::quiet_NaN());
    const double picked = request.at("ordinate").number(std::numeric_limits<double>::quiet_NaN());
    const auto point = detail::sweepPointJob(archiveRoot, request);
    const auto configuration = detail::jobSystemConfiguration(point.job);
    const auto system = core::createSystem(configuration);
    const auto dimension = system->descriptor().stateDimension;
    const auto driver = configuration.driver;
    if (!(driver.frequencyHz > 0)) throw std::invalid_argument("The torus view needs a periodic driver with positive frequency.");
    if (point.component >= dimension) throw std::invalid_argument("The plotted component is not a state component.");
    core::StroboscopicSettings settings;
    settings.angles = {point.component};
    const std::size_t periods = std::clamp<std::size_t>(std::size_t(request.at("periods").number(double(setting("periods")))), 4, 2000);
    const std::size_t phases = std::clamp<std::size_t>(std::size_t(request.at("phases").number(double(setting("phases")))), 32, 256);
    settings.stepsPerPeriod = 256;
    if (settings.stepsPerPeriod % phases) throw std::invalid_argument("phases must divide 256");
    const bool search = request.at("search").boolean(true), basins = request.at("basins").boolean(false),
        coexisting = basins || request.at("coexisting").boolean(true);
    const bool bifurcations = request.at("bifurcations").boolean(false);

    // Starts: one archived orbit for each attractor the diagram shows around this parameter, or the initial condition.
    auto seeds = detail::sweepSeeds(archiveRoot, point, parameter, picked, request.at("slice"), dimension);
    if (!coexisting && !seeds.empty()) {   // the picked one alone, and what is near it if its start fails
        const auto cost = [&](const auto& seed) { return seed.gap / point.wrap + 12.5 * seed.distance / std::max(point.span, 1e-300); };
        std::stable_sort(seeds.begin(), seeds.end(), [&](const auto& a, const auto& b) { return cost(a) < cost(b); });
    }
    const bool archived = !seeds.empty();
    if (!archived) {
        const auto initial = resolveOdeInitialConditions(point.job);
        if (initial.values.empty() || !initial.trajectoryCount)
            throw std::runtime_error("No initial state is available for the selected parameters.");
        seeds.push_back({{initial.values.begin(), initial.values.begin() + std::ptrdiff_t(dimension)}, {}, 0.0, 0.0});
    }

    // Stored under what determines it: the system at this parameter, the archived orbits it starts from, and what was asked. With
    // every attractor asked for the picked value is no part of it: all points of one parameter share the stored result.
    const auto& job = point.job;
    json::Value::Array starts;
    for (const auto& seed : seeds) {
        starts.emplace_back(json::Value::Array{seed.orbit, numbers(seed.state)});
        if (!coexisting) break;
    }
    const auto key = detail::sweepHash(json::Value::Array{"torus-sections/1.6", job, parameter,
        std::move(starts), double(periods), double(phases), search, coexisting, bifurcations, basins});
    const auto file = core::sweepDirectory(archiveRoot, point.sweepId) / "trajectories" / (key + ".npz");
    const auto finish = [&](json::Value reply, bool reused) {
        reply.at("archive") = file.generic_u8string();
        reply.at("reused") = reused;
        selectPicked(reply, picked, point.wrap, point.component);
        return reply;
    };
    if (std::error_code error; fs::is_regular_file(file, error))
        try { return finish(json::parse(core::readNpz(file).at("sections_json").string()), true); }
        catch (const std::exception&) {}   // unreadable: computed again

    const Point solve(*system, driver, settings, periods, phases, point.wrap, point.component);
    std::vector<Attractor> attractors;     // the picked one first
    for (std::size_t k = 0; k < seeds.size() && attractors.size() < 16; ++k) {
        if (!attractors.empty() && !coexisting) break;
        if (std::any_of(attractors.begin(), attractors.end(), [&](const auto& a) { return a.orbit && solve.gap(seeds[k].state, a) < 1e-6; }))
            continue;
        try {
            // An archived chaotic orbit of this very column is on its attractor already; one that nearly repeats may be closing in.
            const auto& seed = seeds[k];
            const bool settled = archived && !seed.recurring && seed.distance <= 1e-5 * point.span;
            auto found = solve.settle(seed.state, !archived ? 640 : seed.recurring ? 320 : settled ? 0 : 64);
            if (!attractors.empty() && !seed.near && seed.recurring && !found.orbit) continue;   // its orbit does not reach this parameter
            if (std::any_of(attractors.begin(), attractors.end(), [&](const auto& a) { return solve.same(found, a); })) continue;
            found.seed = k;
            found.shown = settled;
            attractors.push_back(std::move(found));
        } catch (const std::exception&) {}   // a start that left the validity domain
    }
    std::vector<char> transient(attractors.size());
    for (std::size_t i = 0; i < attractors.size(); ++i)
        transient[i] = std::any_of(attractors.begin(), attractors.end(), [&](const auto& b) {
            return solve.closingIn(attractors[i], b) || (!attractors[i].shown && solve.inside(b, attractors[i])); });
    std::size_t kept = 0;
    for (std::size_t i = 0; i < attractors.size(); ++i)
        if (!transient[i]) { if (kept != i) attractors[kept] = std::move(attractors[i]); ++kept; }
    attractors.resize(kept);
    if (attractors.empty()) throw std::runtime_error("The solver produced no trajectory for the selected parameter.");
    // A state of a coarse grid that settles on none of them is on its way to one the diagram does not have, such as a mirror image
    // that no start reached.
    for (int round = 0; basins && hasBasins(*system, point.wrap) && round < 8 && attractors.size() < 16; ++round) {
        const auto coarse = stateGrid(attractors, point.wrap, point.component, 24, 16).states;
        const auto reached = entries(*system, driver, attractors, point.component, coarse).label;
        bool added = false;
        std::size_t tried = 0;
        for (std::size_t i = 0; i < reached.size() && !added && tried < 4; ++i) {
            if (reached[i] >= 0) continue;
            ++tried;
            try {
                auto found = solve.settle(coarse[i], 640);
                if (std::any_of(attractors.begin(), attractors.end(), [&](const auto& a) { return solve.same(found, a) || solve.closingIn(found, a) || solve.inside(a, found); }))
                    continue;
                found.seed = seeds.size();
                seeds.push_back({coarse[i], {}, 0.0, 0.0});
                attractors.push_back(std::move(found));
                added = true;
            } catch (const std::exception&) {}
        }
        if (!added) break;
    }

    core::SectionOrbitOptions options;
    options.wrap = point.wrap;
    options.phases = phases;
    options.search = search;
    options.settlePeriods = 64;
    options.maxAttractorPeriod = setting("longest_attractor_period");
    options.maxSearchPeriod = setting("longest_unstable_period");
    options.seedAngles = setting("seed_angles");
    options.seedRates = setting("seed_rates");
    std::vector<std::vector<double>> aperiodic;   // their extent sets the search box
    for (const auto& a : attractors) if (a.orbit) options.known.push_back(*a.orbit); else if (search) aperiodic.push_back(a.section.back());
    std::vector<core::OrbitBifurcation> events;
    if (bifurcations) nearbyBifurcations(point, settings, parameter, attractors, events, options.partners);
    const auto orbits = core::sectionOrbits(*system, driver, settings, aperiodic, options);

    json::Value::Array attractorJson, orbitJson;
    for (std::size_t i = 0; i < attractors.size(); ++i)
        attractorJson.emplace_back(json::Value::Object{{"selected", i == 0}, {"grid", gridJson(attractors[i].grid)},
            {"period", attractors[i].orbit ? double(attractors[i].orbit->period) : 0.0},
            {"start", json::Value::Object{{"orbit", seeds[attractors[i].seed].orbit}, {"distance", seeds[attractors[i].seed].distance},
                {"lines", double(seeds[attractors[i].seed].lines)}}}});
    for (const auto& orbit : orbits) {
        json::Value::Array multipliers, directions;
        for (const auto& m : orbit.orbit.multipliers) multipliers.emplace_back(json::Value::Array{m.real(), m.imag()});
        for (const auto& d : orbit.directions)
            directions.emplace_back(json::Value::Object{{"multiplier", d.multiplier}, {"field", gridJson(d.field)}});
        orbitJson.emplace_back(json::Value::Object{{"period", double(orbit.orbit.period)}, {"stability", orbit.stability},
            {"critical", orbit.critical}, {"instability", orbit.instability}, {"attractor", orbit.attractor}, {"partner", orbit.partner}, {"selected", false},
            {"multipliers", std::move(multipliers)}, {"loop", gridJson(orbit.loop)}, {"directions", std::move(directions)}});
    }
    json::Value::Array eventJson;
    for (const auto& event : events) {
        json::Value::Array ordinates;
        for (const auto& x : event.orbit.points) ordinates.emplace_back(x[point.component]);
        eventJson.emplace_back(json::Value::Object{{"kind", event.kind}, {"parameter", event.parameter},
            {"period", double(event.orbit.period)}, {"ordinates", std::move(ordinates)}});
    }
    const auto& drive = job.at("system").at("driver");
    const json::Value reply = json::Value::Object{{"contract", "dynsyslab.torus-sections/1"}, {"parameter", parameter},
        {"period", 1.0 / driver.frequencyHz}, {"drive_phase", drive.at("phase_rad").number(drive.at("phase_radians").number(0.0))},
        {"wrap", point.wrap}, {"component", double(point.component)}, {"dimension", double(dimension)}, {"phases", double(phases)},
        {"major_radius", 2.4}, {"minor_radius", 0.75}, {"coexisting", coexisting}, {"search", search},
        {"bifurcations", bifurcations ? json::Value(std::move(eventJson)) : json::Value{}},
        {"basins", basins ? basinsJson(*system, driver, attractors, point.wrap, point.component) : json::Value(false)},
        {"attractors", std::move(attractorJson)}, {"orbits", std::move(orbitJson)}};
    store(file, reply, attractors.front(), job, seeds[attractors.front().seed].state, 1.0 / driver.frequencyHz);
    return finish(reply, false);
}

}  // namespace dynsyslab::workflow
