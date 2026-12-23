#include "TorusSectionData.hpp"

#include <dynsyslab/core/Settings.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dsl {
namespace {

constexpr double kTau = 6.283185307179586;

SectionGrid readGrid(const dynsyslab::core::json::Value& value, const std::vector<std::size_t>& angles, double wrap) {
    SectionGrid grid;
    grid.phases = static_cast<std::size_t>(value.at("phases").number());
    grid.dimension = static_cast<std::size_t>(value.at("dimension").number());
    grid.angles = angles;
    grid.wrap = wrap;
    const auto& states = value.at("states").array();
    grid.states.reserve(states.size());
    for (const auto& v : states) grid.states.push_back(v.number());
    if (!grid.valid()) throw std::runtime_error("The section grid of the trajectory is malformed.");
    return grid;
}

}  // namespace

std::shared_ptr<TorusDisplay> torusDisplay() {
    const auto on = [](const char* name) { return dynsyslab::core::settings::flag("torus-sections", std::string("display.") + name); };
    auto display = std::make_shared<TorusDisplay>();
    display->all = on("all_attractors");
    display->unstable = on("unstable_orbits");
    display->directions = on("directions");
    display->phases = on("all_phases");
    display->bifurcations = on("bifurcations");
    display->basins = on("basins");
    return display;
}

double TorusSectionData::fraction(double driveAngle) const {
    const double f = (driveAngle - drivePhase) / kTau;
    return f - std::floor(f);
}

double TorusSectionData::angleOf(double fractionOfPeriod) const { return drivePhase + kTau * fractionOfPeriod; }

Plot3DPoint TorusSectionData::onTorus(double stateValue, double driveAngle) const {
    const double theta = kTau * (stateValue - wrap * std::round(stateValue / wrap)) / wrap;
    const double radius = majorRadius + minorRadius * std::cos(theta);
    return {radius * std::cos(driveAngle), radius * std::sin(driveAngle), minorRadius * std::sin(theta)};
}

std::vector<Plot3DPoint> TorusSectionData::torusSection(std::size_t attractor, double driveAngle, std::size_t count) const {
    std::vector<Plot3DPoint> out;
    if (attractor >= attractors.size()) return out;
    const auto section = attractors[attractor].grid.section(fraction(driveAngle));
    const auto first = section.size() > count ? section.size() - count : 0;
    for (auto i = first; i < section.size(); ++i) out.push_back(onTorus(section[i][component], driveAngle));
    return out;
}

std::vector<Plot3DPoint> TorusSectionData::orbitTorusPoints(const Orbit& orbit, double driveAngle) const {
    std::vector<Plot3DPoint> out;
    for (const auto& state : orbit.loop.section(fraction(driveAngle))) out.push_back(onTorus(state[component], driveAngle));
    return out;
}

std::vector<double> TorusSectionData::ordinates(const SectionGrid& grid) const {
    std::vector<double> out;
    for (const auto& state : grid.section(0)) out.push_back(state[component]);
    return out;
}

std::pair<double, double> TorusSectionData::rateRange() const {
    double low = 1e300, high = -1e300;
    const auto rate = rateComponent();
    const auto take = [&](const SectionGrid& grid) {
        const auto count = grid.states.size() / grid.dimension;
        for (std::size_t i = 0; i < count; ++i) {
            const double v = grid.states[i * grid.dimension + rate];
            low = std::min(low, v);
            high = std::max(high, v);
        }
    };
    for (const auto& a : attractors) if (drawn(a)) take(a.grid);
    for (const auto& o : orbits) if (drawn(o)) take(o.loop);
    if (!(low < high)) { low = -1; high = 1; }
    return {low, high};
}

std::shared_ptr<TorusSectionData> parseTorusSections(const dynsyslab::core::json::Value& document) {
    if (document.at("contract").string("") != "dynsyslab.torus-sections/1")
        throw std::runtime_error("The installed solver does not return the torus sections contract; reinstall DynSysLab.");
    auto data = std::make_shared<TorusSectionData>();
    data->parameter = document.at("parameter").number();
    data->wrap = document.at("wrap").number();
    data->drivePhase = document.at("drive_phase").number(0.0);
    data->majorRadius = document.at("major_radius").number();
    data->minorRadius = document.at("minor_radius").number();
    data->component = static_cast<std::size_t>(document.at("component").number());
    data->dimension = static_cast<std::size_t>(document.at("dimension").number());
    data->hasAll = document.at("coexisting").boolean(true);
    data->hasUnstable = document.at("search").boolean(true);
    {
        const auto& found = document.at("basins");
        const bool drawn = !found.at("labels").isNull();
        data->hasBasins = found.isNull() || drawn;   // null: asked for, and this system has none; false: not asked for
        if (drawn) {
            auto& b = data->basins;
            b.columns = std::size_t(found.at("columns").number()); b.rows = std::size_t(found.at("rows").number());
            b.low = found.at("low").number(); b.high = found.at("high").number();
            for (const auto& label : found.at("labels").array()) b.labels.push_back(int(label.number(-1)));
            if (b.labels.size() != b.columns * b.rows || !(b.high > b.low)) throw std::runtime_error("The basin map is malformed.");
        }
    }
    if (const auto& found = document.at("bifurcations"); !found.isNull()) {
        data->hasBifurcations = true;
        for (const auto& b : found.array()) {
            TorusSectionData::Bifurcation item{b.at("kind").string(), b.at("parameter").number(), std::size_t(b.at("period").number()), {}};
            for (const auto& v : b.at("ordinates").array()) item.ordinates.push_back(v.number());
            data->bifurcations.push_back(std::move(item));
        }
    }
    const std::vector<std::size_t> angles{data->component};
    // A curve on the torus: the flow sampled 4 times finer than the grid and joined by the grid's own cubic.
    const auto curveOf = [&](const SectionGrid& grid, double first, double last) {
        std::vector<Plot3DPoint> curve;
        const std::size_t steps = static_cast<std::size_t>(std::ceil((last - first) * double(data->curveSamplesPerPeriod(grid))));
        curve.reserve(steps + 1);
        for (std::size_t i = 0; i <= steps; ++i) {
            const double time = first + (last - first) * double(i) / double(std::max<std::size_t>(steps, 1));
            curve.push_back(data->onTorus(grid.stateAt(time)[data->component], data->angleOf(time)));
        }
        return curve;
    };
    for (const auto& a : document.at("attractors").array()) {
        TorusSectionData::Attractor attractor;
        attractor.selected = a.at("selected").boolean(false);
        attractor.period = static_cast<std::size_t>(a.at("period").number(0.0));
        attractor.grid = readGrid(a.at("grid"), angles, data->wrap);
        const double last = double(attractor.grid.periods());
        attractor.curve = curveOf(attractor.grid, std::max(0.0, last - 24.0), last);
        data->attractors.push_back(std::move(attractor));
    }
    for (const auto& o : document.at("orbits").array()) {
        TorusSectionData::Orbit orbit;
        orbit.period = static_cast<std::size_t>(o.at("period").number());
        orbit.stability = o.at("stability").string("");
        orbit.critical = o.at("critical").string("");
        orbit.instability = o.at("instability").string("");
        orbit.attractor = o.at("attractor").boolean(false);
        orbit.selected = o.at("selected").boolean(false);
        orbit.partner = o.at("partner").boolean(false);
        for (const auto& m : o.at("multipliers").array())
            orbit.multipliers.emplace_back(m.array().at(0).number(), m.array().at(1).number());
        orbit.loop = readGrid(o.at("loop"), angles, data->wrap);
        orbit.curve = curveOf(orbit.loop, 0.0, double(orbit.loop.periods()));
        for (const auto& d : o.at("directions").array())
            orbit.directions.push_back({d.at("multiplier").number(), readGrid(d.at("field"), {}, data->wrap)});
        data->orbits.push_back(std::move(orbit));
    }
    return data;
}

}  // namespace dsl
