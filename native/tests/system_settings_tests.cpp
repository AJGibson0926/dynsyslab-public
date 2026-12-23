// Every library system takes its default parameters, initial state and presets from its settings file
// (resources/settings/systems/<id>.json). "--dump" prints what every system and preset resolves to.
#include <dynsyslab/core/Delay.hpp>
#include <dynsyslab/core/DiscreteMaps.hpp>
#include <dynsyslab/core/IntervalMapSystems.hpp>
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/core/Lattice.hpp>
#include <dynsyslab/core/PDE.hpp>
#include <dynsyslab/core/Settings.hpp>
#include <dynsyslab/core/System.hpp>
#include <dynsyslab/core/Text.hpp>

#include <iostream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {
using namespace dynsyslab::core;

json::Value resolved(const SystemDescriptor& d, const std::string& preset) {
    SystemConfiguration request;
    request.identifier = d.identifier;
    request.preset = preset;
    SystemConfiguration c;
    std::vector<double> initial, rate;
    if (d.family == "ode") {
        const auto system = createSystem(request);
        c = system->configuration();
        initial = system->initialState();
        rate.resize(initial.size());
        system->rhsWithInput(0.0, initial.data(), 0.25, rate.data());
    } else {
        c = d.family == "lattice" ? resolveLatticeSystem(request) : d.family == "dde" ? resolveMackeyGlass(request)
          : d.family == "pde" ? resolveHeatEquation(request) : isIntervalMapSystem(d.identifier) ? resolveIntervalMapSystem(request)
          : resolveDiscreteMapSystem(request);
        initial = c.initialState;
    }
    json::Value::Object parameters, units;
    for (const auto& [name, value] : c.parameters) parameters[name] = value;
    for (const auto& [name, unit] : c.parameterUnits) units[name] = unit;
    json::Value::Array start, rates;
    for (const double v : initial) start.push_back(v);
    for (const double v : rate) rates.push_back(v);
    return json::Value::Object{{"preset", c.preset}, {"parameters", parameters}, {"units", units}, {"initial_state", start},
                               {"rate", rates}, {"fingerprint", equationsFingerprint(c)}};
}

json::Value everything() {
    json::Value::Object all;
    for (const auto& d : availableSystems()) {
        json::Value::Object entry;
        entry["family"] = d.family;
        entry["default"] = resolved(d, "");
        json::Value::Array presets;
        for (const auto& p : d.presets) {
            auto value = resolved(d, p.key);
            value.object()["key"] = p.key;
            value.object()["description"] = p.description;
            value.object()["reference"] = p.reference;
            value.object()["processing"] = p.processingJson;
            value.object()["driver"] = json::Value::Object{{"amplitude", p.driver.amplitude}, {"frequency_hz", p.driver.frequencyHz},
                                                  {"phase_radians", p.driver.phaseRadians}};
            presets.push_back(value);
        }
        entry["presets"] = presets;
        all[d.identifier] = entry;
    }
    return all;
}
void require(bool ok, const std::string& what) { if (!ok) throw std::runtime_error(what); }

void check(const json::Value& all) {
    const auto& pendulum = all.at("nonlinear_pendulum");
    const auto& p = pendulum.at("default").at("parameters");
    require(p.at("damping_n_m_s").number() == 0.75 && p.at("gravity_m_s2").number() == 2.25 && p.at("length_m").number() == 1.0
            && p.at("mass_kg").number() == 1.0, "the pendulum's defaults are those of its file");
    bool earth = false;
    for (const auto& preset : pendulum.at("presets").array())
        if (preset.at("key").string() == "earth_small_angle") earth = preset.at("parameters").at("gravity_m_s2").number() == 9.80665;
    require(earth, "a preset has its own values");
    for (const auto& [name, system] : all.object()) require(name == "gauss_map" || !system.at("default").at("parameters").object().empty(), name + " has default parameters");   // x -> 1/x mod 1 has none
    // The user's file changes only what it names.
    const auto merged = settings::merged(json::parse(R"({"a":1,"b":{"c":2,"d":3},"presets":[{"key":"x","v":1},{"key":"y","v":2}]})"),
                                         json::parse(R"({"b":{"d":4},"presets":[{"key":"y","v":5}]})"));
    require(merged.at("a").number() == 1 && merged.at("b").at("c").number() == 2 && merged.at("b").at("d").number() == 4
            && merged.at("presets").array().size() == 2 && merged.at("presets").array()[0].at("v").number() == 1
            && merged.at("presets").array()[1].at("v").number() == 5, "the user's values are laid over the installed ones");
    for (const auto& [value, text] : std::vector<std::pair<double, const char*>>{{0.3, "0.3"}, {1e-10, "1e-10"}, {-1.05, "-1.05"}, {500.0, "500"}, {0.1 + 0.2, "0.30000000000000004"}})
        require(dynsyslab::core::shortestNumber(value) == text, std::string("the shortest text of ") + text);
    bool thrown = false;
    try { (void)settings::number("sweeps", "no.such.value"); } catch (const std::runtime_error&) { thrown = true; }
    require(thrown, "a missing default is an error");
}
}  // namespace

int main(int argc, char** argv) {
    try {
        const auto all = everything();
        if (argc > 1 && std::string(argv[1]) == "--dump") std::cout << json::dump(all) << '\n';
        else check(all), std::cout << "system settings: ok, " << all.object().size() << " systems\n";
    } catch (const std::exception& error) { std::cerr << "system settings: " << error.what() << '\n'; return 1; }
}
