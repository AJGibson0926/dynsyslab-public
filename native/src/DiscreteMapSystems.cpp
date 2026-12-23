// The maps of core/DiscreteMaps.hpp as library systems of family "map": descriptors (formula, parameters and the presets with
// their sources as research), and resolution of a requested configuration (preset, then parameters, ranges, start state).
#include <dynsyslab/core/DiscreteMaps.hpp>

#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

SystemDescriptor makeDescriptor(const DiscreteMapDescriptor& map) {
    PresetDescriptor standard;
    standard.key = "default";
    standard.description = "Standard parameters of the " + map.label;
    SystemDescriptor result{map.identifier, map.label, map.stateNames.size(), "dimensionless", map.stateNames, map.stateLabels,
                            {standard}, "map"};
    for (const auto& p : map.presets) {
        PresetDescriptor preset;
        preset.key = p.key;
        preset.description = p.description;
        preset.reference = p.reference;
        result.presets.push_back(preset);
    }
    result.shortLabel = map.label;
    result.research.researchStatus = "reviewed";
    DynamicalFact rule;
    rule.id = map.identifier + "_rule";
    rule.title = map.label;
    rule.kind = "map";
    rule.statement = "z_{n+1} = f(z_n)";
    rule.formula = map.formula;
    rule.references = {map.reference};
    rule.applicable = true;
    rule.evidence = "definition";
    result.research.facts.push_back(rule);
    for (const auto& p : map.presets) {
        ResearchPaper paper;
        paper.id = map.identifier + "_" + p.key;
        paper.title = p.reference;
        paper.findings = p.description;
        result.research.papers.push_back(paper);
    }
    return result;
}

std::vector<SystemDescriptor> discreteMapCatalog() {
    std::vector<SystemDescriptor> out;
    for (const auto& map : discreteMapCatalogue()) out.push_back(makeDescriptor(map));
    return out;
}

const bool registered = [] {
    registerSystemCatalogProvider(&discreteMapCatalog);
    return true;
}();

}  // namespace

const SystemDescriptor& discreteMapSystemDescriptor(const std::string& identifier) {
    static_cast<void>(registered);
    static const std::vector<SystemDescriptor> all = discreteMapCatalog();
    for (const auto& d : all) if (d.identifier == identifier) return d;
    throw std::invalid_argument("unknown map: " + identifier);
}

SystemConfiguration resolveDiscreteMapSystem(const SystemConfiguration& requested) {
    static_cast<void>(registered);
    const auto& map = discreteMapDescriptor(requested.identifier);
    SystemConfiguration result = requested;
    if (result.preset.empty()) result.preset = "default";
    const DiscreteMapPreset* preset = nullptr;
    if (result.preset != "default") {
        for (const auto& p : map.presets) if (p.key == result.preset) preset = &p;
        if (!preset) throw std::invalid_argument(map.label + " has no preset " + result.preset);
    }
    for (const auto& p : map.parameters) {
        double value = p.value;
        if (preset) if (const auto f = preset->parameters.find(p.name); f != preset->parameters.end()) value = f->second;
        if (const auto f = requested.parameters.find(p.name); f != requested.parameters.end()) value = f->second;
        if (!std::isfinite(value) || value < p.minimum || value > p.maximum)
            throw std::invalid_argument(map.label + ": " + p.name + " must lie in [" + std::to_string(p.minimum) + ", "
                                        + std::to_string(p.maximum) + "]");
        result.parameters[p.name] = value;
        result.parameterUnits[p.name] = "dimensionless";
    }
    for (const auto& [name, value] : requested.parameters)
        if (!result.parameters.count(name)) throw std::invalid_argument(map.label + " has no parameter " + name);
    if (result.initialState.size() != map.stateNames.size())
        result.initialState = preset && !preset->start.empty() ? preset->start : map.defaultStart;
    for (const double v : result.initialState)
        if (!std::isfinite(v)) throw std::invalid_argument(map.label + ": the initial state must be finite");
    result.equationsVersion = "dynsyslab." + map.identifier + "/1";
    return result;
}

}  // namespace dynsyslab::core
