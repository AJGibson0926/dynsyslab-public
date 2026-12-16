// The one-dimensional maps of core/IntervalMaps.hpp as systems of the library (family "map"): their descriptors, with the
// map's formula, references and known exact facts as research, and the resolution of a requested configuration
// (defaults, ranges, initial state). Map solves iterate them (workflow MapSolve.cpp). docs/architecture/INTERVAL_MAPS.md.
#include <dynsyslab/core/IntervalMapSystems.hpp>
#include <dynsyslab/core/IntervalMaps.hpp>

#include <cmath>
#include <map>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

SystemDescriptor makeDescriptor(const IntervalMapDescriptor& map) {
    SystemDescriptor result{map.identifier, map.label, 1, "dimensionless", {"x"}, {"x"},
                            {{"default", "Standard parameters of the " + map.label}}, "map"};
    result.shortLabel = map.label;
    result.research.researchStatus = "reviewed";
    DynamicalFact rule;
    rule.id = map.identifier + "_rule";
    rule.title = map.label;
    rule.kind = "map";
    rule.statement = "x_{n+1} = f(x_n)";
    rule.formula = map.formula;
    rule.references = {map.reference};
    rule.applicable = true;
    rule.evidence = "definition";
    result.research.facts.push_back(rule);
    const IntervalMap standard(map.identifier, {});
    const auto facts = standard.facts();
    if (!facts.densityFormula.empty() || facts.lyapunov || facts.topologicalEntropy) {
        DynamicalFact known;
        known.id = map.identifier + "_ergodic";
        known.title = "Invariant measure, Lyapunov exponent and entropy at the standard parameters";
        known.kind = "ergodic";
        std::string statement;
        if (!facts.densityFormula.empty()) statement += "invariant density " + facts.densityFormula + "; ";
        if (facts.lyapunov) statement += "Lyapunov exponent " + std::to_string(*facts.lyapunov) + "; ";
        if (facts.topologicalEntropy)
            statement += "topological entropy " + (std::isinf(*facts.topologicalEntropy) ? std::string("infinite") : std::to_string(*facts.topologicalEntropy));
        known.statement = statement;
        known.formula = facts.densityFormula;
        known.references = {facts.source};
        known.applicable = true;
        known.evidence = "closed form (cited)";
        result.research.facts.push_back(known);
    }
    ResearchPaper paper;
    paper.id = map.identifier + "_reference";
    paper.title = map.reference;
    paper.findings = map.formula;
    result.research.papers.push_back(paper);
    return result;
}

std::vector<SystemDescriptor> intervalMapCatalog() {
    std::vector<SystemDescriptor> out;
    for (const auto& map : intervalMapCatalogue()) out.push_back(makeDescriptor(map));
    return out;
}

const bool registered = [] {
    registerSystemCatalogProvider(&intervalMapCatalog);
    return true;
}();

}  // namespace

bool isIntervalMapSystem(const std::string& identifier) { return isIntervalMap(identifier); }

const SystemDescriptor& intervalMapSystemDescriptor(const std::string& identifier) {
    static_cast<void>(registered);
    static const std::map<std::string, SystemDescriptor> all = [] {
        std::map<std::string, SystemDescriptor> out;
        for (const auto& map : intervalMapCatalogue()) out.emplace(map.identifier, makeDescriptor(map));
        return out;
    }();
    const auto found = all.find(identifier);
    if (found == all.end()) throw std::invalid_argument("unknown one-dimensional map: " + identifier);
    return found->second;
}

SystemConfiguration resolveIntervalMapSystem(const SystemConfiguration& requested) {
    static_cast<void>(registered);
    const auto& map = intervalMapDescriptor(requested.identifier);
    SystemConfiguration result = requested;
    if (result.preset.empty()) result.preset = "default";
    for (const auto& p : map.parameters) {
        const auto given = requested.parameters.find(p.name);
        const double value = given == requested.parameters.end() ? p.value : given->second;
        if (!std::isfinite(value) || value < p.minimum || value > p.maximum)
            throw std::invalid_argument(map.label + ": " + p.name + " must lie in [" + std::to_string(p.minimum) + ", "
                                        + std::to_string(p.maximum) + "]");
        result.parameters[p.name] = value;
        result.parameterUnits[p.name] = "dimensionless";
    }
    for (const auto& [name, value] : requested.parameters)
        if (!result.parameters.count(name)) throw std::invalid_argument(map.label + " has no parameter " + name);
    const IntervalMap built(map.identifier, result.parameters);   // validates the combination
    if (result.initialState.size() != 1) result.initialState = {map.defaultStart};
    if (result.initialState[0] < built.lower() || result.initialState[0] > built.upper())
        throw std::invalid_argument(map.label + ": the initial state must lie in [" + std::to_string(built.lower()) + ", "
                                    + std::to_string(built.upper()) + "]");
    result.equationsVersion = "dynsyslab." + map.identifier + "/1";
    return result;
}

}  // namespace dynsyslab::core
