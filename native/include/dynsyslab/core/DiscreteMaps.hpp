#pragma once
// Maps of R^d for d >= 2 as systems of the library (family "map"), beside the one-dimensional maps of IntervalMaps.hpp:
// the Henon map with its Henon-like variants (one entry; the area-preserving, orientation-preserving and variable-Jacobian
// cases are presets/parameters of it), the dissipative standard map, and the three-dimensional Henon-like family. Each
// has its formula, parameter ranges, presets with sources, and the map and Jacobian in double precision. Map solves
// iterate them (workflow MapSolve.cpp); cascade queries accept them by id (workflow MapCascadeQuery.cpp).
// Sources: Henon 1976, Commun. Math. Phys. 50:69; Chirikov 1979, Phys. Rep. 52:263; Zaslavsky 1978, Phys. Lett. A 69:145;
// Greene, MacKay, Vivaldi & Feigenbaum 1981, Physica D 3:468 (area-preserving cascades); Derrida, Gervois & Pomeau 1979,
// J. Phys. A 12:269; the 3-D family is the Henon-like family of the dominated-splitting studies (docs/architecture/DISCRETE_MAPS.md).
#include <dynsyslab/core/IntervalMaps.hpp>
#include <dynsyslab/core/System.hpp>

#include <map>
#include <string>
#include <vector>

namespace dynsyslab::core {

struct DiscreteMapPreset {
    std::string key, description;
    std::map<std::string, double> parameters;   // those that differ from the map's defaults
    std::vector<double> start;                  // standard initial state (empty: the map's)
    std::string reference;
};

struct DiscreteMapDescriptor {
    std::string identifier, label, formula;     // formula in LaTeX
    std::vector<std::string> stateNames, stateLabels;
    std::vector<IntervalMapParameter> parameters;
    std::vector<DiscreteMapPreset> presets;
    std::vector<double> defaultStart;
    double startSpread{0.5};                    // half-width of the box that spreads further default starts
    std::string reference;
    std::vector<bool> angular;                  // state components taken modulo 2 pi
};

class DiscreteMap {
public:
    DiscreteMap(std::string identifier, std::map<std::string, double> parameters);
    [[nodiscard]] std::size_t dimension() const { return dimension_; }
    [[nodiscard]] const std::string& identifier() const { return identifier_; }
    [[nodiscard]] double parameter(const std::string& name) const;
    // out = f(x); jacobian J (row major, dimension^2) = Df(x). x and out may not alias.
    void apply(const double* x, double* out) const;
    void jacobian(const double* x, double* J) const;
    // Angular components are reduced to [-pi, pi).
    void reduce(double* x) const;
private:
    std::string identifier_;
    std::map<std::string, double> parameters_;
    std::size_t dimension_{};
    std::vector<double> p_;
};

const std::vector<DiscreteMapDescriptor>& discreteMapCatalogue();
const DiscreteMapDescriptor& discreteMapDescriptor(const std::string& identifier);
bool isDiscreteMap(const std::string& identifier);

// Library-system side (DiscreteMapSystems.cpp).
[[nodiscard]] const SystemDescriptor& discreteMapSystemDescriptor(const std::string& identifier);
// Applies the preset, then the requested parameters; checks ranges; default start; sets the equations version.
[[nodiscard]] SystemConfiguration resolveDiscreteMapSystem(const SystemConfiguration& requested);

}  // namespace dynsyslab::core
