// Planar and three-dimensional maps of the library (core/DiscreteMaps.hpp): catalogue, maps and Jacobians.
// Default parameter values, start states and presets are data: resources/settings/systems/<id>.json (core/SystemSettings.hpp).
#include <dynsyslab/core/DiscreteMaps.hpp>
#include <dynsyslab/core/SystemSettings.hpp>

#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
constexpr double kPi = 3.141592653589793238462643383279502884;
const char* const kHenon = "Henon 1976, Commun. Math. Phys. 50:69";

std::vector<DiscreteMapDescriptor> build() {
    std::vector<DiscreteMapDescriptor> out;
    {   // Henon: (x, y) -> (1 - a x^2 + y, b x + epsilon x^2); Jacobian determinant -(b + 2 epsilon x)
        DiscreteMapDescriptor d;
        d.identifier = "henon_map";
        d.label = "Henon map (Henon-like family)";
        d.formula = R"((x, y) \mapsto (1 - a x^2 + y,\; b x + \epsilon x^2), \quad \det Df = -(b + 2\epsilon x))";
        d.stateNames = {"x", "y"};
        d.stateLabels = {"x", "y"};
        d.parameters = {{"a", {}, 0.0, 4.0, "quadratic coefficient (the cascade parameter)"},
                        {"b", {}, -1.5, 1.5, "linear coupling; det Df = -b, so b = -1 preserves area and b < 0 orientation"},
                        {"epsilon", {}, -2.0, 2.0, "x^2 term of the second component; nonzero makes the Jacobian vary along orbits"}};
        d.reference = kHenon;
        out.push_back(d);
    }
    {   // dissipative standard map
        DiscreteMapDescriptor d;
        d.identifier = "standard_dissipative_map";
        d.label = "Dissipative standard map";
        d.formula = R"(y' = b\,y + a\sin x,\quad x' = x + y' \pmod{2\pi}, \quad \det Df = b)";
        d.stateNames = {"x", "y"};
        d.stateLabels = {"x", "y"};
        d.parameters = {{"a", {}, 0.0, 12.0, "kick strength"}, {"b", {}, 0.0, 1.0, "contraction; b = 1 is Chirikov's area-preserving standard map"}};
        d.startSpread = 3.0;
        d.angular = {true, false};
        d.reference = "Chirikov 1979, Phys. Rep. 52:263; Zaslavsky 1978, Phys. Lett. A 69:145";
        out.push_back(d);
    }
    {   // 3-D Henon-like
        DiscreteMapDescriptor d;
        d.identifier = "henon_like_3d_map";
        d.label = "Three-dimensional Henon-like map";
        d.formula = R"((x, y, z) \mapsto (1 - a x^2 + b_1 y + c z + q x z,\; x,\; k z + d y + s x^2))";
        d.stateNames = {"x", "y", "z"};
        d.stateLabels = {"x", "y", "z"};
        d.parameters = {{"a", {}, 0.0, 3.0, "quadratic coefficient (the cascade parameter)"}, {"b1", {}, -2.0, 2.0, "y feedback"},
                        {"c", {}, -2.0, 2.0, "z feedback"}, {"q", {}, -2.0, 2.0, "x z coupling"},
                        {"k", {}, -1.0, 1.0, "z contraction"}, {"d", {}, -2.0, 2.0, "y into z"}, {"s", {}, -2.0, 2.0, "x^2 into z"}};
        d.reference = "Henon-like skew products with a strongly contracting third direction; dominated-splitting studies (research/theory-compendium/ndim, section 5.2 of the n-dimensional note)";
        out.push_back(d);
    }
    for (auto& d : out) {
        SystemConfiguration standard;
        standard.identifier = d.identifier;
        for (auto& p : d.parameters) standard.parameters[p.name] = p.value = defaultParameter(standard, p.name);
        d.defaultStart = defaultInitialState(standard);
        for (const auto& entry : systemSettings(d.identifier).presets) {
            DiscreteMapPreset preset{entry.key, entry.description, {}, {}, entry.reference};
            SystemConfiguration chosen;
            chosen.identifier = d.identifier;
            chosen.preset = entry.key;
            for (const auto& p : d.parameters) chosen.parameters[p.name] = preset.parameters[p.name] = defaultParameter(chosen, p.name);
            preset.start = defaultInitialState(chosen);
            d.presets.push_back(std::move(preset));
        }
    }
    return out;
}
}  // namespace

const std::vector<DiscreteMapDescriptor>& discreteMapCatalogue() {
    static const auto all = build();
    return all;
}

bool isDiscreteMap(const std::string& id) {
    for (const auto& m : discreteMapCatalogue()) if (m.identifier == id) return true;
    return false;
}

const DiscreteMapDescriptor& discreteMapDescriptor(const std::string& id) {
    for (const auto& m : discreteMapCatalogue()) if (m.identifier == id) return m;
    throw std::invalid_argument("unknown map: " + id);
}

DiscreteMap::DiscreteMap(std::string identifier, std::map<std::string, double> parameters)
    : identifier_(std::move(identifier)), parameters_(std::move(parameters)) {
    const auto& d = discreteMapDescriptor(identifier_);
    dimension_ = d.stateNames.size();
    for (const auto& p : d.parameters) {
        const auto found = parameters_.find(p.name);
        const double v = found == parameters_.end() ? p.value : found->second;
        parameters_[p.name] = v;
        p_.push_back(v);
    }
}

double DiscreteMap::parameter(const std::string& name) const {
    const auto found = parameters_.find(name);
    if (found == parameters_.end()) throw std::invalid_argument(identifier_ + " has no parameter " + name);
    return found->second;
}

void DiscreteMap::apply(const double* x, double* out) const {
    if (identifier_ == "henon_map") {
        out[0] = 1.0 - p_[0] * x[0] * x[0] + x[1];
        out[1] = p_[1] * x[0] + p_[2] * x[0] * x[0];
    } else if (identifier_ == "standard_dissipative_map") {
        const double y = p_[1] * x[1] + p_[0] * std::sin(x[0]);
        out[0] = x[0] + y;
        out[1] = y;
    } else {   // henon_like_3d_map: a, b1, c, q, k, d, s
        out[0] = 1.0 - p_[0] * x[0] * x[0] + p_[1] * x[1] + p_[2] * x[2] + p_[3] * x[0] * x[2];
        out[1] = x[0];
        out[2] = p_[4] * x[2] + p_[5] * x[1] + p_[6] * x[0] * x[0];
    }
}

void DiscreteMap::jacobian(const double* x, double* J) const {
    if (identifier_ == "henon_map") {
        J[0] = -2.0 * p_[0] * x[0]; J[1] = 1.0;
        J[2] = p_[1] + 2.0 * p_[2] * x[0]; J[3] = 0.0;
    } else if (identifier_ == "standard_dissipative_map") {
        const double c = p_[0] * std::cos(x[0]);
        J[0] = 1.0 + c; J[1] = p_[1];   // d(x + y')/dy = b
        J[2] = c; J[3] = p_[1];
    } else {
        J[0] = -2.0 * p_[0] * x[0] + p_[3] * x[2]; J[1] = p_[1]; J[2] = p_[2] + p_[3] * x[0];
        J[3] = 1.0; J[4] = 0.0; J[5] = 0.0;
        J[6] = 2.0 * p_[6] * x[0]; J[7] = p_[5]; J[8] = p_[4];
    }
}

void DiscreteMap::reduce(double* x) const {
    const auto& d = discreteMapDescriptor(identifier_);
    for (std::size_t i = 0; i < d.angular.size(); ++i)
        if (d.angular[i]) x[i] = std::remainder(x[i], 2.0 * kPi);
}

}  // namespace dynsyslab::core
