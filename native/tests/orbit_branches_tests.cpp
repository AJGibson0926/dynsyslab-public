// The bifurcations of the period map next to an orbit (core/OrbitBranches.hpp), on the driven pendulum of Taylor's parameters:
// fork 1.0043, flips gamma_1 = 1.0663728624552 and gamma_2 = 1.0793 (docs/architecture/FORCED_PERIODIC_ORBITS.md).
#include <dynsyslab/core/OrbitBranches.hpp>
#include <dynsyslab/core/TorusSections.hpp>

#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace dynsyslab::core;
namespace {
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
const double T = 2 * std::acos(-1.0);

SystemConfiguration pendulum(double gamma) {
    SystemConfiguration c;
    c.identifier = "nonlinear_pendulum";
    c.parameters = {{"length_m", 1.0}, {"mass_kg", 1.0}, {"gravity_m_s2", 2.25}, {"damping_n_m_s", 0.75}};
    c.driver = {2.25 * gamma, 1 / T, 0.0};
    return c;
}

OrbitBranches at(double gamma, double window, std::vector<double> x, std::size_t period) {
    StroboscopicSettings s;
    s.angles = {0};
    const auto c = pendulum(gamma);
    const std::shared_ptr<const ODESystem> system = createSystem(c);
    const auto settled = settleAttractor(*system, c.driver, s, std::move(x), 640);
    require(settled.orbit && settled.orbit->period == period, "the start settles on the expected orbit");
    OrbitBranchOptions o;
    o.window = window;
    const auto t0 = std::chrono::steady_clock::now();
    auto found = orbitBranches([&](double g) { auto d = c.driver; d.amplitude = 2.25 * g; return std::pair{system, d}; }, s, *settled.orbit, gamma, o);
    std::cout << "gamma " << gamma << ", window " << window << ": " << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << " s\n";
    std::cout.precision(12);
    for (const auto& b : found.bifurcations) std::cout << "  " << b.kind << " of period " << b.orbit.period << " at " << b.parameter << "  x " << b.orbit.points[0][0] << ", mu " << b.orbit.multipliers[0] << b.orbit.multipliers[1] << '\n';
    for (const auto& p : found.partners) std::cout << "  met: period " << p.period << ' ' << orbitStability(p).type << " x " << p.points[0][0] << ", mu " << p.multipliers[0] << p.multipliers[1] << '\n';
    return found;
}
const OrbitBifurcation* find(const OrbitBranches& all, const std::string& kind, std::size_t period) {
    for (const auto& b : all.bifurcations) if (b.kind == kind && b.orbit.period == period) return &b;
    return nullptr;
}
const ForcedOrbit* met(const OrbitBranches& all, std::size_t period, const std::string& type) {
    for (const auto& p : all.partners) if (p.period == period && orbitStability(p).type == type) return &p;
    return nullptr;
}
}  // namespace

int main() {
    try {
        {   // Between the fork and the first flip.
            const auto all = at(1.05, 0.05, {-1.5, 0.0}, 1);
            const auto* fork = find(all, "pitchfork", 1);
            const auto* flip = find(all, "flip", 1);
            const auto* second = find(all, "flip", 2);
            require(fork && std::abs(fork->parameter - 1.00431947744) < 1e-8 && std::abs(fork->orbit.multipliers[0] - 1.0) < 1e-6, "the symmetry-breaking fork below");
            require(flip && std::abs(flip->parameter - 1.0663728624552) < 1e-8, "the first flip above");
            require(second && std::abs(second->parameter - 1.0793) < 1e-4, "and the flip of the doubled orbit");
            require(met(all, 1, "sink") && met(all, 1, "saddle"), "the mirror image and the unstable symmetric orbit at the start's parameter");
        }
        {   // On the doubled orbit: its parent is the period-1 saddle.
            const auto all = at(1.072, 0.01, {-1.5, 0.0}, 2);
            const auto* flip = find(all, "flip", 1);
            require(flip && std::abs(flip->parameter - 1.0663728624552) < 1e-6, "the flip it was born at");
            const auto* parent = met(all, 1, "saddle");
            require(parent && std::min(parent->multipliers[0].real(), parent->multipliers[1].real()) < -1, "the parent, unstable through -1");
        }
        {   // The period-3 orbit beside it is born in a saddle-node: the curve turns there and comes back on the saddle.
            const auto all = at(1.077, 0.01, {0.0, 0.0}, 3);
            const auto* fold = find(all, "fold", 3);
            require(fold && fold->parameter < 1.077, "the period-3 orbit's saddle-node");
            require(std::min(std::abs(fold->orbit.multipliers[0] - 1.0), std::abs(fold->orbit.multipliers[1] - 1.0)) < 1e-4, "with a multiplier +1");
            require(met(all, 3, "saddle"), "and its unstable partner at the start's parameter");
        }
        std::cout << "orbit branches tests passed\n";
        return 0;
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
}
