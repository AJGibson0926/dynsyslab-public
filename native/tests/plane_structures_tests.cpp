// Equilibria, separatrices and arrows of a plane (PlaneStructures.hpp).
#include <dynsyslab/core/PlaneStructures.hpp>

#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace dynsyslab::core;

namespace {
void check(bool value, const char* message) { if (!value) throw std::runtime_error(message); }

// x' = x - x^3, y' = -y: a saddle at the origin between two sinks at (+-1, 0); its stable manifold is the y axis and its
// unstable one the x axis out to the sinks.
class DoubleWell final : public ODESystem {
public:
    DoubleWell() { d_.identifier = "double-well"; d_.stateDimension = 2; c_.identifier = d_.identifier; }
    const SystemDescriptor& descriptor() const override { return d_; }
    const SystemConfiguration& configuration() const override { return c_; }
    std::vector<double> initialState() const override { return {.5, .5}; }
    void rhs(double t, const double* x, double* f) const override { rhsWithInput(t, x, 0, f); }
    void rhsWithInput(double, const double* x, double, double* f) const override { f[0] = x[0] - x[0] * x[0] * x[0]; f[1] = -x[1]; }
    std::vector<double> jacobian(double, const double* x) const override { return {1 - 3 * x[0] * x[0], 0, 0, -1}; }
    std::vector<double> inputMatrix(const double*) const override { return {0, 0}; }
    bool invalid(double, const double* x) const override { return !std::isfinite(x[0]) || !std::isfinite(x[1]); }
private:
    SystemDescriptor d_;
    SystemConfiguration c_;
};

void wells() {
    DoubleWell system;
    PlaneStructureRequest r;
    r.xMin = -1.5; r.xMax = 1.5; r.yMin = -1; r.yMax = 1;
    r.arrowsAcross = 6; r.arrowsDown = 4;
    const auto s = planeStructures(system, r);
    int stable = 0, saddles = 0;
    for (const auto& e : s.equilibria) {
        stable += e.kind == EquilibriumKind::stable;
        saddles += e.kind == EquilibriumKind::saddle;
        check(std::abs(e.y) < 1e-8, "equilibria lie on y = 0");
    }
    check(s.equilibria.size() == 3 && stable == 2 && saddles == 1, "two sinks and one saddle");
    int stableBranches = 0, unstableBranches = 0;
    for (const auto& c : s.curves) {
        (c.stable ? stableBranches : unstableBranches)++;
        check(c.x.size() > 10 && s.equilibria[c.saddle].kind == EquilibriumKind::saddle, "a manifold leaves a saddle");
        for (std::size_t k = 0; k < c.x.size(); ++k) check(std::abs(c.stable ? c.x[k] : c.y[k]) < 1e-6, "separatrix on its axis");
    }
    check(stableBranches == 2 && unstableBranches == 2, "two branches of each manifold");
    check(s.arrows.size() == 24, "a grid of arrows");
    for (const auto& a : s.arrows) check(std::abs(std::hypot(a.ux, a.uy) - 1) < 1e-12, "arrows are normalised");
    // The window decides: no equilibria or manifolds asked for, only arrows.
    r.equilibria = r.manifolds = false;
    const auto field = planeStructures(system, r);
    check(field.equilibria.empty() && field.curves.empty() && field.arrows.size() == 24, "arrows alone");
}

void degrades() {
    DoubleWell system;
    PlaneStructureRequest r;
    r.xState = 0; r.yState = 5;
    const auto s = planeStructures(system, r);
    check(s.equilibria.empty() && s.curves.empty() && s.arrows.empty() && !s.notes.empty(), "a missing state gives an empty result with a note");
    r.yState = 1; r.xMax = r.xMin;
    check(planeStructures(system, r).equilibria.empty(), "an empty window gives nothing");
}

void library() {   // a catalogue system through the same door: the undamped pendulum's saddles and centre
    SystemConfiguration configuration;
    configuration.identifier = "nonlinear_pendulum";
    const auto system = createSystem(configuration);
    PlaneStructureRequest r;
    r.xMin = -4; r.xMax = 4; r.yMin = -2; r.yMax = 2;
    r.arrowsAcross = 8; r.arrowsDown = 5;
    const auto started = std::chrono::steady_clock::now();
    const auto s = planeStructures(*system, r);
    std::cout << "pendulum structures in " << std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count() << " s\n";
    check(!s.equilibria.empty(), "the pendulum has equilibria in the window");
    check(s.arrows.size() == 40, "the pendulum's arrows");
    std::cout << "pendulum equilibria " << s.equilibria.size() << ", branches " << s.curves.size() << '\n';
    // The default pendulum is damped: no manifold joins two saddles. Without damping the separatrix is the closed curve
    // omega^2 / 2 = (g / L)(1 + cos theta) through the saddles at +-pi, each half ending at the other saddle.
    r.yMin = -8; r.yMax = 8;
    const double pi = std::acos(-1.0), scale = 2.25;   // g / L of the catalogue default
    const auto damped = planeStructures(*system, r);
    check(!damped.curves.empty(), "the damped pendulum's saddles have manifolds");
    for (const auto& c : damped.curves) check(!c.connection, "damping breaks the connection");
    configuration.parameters["damping_n_m_s"] = 0;
    const auto closed = planeStructures(*createSystem(configuration), r);
    int upper = 0, lower = 0;
    for (const auto& c : closed.curves) {
        const bool here = c.x.size() > 10 && std::abs(std::abs(c.x.front()) - pi) < 0.05 && std::abs(c.x[c.x.size() / 2]) < pi;
        if (!here) continue;
        check(c.connection && c.complete, "the separatrix joins two saddles");
        check(std::abs(c.x.back() + (c.x.front() > 0 ? pi : -pi)) < 1e-6 && std::abs(c.y.back()) < 1e-6, "it ends at the other saddle");
        double sum = 0;
        for (std::size_t k = 0; k < c.x.size(); ++k) {
            check(std::abs(c.x[k]) < pi + 0.05, "it does not run on past the saddle");
            check(std::abs(0.5 * c.y[k] * c.y[k] - scale * (1 + std::cos(c.x[k]))) < 0.02 * scale, "it is the energy level of the saddles");
            sum += c.y[k];
        }
        (sum > 0 ? upper : lower)++;
    }
    check(upper == 1 && lower == 1, "one closed separatrix: an upper and a lower half");
}
}  // namespace

int main() {
    try { wells(); degrades(); library(); }
    catch (const std::exception& error) { std::cerr << "plane structures: " << error.what() << '\n'; return 1; }
    std::cout << "plane structures: ok\n";
}
