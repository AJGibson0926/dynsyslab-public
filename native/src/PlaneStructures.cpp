#include <dynsyslab/core/PlaneStructures.hpp>

#include <algorithm>
#include <cmath>
#include <exception>
#include <limits>
#include <memory>

namespace dynsyslab::core {
namespace {

PhaseSpaceOptions optionsFor(const ODESystem& system, const PlaneStructureRequest& r, bool tracing) {
    const auto n = system.descriptor().stateDimension;
    const double spanX = r.xMax - r.xMin, spanY = r.yMax - r.yMin, around = std::max(spanX, spanY);
    PhaseSpaceOptions o;
    o.fixedPoints = true;
    o.manifolds = tracing;
    o.periodicOrbits = o.poincareMap = o.vectorField = false;
    o.surface.enabled = false;           // two-dimensional manifolds are not drawn in a plane
    o.gridPerAxis = n <= 2 ? 11 : n == 3 ? 7 : 4;
    o.lower.assign(n, 0);
    o.upper.assign(n, 0);
    for (std::size_t i = 0; i < n; ++i) {
        double low, high;
        if (i == r.xState || i == r.yState) {
            const double span = i == r.xState ? spanX : spanY, start = i == r.xState ? r.xMin : r.yMin;
            low = start - r.margin * span;
            high = start + span + r.margin * span;
            if (start > 0 && low <= 0) low = 0.25 * start;     // a radius stays positive
        } else {
            const double centre = i < r.slice.size() ? r.slice[i] : 0.0;
            low = centre - (1 + r.margin) * around;
            high = centre + (1 + r.margin) * around;
            if (centre > 0 && low <= 0) low = 0.25 * centre;
        }
        o.lower[i] = low;
        o.upper[i] = high;
    }
    return o;
}

EquilibriumKind kindOf(const std::string& stability) {
    return stability == "sink" ? EquilibriumKind::stable : stability == "source" ? EquilibriumKind::unstable
        : stability == "saddle" ? EquilibriumKind::saddle : EquilibriumKind::marginal;
}

void addField(const ODESystem& system, const PlaneStructureRequest& r, PlaneStructures& out) {
    const auto n = system.descriptor().stateDimension;
    const double spanX = r.xMax - r.xMin, spanY = r.yMax - r.yMin;
    for (std::size_t row = 0; row < r.arrowsDown; ++row)
        for (std::size_t column = 0; column < r.arrowsAcross; ++column) {
            PhaseState state = r.slice;
            state.resize(n, 0.0);
            state[r.xState] = r.xMin + spanX * (column + 0.5) / r.arrowsAcross;
            state[r.yState] = r.yMin + spanY * (row + 0.5) / r.arrowsDown;
            std::vector<double> f(n);
            try { system.rhsWithInput(0, state.data(), 0, f.data()); } catch (const std::exception&) { continue; }
            const double fx = f[r.xState] / spanX, fy = f[r.yState] / spanY, size = std::hypot(fx, fy);
            if (!std::isfinite(size) || size <= 0) continue;   // invalid or at rest: no arrow, never a zero-filled one
            out.arrows.push_back({state[r.xState], state[r.yState], fx / size, fy / size});
        }
}

// Whether the flow of a two-state system preserves area on the window: it has no damping, and its saddle connections close.
bool preservesArea(const ODESystem& system, const PlaneStructureRequest& r) {
    if (system.descriptor().stateDimension != 2) return false;
    try {
        for (int i = 0; i < 5; ++i) for (int j = 0; j < 5; ++j) {   // the divergence is the Jacobian's trace
            PhaseState state(2);
            state[r.xState] = r.xMin + (r.xMax - r.xMin) * i / 4;
            state[r.yState] = r.yMin + (r.yMax - r.yMin) * j / 4;
            const auto jacobian = system.jacobian(0, state.data());
            const double size = std::abs(jacobian[0]) + std::abs(jacobian[1]) + std::abs(jacobian[2]) + std::abs(jacobian[3]);
            if (!(std::abs(jacobian[0] + jacobian[3]) <= 1e-9 * (1 + size))) return false;
        }
        return true;
    } catch (const std::exception&) { return false; }
}

// The manifolds of `result`'s saddles in the plane. `ending`: a curve that has left its saddle ends at the next one it reaches.
void addCurves(const PhaseSpaceResult& result, const PlaneStructureRequest& r, std::size_t n, bool ending, PlaneStructures& out) {
    const double boxX = (1 + 2 * r.margin) * (r.xMax - r.xMin), boxY = (1 + 2 * r.margin) * (r.yMax - r.yMin);
    const auto apart = [&](double x, double y, const PhaseState& s) { return std::hypot((x - s[r.xState]) / boxX, (y - s[r.yState]) / boxY); };
    for (const auto& curve : result.manifolds) {
        if (curve.time.size() < 2 || curve.baseObject >= result.fixedPoints.size()) continue;
        const auto& base = result.fixedPoints[curve.baseObject].state;
        PlaneCurve c;
        c.stable = curve.kind == "stable_manifold";
        double nearest = std::numeric_limits<double>::infinity();
        for (std::size_t e = 0; e < out.equilibria.size(); ++e)
            if (const double d = apart(base[r.xState], base[r.yState], out.equilibria[e].state); d < nearest) { nearest = d; c.saddle = e; }
        if (!std::isfinite(nearest)) continue;
        // A separatrix that winds round and round (a damped rotation) would paint a band: it is cut after a few lengths of the
        // search box, measured in the box's own fractions.
        double length = 0, before = 1;
        bool cut = false, left = false;
        for (std::size_t k = 0; k < curve.time.size(); ++k) {
            const double x = curve.values[k * n + r.xState], y = curve.values[k * n + r.yState];
            if (k) length += std::hypot((x - c.x.back()) / boxX, (y - c.y.back()) / boxY);
            if (length > 3) { cut = true; break; }
            if (ending) {
                left = left || apart(x, y, base) > 0.04;
                double now = 1;
                const PhaseState* reached = nullptr;
                for (const auto& point : result.fixedPoints)
                    if (point.stability == "saddle") if (const double d = apart(x, y, point.state); d < now) { now = d; reached = &point.state; }
                if (left && before < 0.01 && now > before) c.connection = true;   // past the closest approach
                else before = left ? now : 1;
                if (c.connection && reached) {
                    c.x.back() = (*reached)[r.xState];
                    c.y.back() = (*reached)[r.yState];
                    break;
                }
            }
            c.x.push_back(x);
            c.y.push_back(y);
        }
        c.complete = c.connection || (curve.status == "complete" && !cut);
        if (c.connection && c.stable) continue;   // the unstable manifold of the saddle at its other end, once more
        out.curves.push_back(std::move(c));
    }
}

}  // namespace

PlaneStructures planeStructures(const ODESystem& system, const PlaneStructureRequest& r) {
    PlaneStructures out;
    const auto n = system.descriptor().stateDimension;
    if (n < 2 || r.xState >= n || r.yState >= n || r.xState == r.yState || !(r.xMax > r.xMin) || !(r.yMax > r.yMin)
        || !std::isfinite(r.xMin + r.xMax + r.yMin + r.yMax)) {
        out.notes.push_back("no plane to draw structures in");
        return out;
    }
    if (system.descriptor().family != "ode") {
        out.notes.push_back("only ordinary differential equations have a vector field here");
        return out;
    }
    // The undriven system: the analysis refuses a driver, and an equilibrium of a driven one does not exist.
    std::unique_ptr<ODESystem> undriven;
    const ODESystem* use = &system;
    if (system.configuration().driver.amplitude != 0) {
        auto configuration = system.configuration();
        configuration.driver.amplitude = 0;
        try { undriven = createSystem(configuration); use = undriven.get(); }
        catch (const std::exception& error) { out.notes.push_back(std::string("the undriven system is unavailable: ") + error.what()); return out; }
    }
    if (r.arrowsAcross && r.arrowsDown) addField(*use, r, out);
    if (!r.equilibria && !r.manifolds) return out;
    try {
        const auto result = analyzePhaseSpace(*use, optionsFor(*use, r, r.manifolds));
        for (const auto& point : result.fixedPoints) {
            PlaneEquilibrium e;
            e.x = point.state[r.xState];
            e.y = point.state[r.yState];
            e.state = point.state;
            e.kind = kindOf(point.stability);
            e.eigenvalues = point.eigenvalues;
            out.equilibria.push_back(std::move(e));
        }
        if (r.manifolds) addCurves(result, r, n, preservesArea(*use, r), out);
        out.notes.insert(out.notes.end(), result.diagnostics.begin(), result.diagnostics.end());
    } catch (const std::exception& error) {
        out.notes.push_back(std::string("equilibria and manifolds unavailable: ") + error.what());
        out.equilibria.clear();
        out.curves.clear();
    }
    return out;
}

}  // namespace dynsyslab::core
