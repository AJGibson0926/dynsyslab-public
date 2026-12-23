#pragma once
// The dynamical structures of a vector field drawn in one plane of its state space, for the Workbench's initial-condition board:
// equilibria with their stability, the one-dimensional stable and unstable manifolds of saddles (the separatrices), and a sparse
// field of arrows. A thin layer over analyzePhaseSpace (PhaseSpace.hpp, docs/architecture/PLANE_STRUCTURES.md): no new numerics,
// only the window, the seed grid, the normalisation of the arrows and the plane projection.
//
// Equilibria are found by damped Newton iteration from a grid of seeds and classified by the eigenvalues of the Jacobian
// (Guckenheimer and Holmes, Nonlinear Oscillations, Dynamical Systems, and Bifurcations of Vector Fields, Springer 1983, sec. 1.3).
// A saddle's one-dimensional manifold is the orbit that leaves (stable: arrives at) it along the real eigenvector of the
// eigenvalue of the other sign, integrated forward (backward) in time from a seed a small step from the equilibrium (the local
// manifold theorem, ibid. sec. 1.3; the surveys of Krauskopf, Osinga, Doedel et al., "A survey of methods for computing (un)stable
// manifolds of vector fields", Int. J. Bifurcation and Chaos 15(3):763-791, 2005, sec. 2 on this simplest, one-dimensional, case).
// The result is a finite numerical picture inside the search box, not a proof of completeness.
//
// A damped oscillator in the plane has no closed separatrix: damping breaks the saddle connections of the conservative system, and
// each manifold then spirals (ibid. sec. 1.3 and 4.5). The structures are those of the system as given: only a two-state system
// whose own flow preserves area (no damping) has its manifolds ended at the saddle they reach, which closes the separatrix.
//
// Only autonomous dynamics: the driver is taken as zero (an undriven system). Anything the analysis cannot handle (a map, a
// delay or partial differential equation, a system whose equations fail on the window) yields an empty result with a note;
// the function does not throw for those reasons.
#include <dynsyslab/core/PhaseSpace.hpp>

#include <complex>
#include <string>
#include <vector>

namespace dynsyslab::core {

struct PlaneStructureRequest {
    std::size_t xState{0}, yState{1};   // the two states of the plane
    double xMin{-1}, xMax{1}, yMin{-1}, yMax{1};   // what the plot shows
    PhaseState slice;                   // the other states (size n); empty: zeros
    bool equilibria{true}, manifolds{true};
    std::size_t arrowsAcross{0}, arrowsDown{0};    // a grid of this many arrows over the window; 0: no field
    double margin{1.0};                 // equilibria and manifolds are searched in the window widened by this many spans each side
};

enum class EquilibriumKind { stable, unstable, saddle, marginal };   // sink, source, saddle, nonhyperbolic

struct PlaneEquilibrium {
    double x{}, y{};                    // in the plane
    PhaseState state;                   // all states
    EquilibriumKind kind{EquilibriumKind::marginal};
    std::vector<std::complex<double>> eigenvalues;
};

struct PlaneCurve {
    bool stable{};                      // a stable manifold (arrives at its saddle); otherwise an unstable one
    std::size_t saddle{};               // index into PlaneStructures::equilibria
    std::vector<double> x, y;           // from the saddle outwards
    bool connection{};                  // it ends at a saddle: a homoclinic or heteroclinic connection
    bool complete{};                    // false: it stopped at the edge of the search box or the time limit
};

struct PlaneArrow {
    double x{}, y{};                    // the foot
    double ux{}, uy{};                  // the direction of the field, a unit vector in window fractions (dx / width, dy / height)
};

struct PlaneStructures {
    std::vector<PlaneEquilibrium> equilibria;
    std::vector<PlaneCurve> curves;
    std::vector<PlaneArrow> arrows;
    std::vector<std::string> notes;     // why something is missing
};

[[nodiscard]] PlaneStructures planeStructures(const ODESystem& system, const PlaneStructureRequest& request);

}  // namespace dynsyslab::core
