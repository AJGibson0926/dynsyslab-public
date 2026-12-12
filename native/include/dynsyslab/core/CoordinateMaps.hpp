#pragma once
// Coordinate maps acting on functions. A coordinate map is an Observable h: X -> Q of a state space
// (an instantaneous coordinate transformation, or for an unforced system the history map below:
// a history window is a map of the state only while no input acts). On functions it acts two ways:
//
//   pull-back     h^* G = G o h. Defined wherever h(x) lies in G's domain; this is how a function of
//                 q becomes a function of x (FunctionDomain's state map does exactly this).
//   push-forward  h_* g(q) = E[g | h = q], the fibre average over source samples. It is a function of
//                 q only where g is constant on each fibre h^{-1}(q); elsewhere the fibre spread
//                 measures how far it fails (status `conflict`), and points of Q that no source
//                 sample reaches have no preimage. (Conditional expectation; Lasota and Mackey,
//                 Chaos, Fractals, and Noise, 2nd ed. 1994, section 3.1.)
//
// The flow map Phi^t of a system is a coordinate map X -> X, and its pull-back is the Koopman
// operator, U^t g = g o Phi^t (Koopman 1931, PNAS 17:315-318); koopmanAction samples it on a grid.
#include <dynsyslab/core/DomainGrid.hpp>
#include <dynsyslab/core/HistoryObservation.hpp>
#include <dynsyslab/core/System.hpp>

#include <vector>

namespace dynsyslab::core {

// G o h with the exact chain-rule Jacobian when both have one.
[[nodiscard]] Observable pullBack(const Observable& function, const Observable& map);

// Phi^t(x) of the unforced system by classical fourth-order Runge-Kutta with steps no longer than
// `maximumStep` (Hairer, Norsett and Wanner, Solving ODEs I, 1993, section II.1). Its Jacobian is
// a finite difference.
[[nodiscard]] Observable flowMap(std::shared_ptr<const ODESystem> system, double time, double maximumStep = 1e-2);

// g o Phi^{k dt} for k = 0..steps on the grid (the grid lives in the system's state space).
// Points whose orbit leaves the valid state set become undefined.
[[nodiscard]] std::vector<GridField> koopmanAction(const Observable& function, const ODESystem& system, const DomainGrid& grid,
                                                   double timeStep, std::size_t steps, double maximumStep = 1e-2);

struct PushForwardOptions {
    double tolerance{1e-3};  // relative to the largest |g| over the source samples
    // The source grid is refined by this factor on each axis before sampling, so that cells inside
    // the image of h are not missed where h stretches the source (a missed cell has no preimage).
    std::size_t oversampling{1};
};
// h_* g on `target` from the source samples `source`: per target cell the fibre mean (values), the
// fibre spread max |g - mean| (spread), the sample count (counts) and the status (valid, conflict,
// noPreimage).
[[nodiscard]] GridField pushForward(const Observable& function, const Observable& map, const DomainGrid& source,
                                    const DomainGrid& target, PushForwardOptions options = {});
// The same from g already sampled on its grid (samples.grid, e.g. a function computed on a whole grid
// at once such as a continued eigenfunction, or a stored field); only valid samples enter.
// options.oversampling is ignored: refine the samples' grid instead (refinedGrid).
[[nodiscard]] GridField pushForward(const GridField& samples, const Observable& map, const DomainGrid& target,
                                    PushForwardOptions options = {});

// |h^* h_* g - g| on the source grid: where the push-forward loses g (status kept from the target
// cell: noPreimage, conflict). Zero exactly where g factors through h.
[[nodiscard]] GridField roundTripError(const Observable& function, const Observable& map, const DomainGrid& source,
                                       const DomainGrid& target, PushForwardOptions options = {});
[[nodiscard]] GridField roundTripError(const GridField& samples, const Observable& map, const DomainGrid& target,
                                       PushForwardOptions options = {});

// The grid with (points - 1) * factor + 1 nodes per axis: the same box, every original node kept.
[[nodiscard]] DomainGrid refinedGrid(DomainGrid grid, std::size_t factor);

// The history coordinates of an unforced state: Phi(x) = xi, the coordinates the frozen history
// transform would give for the measurement m recorded along the unforced orbit that ends at x,
//   Phi_i(x) = sum_k U_ki m(phi_{-s_k}(x)) / sigma_i,   s_k = (rows - 1 - k) dt, k = 0 oldest,
// with U, sigma and dt of the transform and the same convention as CausalHistoryProjector. Along an
// unforced orbit the history is a pullback of m by the backward flow, so Phi is a map of the state
// and functions can be pulled back and pushed forward through it (delay embedding: Takens 1981,
// LNM 898:366-381; Broomhead and King 1986, Physica D 20:217-236). Under an input it is not: the
// window then also holds the input's recent effect. States whose backward orbit leaves the valid
// set within the window are undefined (NaN). The backward flow is classical RK4 with steps no longer
// than min(dt, maximumStep).
[[nodiscard]] Observable historyMap(std::shared_ptr<const ODESystem> system, const Observable& measurement,
                                    const FrozenHistoryTransform& transform, double maximumStep = 1e-2);

// sqrt(det(Dh Dh^T)) on the grid: the local volume factor of h (area formula; Evans and Gariepy,
// Measure Theory and Fine Properties of Functions, 2015, section 3.3). Zero where Dh loses rank, so
// its zero set is the fold set where sheets of h meet.
[[nodiscard]] GridField mapVolumeFactor(const Observable& map, const DomainGrid& grid);

}  // namespace dynsyslab::core
