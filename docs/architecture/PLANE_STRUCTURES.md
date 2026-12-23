# Structures on the initial-condition board

The Solver's initial-condition board (the phase-plane picker on the System tab) can draw, under the points, what the system's
vector field does in the plane being shown. Three toggles in the board's toolbar, after the **Points** box, switch them:

| Toggle | Shows |
| --- | --- |
| Equilibria | a filled dot is a stable equilibrium (sink), an open circle an unstable one (source), a cross a saddle, a diamond a non-hyperbolic one |
| Manifolds | the separatrices: the one-dimensional manifolds of saddles. A connection between saddles is a solid red line (for the pendulum, the closed curve between oscillation and rotation); a manifold that joins nothing is dashed, the stable ones darker |
| Field | a sparse grid of arrows of one length, pointing along the flow; the grid thins with the size of the plot |

All three are on by default. All structures are red, apart from the black or coloured points the user placed.

**Damping.** The structures are those of the system with its current parameters. A pendulum without damping has a closed separatrix:
the flow preserves area (the Jacobian's trace vanishes on the window), so each branch is ended at the saddle it reaches. With any
damping there is none: the saddles' unstable manifolds spiral into the rest position and the stable ones wind around the cylinder.

## Where the numerics are

Not in the UI. `dynsyslab/core/PlaneStructures.hpp` (`planeStructures`, module `dynsyslab_phase_space`) is a thin layer over
`analyzePhaseSpace` (`PhaseSpace.hpp`): it chooses the search box (the shown window widened by one span each side; the other states
of a system of more than two at the board's reference values), seeds Newton's method from a grid, classifies each equilibrium by the
eigenvalues of its Jacobian, takes the saddles' one-dimensional manifolds from the existing manifold tracer, and evaluates the field
on the window's grid, each arrow normalised in the window's fractions. It never throws for an unsupported system: maps, delay and
partial differential equations, and systems whose equations fail on the window give an empty result with notes, and the toggles then
draw nothing. The driver is taken as zero, so a forced system shows its undriven structures.

The board (`PointBoardStructures.hpp`, `viewer/native/src/PointBoardStructures.cpp`) asks for the window each plot shows on a worker
thread, one request per plot at a time, draws the answer of the earlier window until the new one arrives, and draws it with the
Viewer's own figure code under the points. The Solver panel supplies the source: a function that rebuilds the system from its
resolved configuration (`SolverPanel::updateStructures`).

Finite numerical pictures, not certificates of completeness: a multistart finds the equilibria in the box that the seeds reach.

## References

- J. Guckenheimer and P. Holmes, *Nonlinear Oscillations, Dynamical Systems, and Bifurcations of Vector Fields*, Springer, 1983,
  sec. 1.3 (hyperbolic equilibria, the stable and unstable manifold theorem).
- B. Krauskopf, H. M. Osinga, E. J. Doedel, M. E. Henderson, J. Guckenheimer, A. Vladimirsky, M. Dellnitz and O. Junge, "A survey of
  methods for computing (un)stable manifolds of vector fields", *Int. J. Bifurcation and Chaos* 15(3):763-791, 2005.
