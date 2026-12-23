# Bifurcation curves and the parameter atlas

Two analytic queries map a driven system over two parameters, for the pendulum atlas
(`research/pendulum-atlas/ATLAS-STATUS.md`, streams A and B) and for any catalogue system that the Taylor period map accepts
(`ORBIT_CENSUS.md`):

| Operation | Core | What it computes |
|---|---|---|
| `bifurcation_curve` | `core/BifurcationCurves.hpp` | fold (+1), pitchfork and flip (−1) curves of periodic orbits by pseudo-arclength continuation, with their tips |
| `parameter_atlas` | `core/ParameterAtlas.hpp` | the attractors over a parameter box on an adaptive quadtree, with the curves overlaid and a Viewer page |

Both live in `dynsyslab_orbit_census`. Both are numerical evidence, not certificates. Certified flip curves are
`certify_flip_curves` (`FORCED_PERIODIC_ORBITS.md`), and `bifurcation_curve` writes its requests.

## Bifurcation curves

A cycle of period k of the period map P, or of the half-period map G, is a zero of the defining system in
z = (x, p0, p1):

$$P^k(x;p)-x-2\pi w\thinspace e_\theta=0,\qquad g(x,p)=\det(\mathrm{D}P^k\mp I)=0.$$

The sign is − for a fold (multiplier +1) and + for a flip (multiplier −1). This is the minimally augmented standard
defining system of Kuznetsov (2004, sections 10.2 and 10.3) and Govaerts (2000, chapter 4). For a planar map the test
function is 1 ∓ tr + det.

- **Continuation.** Pseudo-arclength (Keller 1977) on the n + 1 equations in n + 2 unknowns. The state columns of the
  Jacobian are the monodromy minus I. The derivatives of g and the parameter columns are central differences
  (`difference_step`, 1e-6 relative). The corrector is Newton's method on the system closed by t · (z − z_pred) = 0. Steps
  grow 1.5× after an easy corrector and halve after a failure, down to `min_step`.
- **Tips.** Where dp0/ds changes sign, the point of the curve with the tangent's p0 component zero is found by bisection on
  the arclength. These `p0_max` points are the bubble tips of the atlas: the largest damping
  of a flip curve. Extrema of p1 are listed too.
- **Pitchforks.** With the half-period symmetry x(t) → S x(t + T/2) (`HalfPeriodMap.hpp`; Swift and Wiesenfeld 1984), G² = P.
  A symmetric cycle of P is a fixed point of an odd power of G. Its symmetry-breaking pitchfork is a multiplier −1 of
  G^m (so +1 of P^m): `"test":"pitchfork"` runs the flip test on G with an odd iterate. G^m is S^m times the flow over
  m half periods, from `TaylorPeriodMap::flowSteps`.
- **Stops.** A branch ends when it leaves the box (`p0_range`, `p1_range`), when the step falls below `min_step`, when the
  cycle collapses onto half its period (a period-k curve meeting a period-k/2 orbit), at `max_points`, or when the curve
  closes.
- **Starts.** `start` gives a point near the curve; Newton at fixed p0 moves it onto the curve. `scan` follows the cycle in p1
  at fixed p0 from a settled state to the first sign change of g.

```json
{"schema":"dynsyslab.analytic-query/v1","operation":"bifurcation_curve",
 "system":{"name":"nonlinear_pendulum","parameters":{"length_m":1,"mass_kg":1,"gravity_m_s2":2.25,"damping_n_m_s":0.75},
           "driver":{"amplitude":2.4,"frequency_hz":0.15915494309189535}},
 "angle_components":[0],"taylor_order":12,"steps_per_period":24,
 "parameters":{"p0":{"name":"damping_n_m_s","label":"beta"},"p1":{"name":"amplitude","scale":2.25,"label":"gamma"}},
 "curves":[{"label":"flip period 1","test":"flip","iterate":1,
            "scan":{"p0":0.75,"p1":[1.05,1.075,25],"state":[-1.5707963267948966,0],"settle":300},
            "p0_range":[0.02,3.3],"p1_range":[0,4.2],"max_points":4000}],
 "certify":{"emit":true,"run":false}}
```

A parameter is a system parameter or `amplitude`. Its `scale` maps the coordinate to the value: the pendulum's forcing γ is
the amplitude over a = 2.25. The result `dynsyslab.bifurcation-curves/v1` lists per curve the start, the branches with their
points (p0, p1, the cycle point, trace and determinant of the monodromy, residual), the stop reasons, the extrema, a
polyline and the timing. With `certify`, a flip curve of P of period 2^(L−1) gives one `certify_flip_curves` request per
p0-monotone section, shrunk by `margin` of its width away from the tips. `"run":true` evaluates them, which takes hours per
section.

## The parameter atlas

`parameterAtlas` evaluates a base grid of cells over the box, then refines, level by level down to `max_depth`, every cell
whose attractor class differs from an edge neighbour's. Refinement where the solution is not smooth is the idea of adaptive
mesh refinement (Berger and Oliger 1984). Smooth regions are never refined: they cost one evaluation per base cell.

Per cell, at its centre:

1. **Adaptive transient.** The orbit runs in chunks of `chunk` periods. After `min_settle` periods each chunk looks for a
   close return of period p ≤ `max_period` within `newton_radius`, and runs Newton on P^p(x) = x. An attracting cycle found
   this way ends the transient. Near a flip, plain iteration converges like (1 − η)^n with η the distance of the
   multiplier from −1, but Newton converges at once. These were the unclassified points of the old grids.
2. **Chaos.** A start that finds no cycle within `max_settle` periods gets its largest Lyapunov exponent over
   `lyapunov_periods` (Benettin et al. 1980). It is chaotic above `chaos_threshold`, unresolved otherwise.
3. **Starts only where needed.** `starts` (two by default) run first. Only when they end on different attractors are the
   `extra_starts` run.
4. **Mirror twins for free.** Each asymmetric cycle's twin G(cycle) is added without a run (`mirror_twins`).

A cell's class lists its attractors: `P<p>` is a cycle of period p, with `r<w>` when it turns w times per period; `C` is
chaotic; `U` is unresolved; `+` joins coexisting attractors. So `P1+P1` is a mirror pair of period-1 sinks.

The defaults are Taylor order 10 with 20 steps per period. At atlas accuracy that agrees with order 16 and 40 steps, and it
is 3–4 times faster (`ATLAS-STATUS.md` section 3).

```json
{"schema":"dynsyslab.analytic-query/v1","operation":"parameter_atlas",
 "system":{...}, "angle_components":[0],
 "parameters":{"p0":{"name":"damping_n_m_s","label":"beta"},"p1":{"name":"amplitude","scale":2.25,"label":"gamma"}},
 "box":{"p0":[0.05,3.3],"p1":[0,4]}, "base":[65,80], "max_depth":2, "threads":2,
 "overlay":{"curves":[...bifurcation_curve curves...]}}
```

`overlay` is either the curves of a `bifurcation_curve` request, run with the atlas's system, or a finished
`dynsyslab.bifurcation-curves/v1` result (or an analytic-result record holding one). The result
`dynsyslab.parameter-atlas/v1` holds the final label grid (rows along p1), the classes with their pixel fractions, the
cells evaluated per level, the periods integrated, the overlay and `viewer_payload`. The Viewer opens the result, or a job's
analytic-result record of it, as a heat map of the classes with the curves and tips on top
(`viewer/native/src/DocumentPayload.cpp`). `include_cells` adds every evaluated cell with its attractors.

The heat map is categorical: nearest-cell classes, one colour per class from Paul Tol's muted scheme (Tol 2021), the
largest class pale, chaos dark grey. The class names and their areas label the colour bar. Fold curves are dashed, and the
tips of all curves are one trace of open circles.

An atlas can find hundreds of rare classes. `"legend":{"min_fraction":0.002,"max_classes":16}` gives a band of its own to the
largest classes only; the rest share one "other" band. `"atlas":<result, record or its path>` rebuilds the classes, overlay
and Viewer payload of a finished atlas with a new legend, title or overlay, without recomputing it. A job stage passes the
previous stage's result as `"atlas":"${atlas.result}"`.

## The pendulum atlas

The job `examples/native/experiments/pendulum-atlas/atlas.json` maps θ″ + βθ′ + 2.25 sin θ = 2.25γ cos t over
β ∈ [0.05, 3.3] and γ ∈ [0, 4]. It uses a 65 × 80 base grid with depth 2, so the final grid is 260 × 320. The curves of
`bifurcation-curves.json` are overlaid. Run on 2026-12-20 at BelowNormal priority with 2 threads, on a laptop shared with
other runs:

| Stage | Cells | Time |
|---|---|---|
| Base grid | 5,200 | |
| Level 1 | 5,520 | |
| Level 2 | 15,104 | |
| Atlas total | 25,824 of 83,200 pixels, 7.7e7 periods | 29.1 min |
| Overlay curves (five curves) | | about 6 min |
| Whole job | | 35.4 min |

Refinement saves a factor of 3.2 over the uniform 260 × 320 grid. A second run, on a newer build (which recomputes every
stage), reproduced the label grid exactly. It took 99 min, because the laptop was fully loaded by other work. The figure
job `atlas-figure.json` (`--param atlas=<the atlas record>`) rebuilt the legend in 10–100 s. The Viewer then rendered the
PNG in 2.6 s, with `--archives` set to an empty folder (`VIEWER_CLI.md`). The largest classes by area:

| Class | Area |
|---|---|
| P1 (the symmetric period-1 sink) | 70.5% |
| C (chaotic) | 13.1% |
| P1+P1 (the asymmetric mirror pair) | 8.7% |
| P1r−1+P1r1 (running orbits, both directions) | 2.0% |
| P3 | 1.3% |
| P2+P2 | 1.1% |
| others (283 classes) | 3.3% |

The curves and their tips (largest β), all floating point:

| Curve | Tip (β, γ) |
|---|---|
| Period-1 flip | (1.826047, 2.513083) |
| Period-2 flip, branch through β = 0.75 | (1.651863, 2.288926) |
| Period-2 flip, end-of-chaos bubble | (1.694262, 2.444472) |
| Period-4 flip, branch through β = 0.75 | (1.624169, 2.257141) |

The symmetry-breaking pitchfork (a flip of G) runs from β = 0.018 to the box edge at β = 3.3, where γ = 3.71. The pitchfork
has no tip inside the box.

The tips match the values found before by one-parameter scans (`research/pendulum-atlas/ATLAS-STATUS.md`) to within 2e-9. The
period-4 tip at 1.6759 found there belongs to the bubble branch, not to the branch continued here.

`fractal-basin-check.json` runs the census, the uncertainty exponent and the horseshoe search at (β, γ) = (1.8, 2.70). There
are four period-1 orbits (two sinks, two saddles) and no orbits of period 2–12. The uncertainty exponent is
α = 0.978 ± 0.074: the basin boundary is smooth. No full shift was found. So there is no horseshoe there.

## Tests

`workflow/native/tests/bifurcation_atlas_query_tests.cpp` checks:

- the flip curve of period 1 through β = 0.75: the scan finds γ = 1.0663729, both branches stay on 1 + tr + det = 0 with
  Liouville's determinant;
- the period-2 flip at 1.0793139;
- a small atlas: a mirror pair of period-1 sinks below the first flip and of period-2 sinks above it, with an overlay;
- restyling it with a one-class legend, which keeps the labels and the overlay.

## References

- Barrio, R., Blesa, F., Serrano, S. (2009). Qualitative analysis of the Rössler equations: bifurcations of limit cycles and
  chaotic attractors. *Physica D* 238, 1087–1100.
- Benettin, G., Galgani, L., Giorgilli, A., Strelcyn, J.-M. (1980). Lyapunov characteristic exponents for smooth dynamical
  systems and for Hamiltonian systems. *Meccanica* 15, 9–30.
- Berger, M. J., Oliger, J. (1984). Adaptive mesh refinement for hyperbolic partial differential equations. *J. Comput.
  Phys.* 53, 484–512.
- Govaerts, W. (2000). *Numerical Methods for Bifurcations of Dynamical Equilibria*. SIAM.
- Keller, H. B. (1977). Numerical solution of bifurcation and nonlinear eigenvalue problems. In *Applications of
  Bifurcation Theory*, Academic Press, 359–384.
- Kuznetsov, Yu. A. (2004). *Elements of Applied Bifurcation Theory*, 3rd ed. Springer.
- Swift, J. W., Wiesenfeld, K. (1984). Suppression of period doubling in symmetric systems. *Phys. Rev. Lett.* 52, 705–708.
- Tol, P. (2021). *Colour Schemes*. SRON technical note SRON/EPS/TN/09-002, issue 3.2.
