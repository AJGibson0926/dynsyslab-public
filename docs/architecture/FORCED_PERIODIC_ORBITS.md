# Periodic orbits and flip cascades of driven systems

`core/ForcedPeriodicOrbits.hpp` (library `dynsyslab_numerics`) treats a system driven by its sinusoidal driver,
x′ = f(t, x) + B(x) u(t) with u(t) = A cos(2πft + φ), through its stroboscopic map P: the flow over one forcing period
T = 1/f, started at t = 0 (Guckenheimer and Holmes 1983, sections 1.5 and 3.5).

| Function | What it does |
|---|---|
| `stroboscopicMap` | P(x), and the monodromy DP(x) when asked, from one fixed-step DOP853 integration of the state and its variational equation Φ′ = (Df + u DB) Φ (Hairer, Nørsett and Wanner 1993, section II.5). `stepsPerPeriod` sets the step; `angles` lists components compared modulo 2π. |
| `forcedPeriodicOrbit` | Damped Newton on P^p(x) = x with the monodromy DP^p. It returns the cycle points, the monodromy, the Floquet multipliers and the residual. It throws when Newton does not converge. |
| `flipCascadeReport` (`flipCascade` returns its flips) | Follows an attracting period-p orbit (`startPeriod`, 1 by default; a window's period to follow a window's cascade) in the driver amplitude A, upward or downward (from `amplitudeStart` toward `amplitudeEnd`). It brackets each amplitude A_k where a multiplier crosses −1, refines it by the Illinois method, and switches to the doubled orbit (Newton on period 2p from the old orbit plus the flip eigenvector). It repeats for the next level. When a level fails (Newton, a lost branch, the end of the interval) it keeps the levels found and reports where and why it stopped. `multipleShooting` solves orbits by multiple shooting, which keeps deep levels accurate. |

Checks built into the output:
- **Determinant.** The product of the multipliers is det DP^p, which is e^{pT·div f} when the divergence is constant. For the damped pendulum this is e^{−bTp}.
- **Ratios.** The ratios (A_k − A_{k−1})/(A_{k+1} − A_k) tend to Feigenbaum's δ = 4.6692… in a cascade of the unimodal class (Feigenbaum 1978, *J. Stat. Phys.* 19:25; for dissipative maps of the plane, Collet, Eckmann and Koch 1981, *J. Stat. Phys.* 25:1).
- **Splittings.** The largest splitting of a cycle point from its half-period partner scales by |α| = 2.5029…; the smallest scales by α².

**Integrator.** `StroboscopicSettings::integrator` is `"dop853"` (the default) or `"taylor"`. The Taylor option uses the
Taylor period map of `ORBIT_CENSUS.md`, compiled from the system's expressions: order `taylorOrder` (16) with
`stepsPerPeriod` steps (40 is enough for the pendulum). One period agrees with DOP853 at 256 steps to 1e-11. In a query it is `"integrator":"taylor"`, with `"taylor_order"`; `flip_cascade` takes it too (`steps_per_period`
then defaults to 40, and the report records the integrator). Long-time statistics on the period
map, such as exponents with error bars, band counts, merges, basins and orbit counts, are in `ORBIT_CENSUS.md`.

This is numerical continuation in double precision. It does not enclose anything and does not certify an infinite cascade.

The compiled gate is `dynsyslab-cli analytic request.json` with operation `flip_cascade`:

```json
{"schema":"dynsyslab.analytic-query/v1","operation":"flip_cascade",
 "system":{"name":"nonlinear_pendulum",
           "parameters":{"length_m":1,"mass_kg":1,"gravity_m_s2":2.25,"damping_n_m_s":0.75},
           "driver":{"amplitude":2.385,"frequency_hz":0.15915494309189535,"phase_radians":0}},
 "initial_state":[-1.5707963267948966,0],"angle_components":[0],"steps_per_period":256,
 "amplitude_range":[2.385,2.43675],"initial_step":0.001,"levels":12,"settle_periods":2000}
```

Optional fields: `"start_period"` (the period of the attracting orbit followed first; `initial_state` is settled onto it),
`"shooting": "multiple"` and `"max_newton_iterations"`. An `amplitude_range` with a smaller second entry searches downward.

`"multiplier_slope": true` adds to each flip `multiplier_slope` and `multiplier_slope_tolerance`, the derivative of the multiplier through -1 in the parameter (Richardson over two steps; SPECTRAL_ENTRY.md), which the operation `spectral_entry` turns into the flip-lattice prediction of the entry numbers.

The result has schema `dynsyslab.flip-cascade/v1`. It carries `"stop": {"reason", "amplitude", "period"}`: `"levels reached"`,
or why and where the search ended, with every level found before it. Per flip it gives:
- the period, the amplitude A_k and the multipliers;
- the determinant and the Newton residual;
- one cycle point and the flip eigenvector;
- for periods of 2 and more, the smallest and largest splittings.

It also gives `delta_ratios`, `splitting_min_ratios` and `splitting_max_ratios`.

**Bracketing and the area shrink.** Each flip is bracketed on the sign of χ = det(DP^p + I) (`"bracket": "determinant"`, the
default). χ changes sign at a multiplier −1 whether the two multipliers were real or a complex pair before it. The earlier rule
(`"multiplier"`) bracketed on the real multiplier nearest −1. At small damping the newborn orbit's multipliers are a complex
pair that reaches the negative axis only just before the next flip, and that rule stepped over the short real window and
missed flips.

Other rules of the search:
- **Newton steps.** Single-shooting steps are capped at `"newton_step_cap"` (default 0.02; 0 is plain Newton).
- **March steps.** A march step may not move the orbit by more than half its splitting, nor land on the orbit it doubled from.
- **Doubled orbit.** It is seeded along the −1 eigenvector past the flip. The nearest cycle of minimal period 2p with every
  multiplier in the closed unit disc is kept.
- **Area shrink.** Each flip reports `"log_det"`, the sum of ln |det DP(x_i)| over its orbit (each determinant from one
  period's variational equation, so nothing underflows), and `"shrink_s"` = −log_det. `"crossover"` lists per ratio δ_m its
  s_m, for [CASCADE_ANALYSIS.md](CASCADE_ANALYSIS.md).

At β = 0.02 the old rule stopped after two flips. The default now finds them all: 8.6297, 8.2542, 7.2555, 5.6820, 4.7748, as
the Taylor-series research driver did, with s_m = 2^m βT. For the driven pendulum above, the first flips fall at γ = A/2.25 = 1.0663729, 1.0793139 and 1.0820844, which agree with Taylor (*Classical Mechanics*, 2005, section 12.5). Tests: `native/tests/forced_periodic_orbits_tests.cpp`.

### Autonomous flows

A flow without a driver has no stroboscopic map. Its cascades are followed on a Poincaré return map by the operation
`poincare_cascade` ([POINCARE_CASCADES.md](POINCARE_CASCADES.md)). It uses the same bracketing on χ = det(DP^p + I) and writes
the same `log_det`, `shrink_s` and `crossover` fields. It also reports the return-time drift that only an autonomous flip
has, and band merges as homoclinic tangencies of the return map (the merge to $O(b_k)$; exactly, a heteroclinic tangency:
[MAP_RENORMALIZATION.md](MAP_RENORMALIZATION.md)).

### A system parameter as the bifurcation parameter

`"parameter": "<name>"` makes a system parameter the bifurcation parameter instead of the driver amplitude. Give its interval as
`"parameter_range"` (or `amplitude_range`). The driver amplitude stays fixed, and the system is rebuilt at each value. The C++
form is `flipCascadeReport(DrivenFamily, ...)`, where a `DrivenFamily` returns the system and driver at a parameter value μ;
the amplitude search is the family μ ↦ (system, driver with amplitude μ). The result then names `"parameter"`, and each flip and
the stop report `"parameter_value"` and no `"amplitude"`. The δ ratios are taken in that parameter. A name the field does not
depend on is refused. The default (`"driver_amplitude"`) is unchanged, except that each flip now also reports its
`"parameter_value"`.

### The Josephson junction: the pendulum with a bias torque

The catalogue pendulum takes an optional constant torque `bias_torque_n_m`, b:

I θ″ + c θ′ + m g l sin θ = b + u(t).

With I = m g l = 1, c = β and u = γ cos ωt, this is θ″ + βθ′ + sin θ = b + γ cos ωt. That is the resistively and capacitively
shunted junction (RCSJ) model of a Josephson junction (Stewart 1968; McCumber 1968). Here θ is the phase difference across the
junction, b = I_dc/I_c is the normalized bias current, and β is the inverse square root of the Stewart–McCumber parameter. The
phase relation behind the model is Josephson's (1962). Levi, Hoppensteadt and Miranker (1978) analyse its dynamics.

- **No bias.** Without the parameter, or with b = 0, the system is the pendulum it was. The parameter is recorded only when it is
  set, so existing parameter sets and fingerprints are unchanged. The catalogue reads a missing bias as 0 (`"parameter_defaults"`
  in `native/catalog/systems/nonlinear_pendulum.json`).
- **Equilibria.** They lie at sin θ = b/(mgl): a centre or focus at arcsin(b/(mgl)), and a saddle at π − arcsin(b/(mgl)), each
  modulo 2π. For |b| > mgl there are none (the running state). In the units above, the saddle's rates satisfy
  λ_u + λ_s = −β and λ_u λ_s = −√(1 − b²). Undamped, the conserved energy is tilted:
  v²/2 + (g/l)(1 − cos θ) − bθ/(ml²).
- **Known spectra.** The catalogue's eigenfunctions, spectral regions and lattices belong to the unbiased pendulum. Every entry
  requires `bias_torque_n_m` to be zero, so none applies when b ≠ 0. The closed-form (Jacobi) trajectories are withdrawn in the
  same way.
- **Queries.** Every driven query that builds the system from `"parameters"` accepts the bias: `flip_cascade`, `forced_orbit`,
  `half_period_map` and `stroboscopic_map`, and the sweeps. The validated oscillator has a bias term, so `certify_flips` and the
  `forced_orbit` certificate carry it. The flip-curve proofs (`certify_flip_curves`, `certify_hill_flip`) have no bias term and
  refuse b ≠ 0.

Example (numerical, not a certificate): β = 0.5, b = 0.3, ω = 2/3, from (0, 0) at γ = 1.70 with multiple shooting. The
period-1 orbit and its doublings flip at γ = 1.7111240, 1.7450197, 1.7518476, 1.7532918, 1.7536004, … 1.7536844 (period 512).
The δ ratios fall from 4.964 to 4.66921, and the splitting ratios approach 2.5028.

Tests: `native/tests/josephson_bias_tests.cpp` and `tests/test_native_bifurcations.py`. They check that b = 0 gives identical fields, maps, fingerprints and catalogue
entries. For b = 0.3 they check the equilibria, the saddle's rates and the withdrawn spectra. They also check that a flip found
in γ at b = 0.3 is found again by following b at that γ.

References:
- B. D. Josephson, Possible new effects in superconductive tunnelling, *Phys. Lett.* 1 (1962) 251–253.
- W. C. Stewart, Current-voltage characteristics of Josephson junctions, *Appl. Phys. Lett.* 12 (1968) 277–280.
- D. E. McCumber, Effect of ac impedance on dc voltage-current characteristics of superconductor weak-link junctions,
  *J. Appl. Phys.* 39 (1968) 3113–3118.
- M. Levi, F. C. Hoppensteadt and W. L. Miranker, Dynamics of the Josephson junction, *Quart. Appl. Math.* 36 (1978) 167–198.

The monodromy integrates the Jacobian of the same explicitly driven field as the orbit.
For the Reddy–Szeri bubble, the acoustic pressure contribution to each shape mode comes
through the driven radial acceleration in the mode stiffness. The implementation follows
equations (24)–(27) of [Reddy and Szeri (2002)](https://doi.org/10.1063/1.1483840). New sweeps
of that model carry a pressure-coupling revision in their reuse key.

## Periodic orbits of any stability

`core/ForcedOrbitShooting.hpp` finds sinks, saddles and sources alike:
- **Multiple shooting.** `forcedOrbitShooting` solves P(x_i) = x_{i+1} (i mod p, angles wrapped) for the cycle points by
  Newton's method on the block-cyclic system with blocks DP(x_i) and −I (dense LU, up to 4096 unknowns). Each residual spans
  one period, so strongly unstable orbits stay accurate where single shooting on P^p loses its digits (Keller 1968; Lust 2001,
  *Int. J. Bifurcation Chaos* 11:2389; the boundary-value form of Doedel's AUTO).
- **Multipliers.** The eigenvalues of DP(x_{p−1})⋯DP(x_0). For planar systems a saddle's small multiplier is det/(large
  multiplier), with the determinant the product of the per-period determinants, so it keeps its relative accuracy.
- **Stability and crisis exponent.** `orbitStability` gives the type (sink, saddle, source, nonhyperbolic), the unstable
  dimension and, for a planar saddle with real multipliers a_u, a_s, the exponent χ = 1/2 + ln|a_u| / |ln|a_s|| of
  crisis-induced intermittency mediated by that orbit (Grebogi, Ott, Romeiras and Yorke 1987, *Phys. Rev. A* 36:5365): the
  mean time between switches past a tangency crisis at p_c scales as (p − p_c)^(−χ).
- **Search and continuation.** `findForcedOrbits` runs Newton from each seed and keeps the distinct cycles of minimal period p.
  `continueForcedOrbit` follows a cycle in the amplitude with a secant predictor and step halving; flips do not stop it (the
  shooting matrix stays invertible at −1), folds do. A saddle born at a flip is reached by continuing the sink from below.

The compiled gate is the analytic query operation `forced_orbit`:

```json
{"schema":"dynsyslab.analytic-query/v1","operation":"forced_orbit",
 "system":{"name":"nonlinear_pendulum",
           "parameters":{"length_m":1,"mass_kg":1,"gravity_m_s2":2.25,"damping_n_m_s":0.75},
           "driver":{"amplitude":2.4433812,"frequency_hz":0.15915494309189535,"phase_radians":0}},
 "period":1,"angle_components":[0],"steps_per_period":256,
 "seeds":[[-0.07,2.79]],"seed_grid":{"x":[-3.1,3.1,25],"y":[-3,3,25]},
 "continuation":{"from_amplitude":2.3895,"max_step":0.004},
 "validated":{"omega":1,"amplitude_interval":[2.44337,2.44339]}}
```

Seeds come from `seeds`, `seed_grid` and `orbit_guess` (p cycle points). With `continuation` the seeds are taken at
`from_amplitude` and every cycle found there is continued to the driver's amplitude. The result `dynsyslab.forced-orbits/v1`
lists per cycle the points, multipliers, determinant, type, unstable dimension, real eigenvectors, crisis exponent and residual.

**Validated saddles** (`core/CertifiedSaddle.hpp`, driven pendulum only, `"validated"`). `certifySaddle` proves the cycle by the
Krawczyk test for multiple shooting (Krawczyk 1969; Moore 1977), which needs no stability, over a whole amplitude interval when
one is given (`certifyOrbitOverRange`). It encloses DP^p over the orbit's boxes, intersects the determinant with Liouville's
exp(−2πβp/ω), and computes interval multipliers from the characteristic polynomial, a_u = tr/2 ± √(tr²/4 − det) and
a_s = det/a_u. A saddle is proved when the discriminant is positive and |a_u| > 1 > |a_s|; the exponent χ is then enclosed.
The enclosure of the number is rigorous; that this number is the exponent of a particular crisis is the GORY scaling theory,
not proved here. Tests: `native/tests/certified_saddle_tests.cpp`.

**Damping intervals and damping derivatives** (`certifySaddleOverBox`, `certifyOrbitOverBox`, `saddleSensitivity` in
`native/src/CertifiedSaddleBox.cpp`). The `validated` block also takes `"damping"`: a number, `[lo, hi]` or
`{"lo":..,"hi":..}`, in the units of `damping_n_m_s` (default: the system's damping). One run then proves the saddle and
encloses its multipliers for every (β, A) in the box β × `amplitude_interval`. Over a damping interval the shooting boxes
move along both numerical tangents, x = x̂ + t_A (A − A₀) + t_β (β − β₀) + Y. The residual's dependence on the parameters
is bounded by the mean-value theorem, with ∂P/∂A and ∂P/∂β enclosed by the jet integrator (`enclosePeriodJet`). The
Krawczyk test (Krawczyk 1969; Moore 1977) is then applied to Y. With `"splits":k` (default 0, at most 12), a cell that
fails is bisected along its relatively wider side, up to k times. The certificate then reports the hull over the cells and
lists each cell under `cells`. Each cell is proved on its own: the cells' orbits are not linked into one branch.

With `"sensitivity":true` (the default; plain pendulum only), the certificate also encloses the β-derivatives at fixed
amplitude under `beta_derivatives`. They come from the second-order variational equations in (x, v, β). These are carried
by the Lohner-type interval Taylor method (Lohner 1987) in its C^r form (Wilczak and Zgliczyński 2011). The orbit moves with
β, so dx₀/dβ = (I − M)⁻¹ ∂P^p/∂β, and dM/dβ is the sum over i of the products
A_{p−1} ⋯ A_{i+1} (D²P(x_i)[dx_i/dβ] + ∂_β DP(x_i)) A_{i−1} ⋯ A_0.
A simple root a of z² − tr z + det moves as a′ = (a tr′ − det′)/(2a − tr). Here det′ = −τ det, exactly, by Liouville's
formula, where τ = 2πp/ω. With L = ln|a_u|, the ratio r = ln|a_u|/|ln|a_s|| = L/(βτ + L) is the crisis exponent minus 1/2.
Its derivative is dr/dβ = τ(βL′ − L)/(βτ + L)². When the enclosure excludes 0, `ratio_derivative_sign` reports the certified
sign. A damping interval needs the plain pendulum, with no bias. Tests: `native/tests/certified_saddle_tests.cpp`, which
compares the derivatives with central differences.

## Batched stroboscopic powers

`core::stroboscopicPowers` (`core/ForcedPeriodicOrbits.hpp`) returns P^N(x) for N ≥ 1 forcing periods at many points in one
call, and, when asked, the Jacobian DP^N(x) = DP(x_{N−1}) ⋯ DP(x_0) from the variational equation integrated with the state
(the same fixed-step DOP853 scheme as `stroboscopicMap`; Hairer, Nørsett & Wanner 1993, sec. II.5). Angle components are
wrapped after every period, so long orbits keep their absolute precision, and each image's angle is returned on the branch
nearest its start's angle. Points are dealt round-robin to one system instance per thread; the result does not depend on the
thread count. By Liouville's formula det DP^N = exp(N∮div f dt); for the pendulum with damping β and T = 2π this is
exp(−2πβN), which the test checks.

The compiled gate is the analytic query operation `stroboscopic_map`:

```json
{"schema":"dynsyslab.analytic-query/v1","operation":"stroboscopic_map",
 "system":{"name":"nonlinear_pendulum",
           "parameters":{"length_m":1,"mass_kg":1,"gravity_m_s2":2.25,"damping_n_m_s":0.75},
           "driver":{"amplitude":2.4363906088502557,"frequency_hz":0.15915494309189535,"phase_radians":0}},
 "points":[[-1.5707963267948966,0],[0.3,1.2]],"periods":64,"monodromy":true,
 "angle_components":[0],"steps_per_period":512,"threads":4}
```

The result `dynsyslab.stroboscopic-map/v1` has `images` (one per point) and, with `"monodromy":true`, `monodromies`
(row-major DP^N per point). `threads` defaults to 1 and is capped at half the hardware threads and at the number of points.
Python: `dynsyslab_client.bifurcations.stroboscopic_map`. Tests: `workflow/native/tests/stroboscopic_map_query_tests.cpp`.

## Basin fields of a cycle

`forcedCycleField` evaluates two Koopman eigenfunctions of P on the basin of an attracting period-p cycle of a planar driven
system with real multipliers. Each start is iterated until it comes within `captureRadius` of points[0], or for at most
`maxPeriods` periods.
- **Index.** The index N(x) ∈ {0, …, p−1} is the cycle point the orbit settles onto, so that N(P x) = N(x) + 1 mod p.
  The functions e^{2πiaN/p} are eigenfunctions with eigenvalues the p-th roots of unity. The index is −1 for a start
  that is not captured.
- **Principal.** The slow principal eigenfunction of P^p at points[0] is ψ(x) = lim μ^{−j} l·(P^{pj}(x) − x₀), with l the
  left eigenvector of the slow multiplier μ. Then ψ∘P^p = μψ (Kvalheim & Revzen 2021, *Physica D* 425:132959).
  Below a flip, μ is negative and the sign of ψ alternates under P^p. Its zero set is the strong stable manifold.

The compiled gate is the analytic query operation `cycle_fields`. It takes `system`, `orbit_guess`, `period`,
`angle_components`, `steps_per_period`, a grid `{"x":[lo,hi,n],"y":[lo,hi,n]}`, `max_periods` and `capture_radius`.
It returns `dynsyslab.cycle-fields/v1`: the multipliers and left eigenvector, then per grid point the index, ψ and the
capture time in periods. `"shooting": "multiple"` solves the orbit by multiple shooting. A cycle that is not attracting has
no basin: the result then gives the orbit, its multipliers, its type and (planar saddle) its crisis exponent, with
`"fields": null`. Tests: `native/tests/forced_periodic_orbits_tests.cpp`.

## Computer-assisted proofs of flips

`core/ValidatedOscillator.hpp` encloses the stroboscopic map of the driven sine oscillator x″ + βx′ + a sin x = κA cos(ωt + φ)
(the damped driven pendulum), and its derivative, rigorously:
- **Arithmetic.** It uses outward-rounded intervals (`numerics/Interval.hpp`).
- **Integration.** It integrates the state and its variational equation by interval Taylor series. The series are generated by automatic differentiation.
- **Remainder.** The Lagrange remainder is bounded from an a priori (Picard–Lindelöf) enclosure.
- **Wrapping.** Lohner's QR representation controls the wrapping effect (Lohner 1987; Nedialkov, Jackson and Corliss 1999, *Appl. Math. Comput.* 105:21).
- **Step.** The step is the interval 2π/(ω·steps), so the enclosure is of the flow over exactly one period.
- **Parameters.** The amplitude A and the damping β are intervals, so one enclosure holds for a whole box of parameters.

The same enclosure drives the covering-relation proofs of topological horseshoes (`docs/architecture/COVERING_RELATIONS.md`).

`core/CertifiedFlips.hpp` builds proofs from these enclosures:
- **Orbits.** A periodic orbit is proved by the Krawczyk operator for multiple shooting (Krawczyk 1969; Moore 1977). With the amplitude an interval, the test proves one orbit for each amplitude, unique in its boxes and continuous in A.
- **Flips.** A flip is proved by the sign of χ(−1) = 1 + tr + det of DP^p, positive at A− and negative at A+. Jury's test proves that the orbit is attracting at A−. Disjoint boxes for x₀ and x_{p/2} prove the minimal period.
- **Determinant.** det DP^p is also enclosed exactly by Liouville's formula, exp(−β·2πp/ω), because the field's divergence is −β; the two enclosures are intersected.
- **Seeds.** Numerical orbits are refined by Newton's method on the validated map (`refineOrbit`) before a proof, so boxes can be as small as 1e-11.
- **Moving boxes.** Over an amplitude interval the boxes move along the orbit's numerical tangent: x(A) ∈ x̂ + t(A − A₀) + Y. The Krawczyk test is applied to Y, and the residual's dependence on A is bounded by the mean-value theorem with a validated ∂P/∂A (the amplitude column of the variational equation). An interval is then limited by the branch's curvature, not its slope (`certifyOrbitOverRange`; Kearfott & Xing 1994; van den Berg, Lessard & Mischaikow 2010).
- **Branches.** `certifyBranch` continues an orbit across an amplitude window in such pieces. Each piece's uniqueness boxes contain the previous piece's Krawczyk image at the shared amplitude, so it is the same orbit. Its hulls of x₀ and x_{p/2} are disjoint, so it is not a shorter orbit traversed twice. The result is one continuous branch of minimal period p (Wilczak & Zgliczyński 2011 used this for the Rössler cascade).

The compiled gate is the analytic query operation `certify_flips`. It takes the `flip_cascade` request with `"omega"` (exact), `"certify_levels"`, `"epsilon_fraction"` (default 1e-4), `"validated_steps_per_period"` (64) and `"taylor_order"` (18). It returns `dynsyslab.certified-flips/v1`: per level the certificate and the amplitude interval, then interval enclosures of the Feigenbaum ratios between consecutive proved levels. It narrows an interval up to four times before it gives up, and stops at the first level it cannot prove. With `"certify_windows"` (default true; `"window_max_pieces"`, default 3000) it also continues the period-2p branch from each proved flip down toward the one before and reports, per window, how far it reached and whether the branch links to the upper flip's orbit.

**One assumption remains.** The C library's sin, cos and exp are taken to be accurate to 4 ulps. Everything else is outward rounded.

An optional `"damping_interval":[betaLow,betaHigh]` must contain the damping of the numerical seed in units of inverse time. The proof uses that interval throughout orbit enclosure, endpoint multiplier checks and any requested branch continuation. A proved level brackets at least one flip in the returned amplitude interval for every damping in the interval. The output includes the damping interval and reports the seed damping in `beta`.

**Scope.** Not proved: the local bifurcation that joins a flip of the period-p orbit to the period-2p branch born there (the branch proofs stop short of it, where the doubled orbit degenerates), the infinite cascade, or the absence of other attractors.

Tests: `native/tests/validated_oscillator_tests.cpp`.

### Flip curves over damping intervals

`core/CertifiedFlipCurves.hpp` proves a whole flip curve γ_k(β) of the pendulum with one certificate per damping box, instead of one flip per damping.
- **Unknowns.** The flip is a zero of the augmented multiple-shooting system in U = (x₀, …, x_{N−1}, A): F_i = Φ_i(x_i) − x_{i+1} − (2πw_i, 0) and g = 1 + tr M + exp(−2πpβ/ω). Here Φ_i are the maps over m shooting segments per period (`segments`, default 8), N = pm, and M is the product of their Jacobians. The determinant term is exact by Liouville's formula, so g = 0 says that −1 is a multiplier.
- **Jets.** `core/OscillatorJets.hpp` encloses each segment map and its derivatives to order 3 in (x, v, β, A) by interval jets carried through the Lohner QR chain (a C^r-Lohner method: Zgliczyński 2002; Wilczak & Zgliczyński 2011). `numerics/IntervalJet.hpp` provides the jets.
- **Krawczyk over a box.** On β = β₀ + s, s ∈ [−w, w], the zero is sought in U₀ + Ts + Y, with T the numerical tangent. The Krawczyk test (Krawczyk 1969; Moore 1977) is evaluated in first-order affine form in s (Comba & Stolfi 1993):
  - every jet is expanded at the curve's point for β₀ and bounded over the box by the next derivative, the second-order mean-value form;
  - the preconditioner follows the curve, C(β) = C₀ − s·C₀EC₀, so I − C(β)DG cancels to first order in s.

  Without the affine form, interval derivatives over a box sum the magnitudes of terms that cancel along the orbit, and boxes stay near 10⁻⁵ wide. With it and four segments, boxes reach about 2·10⁻³ at level 1.
- **What a box proves.** For every β in the box:
  - a period-p orbit with a multiplier exactly −1 exists at a unique amplitude in the box, and γ_k(β) lies in the certified tube;
  - the multiplier crosses −1 transversally, because every DG in the enclosure is invertible; the crossing's direction is enclosed;
  - the orbit has minimal period p (x₀ and x_{p/2} are distinct on the cylinder).
- **Normal form.** The flip's normal-form coefficient c (Kuznetsov 2004, sec. 5.4) is enclosed at each box's centre damping, on that damping's own thin Krawczyk box. Over a whole box the interval third derivatives are too wide to exclude 0.
- **Cover.** `coverFlipCurve` covers [β_lo, β_hi] left to right. It grows the width 1.5× after a success and halves it after a failure. Adjacent boxes are linked: the left box's Krawczyk image at the shared damping lies in the right box's uniqueness box, so the boxes follow one curve.

The compiled gate is the analytic query operation `certify_flip_curves`. It takes the `certify_flips` request with:
- `"damping_range"`, `"levels"`, `"segments"`, `"initial_width"`, `"minimum_width"`, `"max_boxes"`, `"normal_form"`;
- `"threads"`, at most 2, one level per thread.

It returns `dynsyslab.certified-flip-curves/v1`, with per level the boxes, tubes, crossings, normal forms and timings.
Set `"include_link_witnesses":true` to retain the uniqueness boxes and their Krawczyk images at the ends of the covered interval, along with the winding per shooting segment. For reports made with the same system, shooting mesh, phase and winding, a shared endpoint is certified to be on the same branch if one image lies strictly inside the other uniqueness box.

### The first flip from harmonic balance

`core/HillFlip.hpp` proves the first flip in Fourier space:
- **Unknowns.** The period-1 orbit θ (harmonic balance) and the antiperiodic Floquet solution u of the damped Hill equation u″ + βu′ + a cos θ u = 0 (Hill's method), with a normalization of u.
- **Space.** The unknowns lie in a weighted ℓ¹ space, with frequencies j/2 for u.
- **Proof.** A radii-polynomial (Newton–Kantorovich) bound proves a unique zero (Y₀ + Z(r)r < r: van den Berg & Lessard 2015; Hungria, Lessard & Mireles James 2016). It holds for every β in the box, with the predictor's dependence on β bounded to second order. `numerics/FourierModel.hpp` encloses cos θ and sin θ as trigonometric polynomials with ℓ¹ error balls (Banach-algebra bounds).
- **What it proves.** The bordered operator is invertible, so the multiplier crosses −1 transversally. The radii are linked across boxes with one fixed normalization, so the cover follows one curve.

The compiled gate is `certify_hill_flip`:
- `"harmonics"`, `"rho"`, `"samples"`;
- `"compare_with_taylor"`: at each box's centre it also proves the level-1 Taylor certificate and checks that it contains the Fourier enclosure of (θ(0), θ′(0), A), so both proofs are of the same flip.

It returns `dynsyslab.certified-hill-flip/v1`.

Tests: `native/tests/flip_curve_tests.cpp`.

## Ensembles: transfer-operator correlations and noise

`core/StroboscopicEnsemble.hpp` transports a weighted ensemble of start states, a quadrature of an initial density
ρ₀, through the period map P. With `noise` it integrates dx_j = (f_j + B_j u) dt + σ_j dW_j instead.
- **What it records.** Per period t it records the weighted means m_g(t) = Σ w_i g(x_i(tT)) / Σ w_i of observables g. These are the
  correlations ⟨g, Lᵗρ₀⟩ of the transfer (Perron–Frobenius) operator L of P, or of its Markov counterpart with noise
  (Lasota and Mackey 1994, ch. 3 and 10). Their exponential rates are the Ruelle–Pollicott resonances of P (Ruelle 1986;
  Gaspard 1998, ch. 5). A sum-of-exponentials fit of m_g recovers them.
- **Observables.** Monomials of d = x − centre, with angle components wrapped, optionally times sign(l·d). The sign
  observable tells on which side of a stable manifold with normal l a start lies.
- **Integration.** Fixed-step DOP853, the same discretisation as `stroboscopicMap`. With noise, each step is the
  splitting x ← Φ_h(x) + σ√h ξ. For additive noise its weak error is O(h) with a constant proportional to σ²
  (Milstein and Tretyakov 2004). Each trajectory has its own SplitMix64 stream, so results do not depend on the thread count.
- **Threads.** One system instance per thread.

The compiled gate is the analytic query operation `ensemble_relaxation`:

```json
{"schema":"dynsyslab.analytic-query/v1","operation":"ensemble_relaxation",
 "system":{"name":"nonlinear_pendulum",
           "parameters":{"length_m":1,"mass_kg":1,"gravity_m_s2":2.25,"damping_n_m_s":0.75},
           "driver":{"amplitude":2.3993,"frequency_hz":0.15915494309189535,"phase_radians":0}},
 "centre":[3.948,1.2526],"angle_components":[0],"steps_per_period":64,"periods":400,
 "grid":{"x":[3.85,4.05,60],"y":[1.15,1.35,60]},"density_gradient":[3,1],
 "observables":[{"powers":[1,0]},{"powers":[2,0]},{"powers":[],"sign":[0.8,-0.6]}],
 "noise":[0,0.005],"seed":1,"threads":2}
```

- **Starts.** A planar `grid` puts starts at cell midpoints, with the linear weight max(0, 1 + g·(x − centre)). Any
  dimension can instead pass `starts` and `weights`.
- **Result.** `dynsyslab.ensemble-relaxation/v1`: per observable, the series m_g(0..periods).
- **Use.** The research note on the resonances of the flip (period-doubling) bifurcation uses it for the driven pendulum.
- **Tests.** `native/tests/stroboscopic_ensemble_tests.cpp`:
  - an affine period map moves the means by M^t exactly;
  - the stationary variances of the noisy linear oscillator equal σ²/(2δ);
  - the result does not depend on the thread count.
