# Period-map statistics and the orbit census

Long-time statistics of the stroboscopic map P of a driven oscillator x′ = f(x) + u(t) b(x), u(t) = A cos(2πft + φ):
Lyapunov exponents with error bars, band counts and band merges, attractors and their basins, transient lifetimes,
periodic-orbit counts and window order. All of it runs on one period-map integrator, the Taylor period map, built
from the catalogue system's own expressions. Everything here is numerical evidence, not a certificate.

| Library | Header | What it holds |
|---|---|---|
| `dynsyslab_foundation` | `core/TaylorPeriodMap.hpp` | The Taylor period map and its cache |
| `dynsyslab_foundation` | `core/PeriodMapStatistics.hpp` | Lyapunov exponents, band counts, phase slips, alternating correlation |
| `dynsyslab_orbit_census` | `core/AttractorCensus.hpp` | Cycles by Newton, the attractor census, entry times, escape rate, basin uncertainty, transient lifetimes |
| `dynsyslab_orbit_census` | `core/PeriodicOrbitCensus.hpp` | Counts of periodic orbits, the entropy estimate, the logistic U-sequence |
| `dynsyslab_orbit_census` | `core/BandMergeLyapunov.hpp` | Band merges as homoclinic tangencies (the merge to O(b_k)), with the exponent at each merge |

`dynsyslab_orbit_census` is a module of its own because `dynsyslab_numerics` is at the Windows limit of 65,535 exported
symbols per DLL.

## The Taylor period map

`TaylorPeriodMap(system, driver, {order, stepsPerPeriod, angles})` compiles the system's drift and input expressions
(`AnalyticExpression`) into a tape of Taylor-coefficient recurrences. This is automatic differentiation in Taylor mode
(Moore 1966, *Interval Analysis*, chapter 11; Jorba and Zou 2005, *Experiment. Math.* 14:99).

- Sums, products, quotients, powers, exp, log, sin, cos and tanh have the usual recurrences.
- A sine and a cosine of the same argument share one recurrence.
- Integer powers up to 32 become products.
- Constants are folded.
- Products, quotients and sums with a constant become scalings and shifts.
- The forcing's coefficients come from the cycle of derivatives of the cosine. They are tabulated once per step position.

The variational equation Φ′ = (Df + u Db) Φ is carried in the same series. Its Jacobian is the tape of the derivative
expressions, and entries that are identically zero or constant are skipped. The logarithm of det DP comes from
Liouville's formula as the integral of the divergence, not from the product of multipliers.

The defaults are order 16 and 40 fixed steps per period. On the pendulum at damping 0.75, one period differs from order 24
with 80 steps by less than 1e-13. It differs from DOP853 with 256 steps by less than 1e-11. Each period costs about 28 µs
without the tangent and 54 µs with it. The research C code (`pend.c`) took about 22 µs.

The constructor checks the compiled tape against the system's `rhsWithInput` at a test state. A system whose expressions
are missing or disagree is refused (`supportsTaylorPeriodMap`).

`StroboscopicSettings{.integrator = "taylor", .taylorOrder}` routes `stroboscopicMap`, `forcedPeriodicOrbit`, the flip
cascade and the band-merge tangency through a cached Taylor map (`cachedTaylorPeriodMap`, thread-local). In a query,
the fields are `"integrator":"taylor"`, `"taylor_order"` and `"steps_per_period"` (40 by default for Taylor).

`flowInAmplitude` adds the derivative of the final state in the drive's amplitude as one more tangent, with the source
$b(x)\cos(\omega t+\varphi)$, so continuation in the amplitude needs no difference quotients. `resampled(order, steps)` is the same
map with another accuracy. `periodicOrbitCensus` runs Newton's method from its trial states on a coarse copy (order 10, 24 steps:
about a quarter of the work, an error near 1e-7) on several threads, and refines on the map itself only the cycles it has not
met before. `OrbitCensusOptions::screenOrder = 0` turns the screening off.

## Following a cycle past a pitchfork

`orbitCurve` and `orbitBranches` (`OrbitBranches.hpp`) follow a cycle by pseudo-arclength continuation (Keller 1977). At a
pitchfork two curves cross and the corrector's equations are singular, which needs two precautions:

- **Locating it.** Newton's method stalls next to the crossing. The curve is solved at four places to the sides, and the
  crossing interpolated where $\det(DP^p-I)$ vanishes. A pitchfork of the pendulum comes out with a multiplier within 1e-9 of 1.
- **Staying on the curve.** A long step can end on the other curve. A step is halved when the tangent turns by more than 18°,
  when the correction exceeds a fifth of the step (Allgower and Georg 1990, *Numerical Continuation Methods*, chapter 6), when near
  stability $\det(DP^p-I)$ departs from its trend, or when a sign change of a test has no zero between the two points.

## Lyapunov exponents with error bars

`periodMapLyapunov(map, start, {transient, blocks, blockLength})` follows the orbit with a renormalized tangent vector
(Benettin, Galgani, Giorgilli and Strelcyn 1980, *Meccanica* 15:9). It returns:

- the exponent over the blocks, with the standard error of the block means;
- ln|det DP| per period;
- the final state;
- optionally a strobe record.

For a planar map, the second exponent is ln|det| minus the first, and the Kaplan–Yorke dimension follows (Kaplan and
Yorke 1979). The query runs one or more starts per parameter value. It reports an error that is the larger of half the
spread of the starts and the rms block error.

The sweep exponent (`SWEEP_COLOURING.md`) uses 256 periods. Use this operation when an exponent must be quoted.

## Band counts

`periodMapBandCount` and `stroboscopicBandCount` count the chaotic bands of an attractor. Past the cascade's
accumulation point a_∞, the attractor has 2^k bands that P permutes cyclically. P^{2^k} maps each band to itself.

The test at level j works as follows:

- It splits the orbit into 2^j index classes, by index modulo 2^j.
- It keeps a fixed number of points per class (`perClass`, 4096 by default). The record grows with 2^j.
- It calls classes i and i + 2^{j−1} separate when every point of one is farther from the other class than `margin`
  (3) times the 0.99-quantile of the class's own nearest-neighbour spacing.

The count is 2^j for the deepest level whose pairs are all separate. Nearest neighbours come from a uniform grid.

This replaces the research test (`c11_analyze.py`, `merge_refine.py`), which had two problems:

- It split one 2^17-point record into 2^k classes, so at depth 7 each class had 1024 points.
- It compared against the median spacing of the whole record.

Narrow gaps went unresolved and merges were placed early.

## Band merges as homoclinic tangencies

Merge k, from 2^k bands into 2^{k−1}, is the crisis in which the bands touch the saddle Q of period 2^{k−1} that flip k left
behind (Grebogi, Ott and Yorke 1983, *Physica D* 7:181). `bandMergeLevels` locates it as a homoclinic tangency of the
unstable and stable manifolds of Q. In the plane that is the merge to O(b_k), b_k the Jacobian of the level map F^{2^k}:
exactly, the merge is the first contact of the bands, the closure of W^u(P_k), with W^s(Q), generically a heteroclinic
tangency of W^u(P_k) with W^s(Q) (Takahasi 2012, *Comm. Math. Phys.* 312:37, introduction). At the depths computed here b_k is
far below the reported precision. `heteroclinicTangency` and `band_merges` with `"tangency":"heteroclinic"` compute the exact
one ([MAP_RENORMALIZATION.md](MAP_RENORMALIZATION.md)). For each level:

1. It settles on the attracting period-2^{k−1} cycle just before flip k and refines it by Newton. This cycle is Q.
2. It solves for the tangency with `homoclinicTangency` (`HomoclinicTangency.hpp`). The tangency is continued to the merge
   predicted from the flips (`predictMerges`).
   - The unstable manifold of Q has tangencies with the stable manifold other than the first contact with the attractor.
   - Which tangency the search finds depends on the cycle point used as the base of the fundamental domain.
   - The detector tries the cycle points in turn (`saddle_points`, 8). It keeps the tangency nearest the prediction and
     stops once one is within `acceptance` (1e-5, relative to the distance from a_∞).
3. It reports cross-checks:
   - the ratio (a_∞ − a_k)/(m_k − a_∞). It tends to the universal ratio
     5.32441;
   - the ratio ρ_k = (m_k − a_∞)/(a_∞ − a_{k+1}). It tends to 0.8769428.
4. It computes the Lyapunov exponent at the merge from one or more starts, and $2^k\Lambda$. This tends to a universal
   constant (Huberman and Rudnick 1980, *Phys. Rev. Lett.* 45:154).
5. It runs optional checks:
   - band counts at a_∞ + (1 ∓ offset)(m_k − a_∞);
   - the statistical detector alone, by bisection on the band count. It starts from the bracket
     a_∞ + c·(a_∞ − a_k)/5.32441 with c in [0.8, 1.25].

On the pendulum at damping 0.75 with the Taylor map, the detector gives these results:

- Merges 1–5 agree with the 32-digit values of the renormalization report to 3e-11 or better.
- Merges 6 and 7 are new.
- The ratios of successive merges reach 4.66922.
- The ratio (a_∞ − a_k)/(m_k − a_∞) reaches 5.32441, and ρ_6 = 0.876944.
- $2^k\Lambda$ at the merges, from 2 × 10^6 periods and two starts, is 0.68676, 0.68689, 0.68660, 0.68705, 0.68668 and
  0.68599 for k = 2..7, with errors from 0.0002 to 0.0011.

These values agree with $\Lambda_\ast$ = 0.68667. The old statistical detector placed the deep merges too early and gave
0.681, 0.681 and 0.674 at k = 5..7.

## Attractors, basins and crises

| Function | What it does |
|---|---|
| `periodMapCycle` | Newton on P^p(x) = x. It returns the minimal period, the orbit and the multipliers. |
| `attractorCensus` | Settles each start and identifies a cycle by close return. Otherwise it records a chaotic attractor by its sampled points. Equal attractors are merged. |
| `attractorEntryTimes` | The first period after which an orbit stays within `radius` of an attractor for `hold` periods. |
| `escapeRate` | From the survival of entry times, ln N(n) ≈ −κn (Kantz and Grassberger 1985, *Physica D* 17:75). |
| `basinUncertainty` | The fraction f(ε) of random states whose basin changes under a shift of size ε. f(ε) ∝ ε^α, fitted with weights (McDonald, Grebogi, Ott and Yorke 1985, *Physica D* 17:125). |
| `transientLifetimes` | Mean lifetime of chaotic transients past a crisis, and the critical exponent of its scaling (Grebogi, Ott and Yorke 1983; Grebogi, Ott, Romeiras and Yorke 1987, *Phys. Rev. A* 36:5365). |
| `phaseSlips`, `alternatingCorrelationDecay` | Past a two-band merge: slips between the bands, their rate, and the modulus of the alternating autocorrelation. |

## Periodic orbits and window order

`periodicOrbitCensus` finds every periodic orbit up to a period with Newton. It seeds Newton from a grid and from settled
transients, and can continue seeds from a previous parameter value. It returns:

- the prime orbit counts N_p and the saddles;
- the fixed-point counts N(P^n) = Σ_{d∣n} d N_d;
- the estimate ln N(P^n)/n of the topological entropy (Bowen 1971, *Trans. AMS* 153:401).

`logisticUSequence` lists the superstable periods of the logistic map in order of the parameter, up to a period.
`followsUSequence` checks whether a list of observed windows keeps that order (Metropolis, Stein and Stein 1973,
*J. Comb. Theory A* 15:25).

## Queries

All are `dynsyslab-cli analytic` operations with the common fields `system`, `angle_components`, `taylor_order`,
`steps_per_period`, `parameter` (`{"name","values"}`, the driver amplitude by default) and `threads` (at most half the
cores). Their request fields are listed at the top of `workflow/native/src/OrbitCensusQuery.cpp` and
`MergeStatisticsQuery.cpp`.

| Operation | Schema |
|---|---|
| `period_map_lyapunov` | `dynsyslab.period-map-lyapunov/v1` |
| `attractor_census` | `dynsyslab.attractor-census/v1` |
| `basin_uncertainty` | `dynsyslab.basin-uncertainty/v1` |
| `periodic_orbit_census` | `dynsyslab.periodic-orbit-census/v1` |
| `window_order` | `dynsyslab.window-order/v1` |
| `stable_windows` ([example](../../examples/native/pendulum-stable-windows-query.json)) | `dynsyslab.stable-windows/v1` |
| `band_merge_lyapunov` | `dynsyslab.band-merge-lyapunov/v1` |
| `crisis_lifetimes` | `dynsyslab.crisis-lifetimes/v1` |
| `slip_rates` | `dynsyslab.slip-rates/v1` |

The existing `stroboscopic_map` and `band_merges` accept `"integrator":"taylor"`.

```json
{"schema":"dynsyslab.analytic-query/v1","operation":"band_merge_lyapunov",
 "system":{"name":"nonlinear_pendulum","parameters":{"length_m":1,"mass_kg":1,"gravity_m_s2":2.25,"damping_n_m_s":0.75},
           "driver":{"amplitude":2.385,"frequency_hz":0.15915494309189535,"phase_radians":0}},
 "angle_components":[0],"start":[-1.5707963267948966,0],"levels":3,
 "flips":[2.39933894052420,2.42845063828535,2.43468486466195,2.43602129358423],
 "lyapunov":{"transient":30000,"blocks":20,"block_length":10000}}
```

## Tests

- `native/tests/period_map_statistics_tests.cpp` (`dynsyslab_period_map_statistics_tests`) checks:
  - the Taylor map against higher order and against DOP853, and the first flip;
  - Duffing;
  - exponents on both sides of a_∞;
  - band counts 2 and 4;
  - the census and multiplier at (1.8, 2.2), and the uncertainty exponent;
  - N(P^2);
  - the U-sequence;
  - merges 1–3 against recorded values, with both ratios.
- `workflow/native/tests/orbit_census_query_tests.cpp` covers the queries at small sizes.

## Research scripts these replace

These scripts are under `research/pendulum-atlas/runs/numerics-2026-12-19` and the crossover run:

- `pend.c` and `pend.py`
- `duff.c`
- `basin.c`, `census.py`, `basins2.py`
- `unc2.py`, `crisis2.py`
- `c11_scan.py`, `c11_analyze.py`, `merge_refine.py`
- `orbits2.py`, `orbsearch.py`, `c8_dense.py`
- `mss_scan.py`
- `slips.py`, `slips.cpp`, `merge_correlation.py`

Two pieces are not yet ported: the step-halving continuation of `c8_continue` and `slipcrit.cpp`.
