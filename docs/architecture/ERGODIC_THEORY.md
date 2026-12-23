# Classical ergodic theory of one-dimensional maps

`core/IntervalErgodicTheory.hpp` computes the classical ergodic quantities of the maps in
[INTERVAL_MAPS.md](INTERVAL_MAPS.md) and of any scalar orbit series. Three analytic queries expose these tools, and the
Viewer draws their results. Where a quantity is known exactly (`IntervalMap::facts`), each result carries the exact
value beside the computed one. The ergodic partition of flows and sweeps is a separate tool, in
[ERGODIC_PARTITION.md](ERGODIC_PARTITION.md). Spectra of the transfer operator on an explicitly chosen function space
(analytic, C^k, Sobolev, anisotropic), Ruelle-Pollicott resonances and 2-D Ulam are in
[TRANSFER_OPERATORS.md](TRANSFER_OPERATORS.md).

## The tools

| Tool | What it computes | Checks | Reference |
|---|---|---|---|
| `birkhoffAverage` | running mean, batch-means standard error, difference of the two halves | converged when both are below the tolerance | Birkhoff 1931; Schmeiser 1982, Oper. Res. 30:556 |
| `lyapunovExponent` | mean of `$\ln\lvert f^{\prime}(x_n)\rvert$` with the gap carried near the ends | Pesin: `$h_\mu \le \lambda$` | Pesin 1977; Ledrappier 1981; Ruelle 1978 |
| `ulamOperator`, `ulamDensity` | Ulam's matrix on N bins; its fixed density by power iteration | L1 distance to the exact density | Ulam 1960; Li 1976, J. Approx. Theory 17:177 |
| `ulamSpectrum` | leading eigenvalues of the Ulam matrix | 1 is the first; the second modulus is the mixing rate | Dellnitz, Froyland & Sertl 2000; Keller & Liverani 1999 |
| `lapCounts` | laps of `$f^n$`, growth ratios | `$h_{top} = \lim \tfrac1n \ln \ell_n$` | Misiurewicz & Szlenk 1980, Studia Math. 67:45 |
| `kneading` | itinerary of the critical value, zero of the kneading series | `$h_{top} = -\ln s$` | Milnor & Thurston 1988, LNM 1342:465 |
| `blockEntropy` | Shannon entropies of n-blocks of the lap itinerary | rates converge to the metric entropy | Shannon 1948; Kolmogorov 1958; Sinai 1959 |
| `correlationDecay` | normalized autocorrelation, exponential and power-law fits | values below `$3/\sqrt{N}$` are noise | Ruelle 1978; Young 1998, Ann. of Math. 147:585 |
| `returnTimes` | return times to a set, histogram of `$t\mu(A)$` | Kac: mean return `$1/\mu(A)$`; KS distance to `$e^{-s}$` | Kac 1947; Hirata 1993, ETDS 13:533 |
| `recurrencePlot` | recurrence matrix, RR, DET, L, L max, ENTR | diagonal lines mean determinism | Eckmann, Kamphorst & Ruelle 1987; Marwan et al. 2007 |
| `rotationNumber` | `$(F^n(x_0) - x_0)/n$` of the lift | rational on mode-locked plateaus | Poincaré 1885; Arnold 1961 |

Ulam's matrix samples each bin 64 times, multiplied by the bin's stretch `$\lvert f^{\prime}\rvert$` (up to 64 times
more). Without that, the steep branches of the Gauss map near 0 put most of a bin's mass in the wrong place. Ulam's
method converges slowly at a critical point. For the logistic map at r = 4 the L1 error is 0.079, 0.063 and 0.050 at
200, 400 and 800 bins, about `$N^{-1/3}$`. An independent NumPy computation gives the same numbers. The orbit histogram of
a million points is closer, 0.02. The Lyapunov exponent from the Ulam density uses the mean of `$\ln\lvert f^{\prime}\rvert$`
over each bin.

Lap counting merges equal image intervals, so it stays fast for maps whose laps grow exponentially. For a circle
homeomorphism the laps grow polynomially, and the ratio `$\ln(\ell_n/\ell_{n-1})$` reads as about 1/n. The Viewer says
so on the page.

## Queries

Each is an `analytic` query (`dynsyslab-cli analytic query.json`), with examples in `examples/native/`.

- `interval_map_orbit` returns `dynsyslab.interval-map-orbit/v1`: the orbit, its cobweb, the graph of f, the running
  Birkhoff average of x and the Lyapunov exponent, the recurrence plot and its measures, and for circle maps the
  rotation number.
- `interval_map_diagram` returns `dynsyslab.interval-map-diagram/v1`: the orbit (bifurcation) diagram over one
  parameter, and per column the Lyapunov exponent, the topological entropy (kneading for maps with one turning point,
  lap counting otherwise) and the exact values where known. For circle maps it adds the rotation number, the devil's
  staircase.
- `invariant_density` returns `dynsyslab.invariant-density/v1`: the Ulam density, the orbit histogram and the exact
  density; the transfer spectrum; Lyapunov exponents from the orbit, from the density and exact; the metric entropy and
  the Pesin gap; topological entropy by kneading and by laps; correlation decay of x or `$\cos 2\pi x$` against
  `$\lvert\lambda_2\rvert^k$`; and return times to a set with Kac's prediction. The set's measure comes from the exact
  density when there is one, else from the Ulam density, never from the orbit being tested.

```json
{"schema":"dynsyslab.analytic-query/v1","operation":"invariant_density",
 "map":{"name":"logistic_map","parameters":{"r":4}}, "bins":400, "orbit_iterates":1000000}
```

## Viewer pages

Open a result document in the Viewer, or render it with `DynSysLabViewerCli render --source result.json`
(`viewer/native/src/IntervalMapPayload.cpp`).

- Orbit: cobweb (square, with the diagonal and the start), orbit against n, the running averages with the exact
  exponent, and the recurrence plot as a heat map.
- Diagram: the orbit diagram, the Lyapunov exponent against the parameter with the exact curve and zero, the topological
  entropy against the parameter, and for circle maps the rotation number.
- Density: computed densities against the exact one, the spectrum against the unit circle, correlations on a log
  scale against the noise level and `$\lvert\lambda_2\rvert^k$`, return times against `$e^{-s}$`, entropy growth
  against the exact entropy, and a table of the Pesin, entropy and Kac checks.

## Checks in the tests

`native/tests/interval_ergodic_theory_tests.cpp` checks the tools against the exact facts. Among them:

- The arcsine law at r = 4: Ulam L1 error below 0.065, exponent ln 2.
- Kneading entropy 0 before the Feigenbaum point and ln 2 at r = 4.
- Lap entropy ln 3 for the cubic map at a = 4.
- Lévy's exponent for the Gauss map.
- Parry's density and ln β for the golden β-transformation.
- Rotation numbers of rigid rotations.
- The repelling-end trap at degree 4.

`workflow/native/tests/interval_map_query_tests.cpp` runs the three queries through the analytic entry point, and
`viewer/native/tests/interval_map_payload_tests.cpp` checks the Viewer pages.
