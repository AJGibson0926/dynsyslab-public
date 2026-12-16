# One-dimensional maps

The core library holds twelve families of one-dimensional maps `$x_{n+1} = f(x_n)$`. They are library systems of family
`map`, listed in the Solver's system browser under "Discrete-time maps". A map solve iterates them into trajectory
archives, and the analytic queries of [ERGODIC_THEORY.md](ERGODIC_THEORY.md) compute their ergodic theory.

| Identifier | Map | Parameters (default) | Reference |
|---|---|---|---|
| `logistic_map` | `$rx(1-x)$` on [0, 1] | r (4) | May 1976, Nature 261:459 |
| `tent_map` | `$s\min(x, 1-x)$` | s (2) | Collet & Eckmann 1980 |
| `doubling_map` | `$bx \bmod 1$` (Bernoulli shift) | b (2) | Lasota & Mackey 1994, sec. 4.1 |
| `beta_transformation` | `$\beta x \bmod 1$` | beta (golden mean) | Rényi 1957; Parry 1960 |
| `gauss_map` | `$1/x \bmod 1$` | none | Khinchin 1964; Lasota & Mackey 1994, sec. 6.5 |
| `sine_map` | `$a\sin(\pi x)$` | a (1) | Collet & Eckmann 1980 |
| `cubic_map` | `$ax^3 + (1-a)x$` on [−1, 1] | a (4) | Skjolding et al. 1983, SIAM J. Appl. Math. 43:520 |
| `circle_map` | Arnold's standard circle map | omega (0.60666, golden-mean winding), k (1) | Arnold 1961; Shenker 1982, Physica D 5:405 |
| `manneville_pomeau` | `$x + x^{1+\alpha} \bmod 1$` | alpha (0.5) | Pomeau & Manneville 1980; Liverani, Saussol & Vaienti 1999 |
| `chebyshev_map` | `$T_n(x) = \cos(n\arccos x)$` | n (2) | Adler & Rivlin 1964, Proc. Amer. Math. Soc. 15:794 |
| `unimodal_map` | `$1 - a\lvert x\rvert^{z}$` on [−1, 1] | a (2), z (4) | Collet & Eckmann 1980; van der Weele et al. 1987 |
| `lorenz_map` | `$\mathrm{sign}(x)(a\lvert x\rvert^{\nu} - 1)$` | a (2), nu (0.8) | Guckenheimer & Williams 1979; Rovella 1993 |

The circle map is

$$
f(x) = x + \Omega - \frac{K}{2\pi}\sin(2\pi x) \bmod 1 ,
$$

with Ω = `omega` and K = `k`.

Each map states what is known about it exactly, for the parameters given (`IntervalMap::facts`, with the source cited):

- The logistic map at r = 4 has the arcsine density, Lyapunov exponent and entropy ln 2 (Ulam & von Neumann 1947).
  Below the Feigenbaum accumulation point its entropy is 0.
- The tent map with slope s has entropy ln s, and its density is 1 at s = 2.
- The doubling map has density 1 and exponent ln b.
- The β-transformation has Parry's density, with entropy ln β (Parry 1960; Hofbauer 1978).
- The Gauss map has Gauss's density, Lévy's exponent `$\pi^2/(6\ln 2)$` and infinite entropy (Lévy 1929).
- Chebyshev maps have the arcsine density on [−1, 1] and entropy ln n (Adler & Rivlin 1964). The cubic map at a = 4 is
  `$T_{3}$`.
- The unimodal map at a = 2 has entropy ln 2, and z = 2 is the full logistic map in other coordinates.

Where nothing is known in closed form the fact is left empty, and the tools estimate it instead.

## Two floating-point traps

Plain iteration in doubles goes wrong for two kinds of map, and the orbits here avoid both
(`native/include/dynsyslab/core/IntervalMaps.hpp`).

1. **Rounding onto a repelling end.** For a unimodal map of degree 4 or more, an orbit point near the critical point
   gives `$2\lvert x\rvert^4$` below the rounding of 1. The image rounds to 1 and then to the fixed point −1, which is
   repelling but which rounding never leaves. From 1e-5, plain iteration of `$1-2\lvert x\rvert^4$` sits at −1 after
   two steps. Each orbit point carries the gap 1 − |x|, so the true distance to the end grows by 8 each step and the
   orbit leaves. The logistic, sine, cubic, Chebyshev and Lorenz-like maps carry their gaps the same way.
2. **Bit-shift maps.** `$2x \bmod 1$` and the tent map at s = 2 shift the binary digits of a double, so every orbit
   reaches 0 within about 60 steps (Lanford 1998, Experiment. Math. 7:317). A double has a finite continued fraction, so
   the Gauss map also reaches 0. Orbits of these maps get a uniform jitter of `$2^{-50}$` per step. By the shadowing
   lemma (Anosov 1967; Bowen 1975) the result is a true orbit of a nearby point, and its statistics are those of the
   invariant measure.

## In the library and in solves

`core/IntervalMapSystems.hpp` registers the maps as systems of family `map`, so `availableSystems()` and the Solver's
browser list them under "Discrete-time maps". `resolveIntervalMapSystem` fills in the defaults, checks each parameter
against its range and checks the start against the domain.

A solve job with such a system (`workflow/native/src/MapSolve.cpp`) archives the orbit from `time.start` to `time.stop`,
one point per step, with the usual hierarchy. Initial conditions take one of three modes:

- `explicit`: values `[x0, ...]`.
- `random`: uniform on the domain, from a `seed`.
- `default`: the map's standard start, then starts spread evenly over the domain.

```json
{"schema":"dynsyslab.compute-job/v1","kind":"solve","label":"logistic",
 "system":{"name":"logistic_map","family":"map","parameters":{"r":3.9}},
 "time":{"start":0,"stop":10000,"output_step":1},
 "initial_conditions":{"mode":"random","seed":1,"count":8},
 "archive":{"enabled":true}}
```

Maps are not controlled, and parameter sweeps of maps go through the `interval_map_diagram` query instead of the ODE
sweep engine.

Tests: `native/tests/interval_ergodic_theory_tests.cpp` (maps, traps, exact facts) and
`workflow/native/tests/map_solve_tests.cpp` (catalogue and solves).
