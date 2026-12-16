# Certificate of an infinite period-doubling cascade

`core/CascadeCertificate.hpp` proves, for x″ + βx′ + a sin x + c₁x + c₃x³ = b₀ + κγ cos(ωt + φ) with given numbers (driven pendulum,
Duffing oscillator, biased Josephson junction), that flips of orbits of least period q·2^m exist for every m between two parameter
values. The theorem and its proof are in
`docs/reports/koopman-renormalization-2026-12/INFINITE_CASCADE.md`. It needs three checks on a rectangle D of the
period map P:

| part | condition | check |
|---|---|---|
| `isolation` | for every γ of the range, no periodic orbit in D, and no limit of periodic orbits, touches its edge | the range is cut into tiles; per tile the boxes on cycles stay at least one box away from the edge; a tile that fails is halved |
| `start` | at the lower γ, one attracting fixed point is the only periodic orbit in D | one component; P contracts on its convex hull; a Krawczyk step gives the fixed point |
| `end` | at the upper γ, no attracting orbit in D has period 2^j | each component is all saddles, or is visited with a cyclic period that is not a power of 2 |

That is the attractor route (q = 1). The **horseshoe route** (`"route":"horseshoe"`) needs instead an empty `start` (no periodic
orbit in D at one end) and an `end` where every component is saddles and an orbit of odd least period q (`orbit_period`) with
multiplier larger than 1 is proved by a Krawczyk step. Then flips of least period q·2^m exist for every m. It is the cheap route:
D can be a few small patches around a periodic window, from before its saddle-node to past its crisis. The theorem is Theorem A of
`docs/reports/koopman-renormalization-2026-12/THEORY.md`.

## Method

1. D is divided into equal boxes. `core/ValidatedOscillator.hpp` encloses P and DP on each.
2. A directed graph gets an arrow wherever an image can meet a box. Only boxes on cycles are kept and halved again (Dellnitz &
   Junge 2002; Kalies, Mischaikow & VanderVorst 2005). Every periodic orbit, and every limit of periodic orbits (the chain-recurrent set), lies in the strongly connected
   components; an invariant set in general need not, and the theorem uses only periodic orbits.
3. The cyclic period of a component (the greatest common divisor of its cycle lengths) divides the period of every orbit in it.
4. Saddles: in each box, a cone |normal| ≤ K|direction| about an approximate unstable direction. The smallest K that the
   derivative preserves are found by iteration, then verified with outward rounding. Growth along every cycle is proved by
   potentials on the graph, so a step that contracts is allowed if its neighbours make up for it. If that fails, the cones are
   tried again about the direction each box stretches most: then the normal is the contracted direction, which turns slowly even
   where the unstable manifold folds.
5. `derivative_split` (end part) bounds DP on each box on a cycle as the hull over s×s pieces, which removes most of the wrapping.
6. `patches` replaces the rectangle by a union of rectangles, each with its own grid; `angular` compares x modulo 2π, so orbits
   that rotate are periodic.

## Use

```json
{"schema":"dynsyslab.analytic-query/v1","operation":"cascade_certificate",
 "map":{"a":2.25,"kappa":2.25,"omega":1,"beta":0.75},"gamma":[1.03,1.0902],"domain":[[-1.05,-0.03],[2.60,3.12]],
 "start":{"grid":64,"refinements":8},"end":{"grid":128,"refinements":6,"steps_per_period":48},
 "isolation":{"tiles":80,"grid":64,"refinements":3,"max_depth":7},"parts":["start"],"threads":4}
```

Run it with `dynsyslab-cli analytic <query.json>`. `parts` chooses the work; without it all three run. On six threads of the
laptop `start` takes under a minute, `end` about four minutes, and `isolation` about an hour. The result,
`dynsyslab.cascade-certificate/v1`, has `proved` only when all three parts were asked for and hold.

**Choosing the end points.** The lower one is where the attractor is a fixed point. The upper one should lie in a periodic window
whose period is not a power of 2, past its saddle-node and before its crisis; there the rest of the chaotic set is
hyperbolic. D must contain one attractor of a mirror pair and not the symmetric orbit between them.

**Horseshoe route, example.** `docs/reports/koopman-renormalization-2026-12/queries/cascade-certificate-pendulum-beta1.5.json`
proves flips of least period 3·2^m at damping 1.5, for γ between 2.07068 and 2.08800 (16 minutes on four threads). Three patches
surround the orbits of the period-3 window from its saddle-node to the point where its inner orbit has multiplier −4.2.

Windows and patches were found with a research program kept outside the repository.
Other forces: `"map":{"a":0,"linear":-1,"cubic":1,...}` (double-well Duffing), `"bias":0.3` with `"angular":true` (junction).

**Limits.** Planar maps with positive damping. Failure means undecided, not false. The certificate does not give δ.

Tests: `native/tests/cascade_certificate_tests.cpp`.

## References

- Dellnitz, M., Junge, O. In Handbook of Dynamical Systems 2 (2002) 221.
- Kalies, W., Mischaikow, K., VanderVorst, R. Found. Comput. Math. 5 (2005) 409.
- Mallet-Paret, J., Yorke, J. A. J. Differential Equations 43 (1982) 419.
- Sander, E., Yorke, J. A. Ergodic Theory Dynam. Systems 31 (2011) 1249.
- Yorke, J. A., Alligood, K. T. Bull. Amer. Math. Soc. 9 (1983) 319.
