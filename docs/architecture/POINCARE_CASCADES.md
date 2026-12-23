# Cascades of autonomous flows on a Poincaré section

A flow $x^{\prime}=f(x)$ with no clock has no stroboscopic map. Its period doublings are those of the return map $P$ to a
section $S$. This page describes the return map with its derivatives, and the operation `poincare_cascade`, which finds
flips, the return-time drift past a flip, and band merges. Its flip table has the same form as `flip_cascade`'s
([FORCED_PERIODIC_ORBITS.md](FORCED_PERIODIC_ORBITS.md)), so `crossover_curve` and `cascade_corrections`
([CASCADE_ANALYSIS.md](CASCADE_ANALYSIS.md)) read it unchanged. All results are numerical evidence, not certificates.

Sources:
- `native/include/dynsyslab/core/PoincareReturnMap.hpp`, `native/src/PoincareReturnMap.cpp`;
- `native/include/dynsyslab/core/PoincareCascade.hpp`, `native/src/PoincareCascade.cpp`;
- `workflow/native/src/PoincareCascadeQuery.cpp`.

The two core files form the library `dynsyslab_poincare`. It is a module of its own, like the other cascade libraries, because
one Windows DLL exports at most 65535 symbols.

## The return map

The section is a hyperplane $n\cdot x=c$ crossed in a chosen direction: $n\cdot f<0$, $n\cdot f>0$, or either.

**Integration.** The state, the variational equation $\Phi^{\prime}=\mathrm{D}f\thinspace\Phi$, the divergence integral
$l^{\prime}=\mathrm{tr}\thinspace\mathrm{D}f$ and the time are integrated together by fixed-step DOP853 (Hairer, Nørsett and
Wanner 1993, section II.10). Liouville's formula gives $\det\Phi=e^{l}$.

**Hénon's step.** When $s=n\cdot x-c$ changes sign in the chosen direction during a step, that step is redone with $s$ as
the independent variable,

$$\frac{\mathrm{d}z}{\mathrm{d}s}=\frac{1}{n\cdot f(x)}\frac{\mathrm{d}z}{\mathrm{d}t},$$

from the value of $s$ before the crossing to $s=0$ (Hénon 1982). The return lands on the section to the integrator's order
with no root finding. The time and the variational matrices come along at the same accuracy.

**Switching planes.** A piecewise-linear field such as Chua's is continuous, but $\mathrm{D}f$ jumps across its kinks. A
fixed-step method integrates that jump only to first order in the step, so multipliers came out wrong by up to 0.25 and
the flips moved with the step. `switching_planes` lists the kink planes. A step that crosses one is redone by Hénon's step
onto the plane, and $\mathrm{D}f$ is taken on the side the step lies on, also at stage points that round onto the plane.
No step then straddles a kink, and the flips no longer depend on the step. The field must be continuous across these
planes, since no saltation matrix is applied.

**Section coordinates.** A point of $S$ is $x=x_c+Ey$, where $E$ is an orthonormal basis of the plane $n\cdot x=0$ and
$x_c=cn/\vert n\vert^2$. When $n$ is a coordinate axis, $E$ is made of the other unit axes, so $y$ is the state without
that component. With $x_1$ the return,

$$\mathrm{D}P=E^{T}\Big(I-\frac{f(x_1)\thinspace n^{T}}{n\cdot f(x_1)}\Big)\Phi E,\qquad \frac{\partial T}{\partial y}=-\frac{n^{T}\Phi E}{n\cdot f(x_1)}.$$

**Determinant.** Write $x_0$ for the start. Then

$$\ln\vert\det\mathrm{D}P\vert=l+\ln\vert n\cdot f(x_0)\vert-\ln\vert n\cdot f(x_1)\vert.$$

Along a cycle the flux terms cancel. The sum of $\ln\vert\det\mathrm{D}P\vert$ over a cycle is therefore the divergence
integral over its flow period, so the area shrink is a property of the flow, not of the section. For Lorenz,
$\mathrm{div}\thinspace f=-(\sigma+1+\beta)$, and the shrink is $(\sigma+1+\beta)T$ exactly.

**Orbits.** `poincarePeriodicOrbit` solves $P^{p}(y)=y$ by Newton's method, with steps capped in norm and halved while the
residual grows. It returns:
- the cycle points;
- the monodromy $\mathrm{D}P^{p}$ and its multipliers;
- the return times and the flow period;
- the sum of $\ln\vert\det\mathrm{D}P\vert$ (`log_det`) and the divergence integral (`log_det_flow`). These agree up to the
  integration error, which makes them a built-in check.

## Operation `poincare_cascade`

```json
{"schema":"dynsyslab.analytic-query/v1","operation":"poincare_cascade",
 "system":{"name":"rossler","parameters":{"a":0.2,"b":0.2,"c":2.5}},"parameter":"c","parameter_range":[2.5,4.3],
 "section":{"component":1,"value":0,"direction":-1},"initial_state":[1,1,0],"step":0.02,
 "levels":5,"initial_step":0.02,
 "return_time_drift":{"level":1,"offsets":[0.01,0.005,0.0025]},
 "merges":{"levels":1,"starts":[4.5069]}}
```

A general section is `{"normal":[...],"offset":c,"direction":d}`. Other options, with their defaults:
- `settle_returns` (500), `max_base_period` (32), `period_tolerance` (1e-4);
- `parameter_tolerance` (1e-12, relative), `orbit_tolerance` (1e-11);
- `max_newton_iterations` (40), `newton_cap` (0.1), `steps_per_level` (12);
- `max_return_time` (1000), `henon_substeps` (1);
- `switching_planes`: a list of planes in the form of `section`, without direction.

**The search.**
1. The orbit from `initial_state` settles for `settle_returns` returns at the first parameter value. Its period is read in
   returns (the base period).
2. The cycle is followed in the parameter. Each flip is bracketed on the sign of $\chi=\det(\mathrm{D}P^{p}+I)$, which
   changes sign at a multiplier $-1$ whether the two multipliers were real or a complex pair before it. It is the same
   test as `flip_cascade`'s (`detail::flipDeterminant` in `FlipCascadeSupport.hpp` is reused, not copied).
3. The bracket is refined by the Illinois method on $\chi$.
4. The doubled cycle is seeded along the $-1$ eigenvector a short step past the flip, at growing amplitudes and both
   signs. The first seed that converges to a cycle of minimal period 2p with every multiplier in the closed unit disc
   wins. If none does, the map is iterated from a small kick and the result is polished.
5. The next level marches in `steps_per_level` steps per expected gap, the last gap over 4.669 (Feigenbaum 1978).
6. A march step that moves the cycle by more than half its splitting, or lands on a cycle of half the period, is halved
   and retried.

**The result** has schema `dynsyslab.poincare-cascade/v1`. Per flip it gives:
- `period` (in returns), `parameter_value`, the multipliers and their product;
- `log_det`, `log_det_flow`, `shrink_s` (minus `log_det`), `flow_period` and the return times;
- the cycle in section coordinates, its first point in state coordinates, the flip vector, and the splittings.

It also gives:
- `delta_ratios`, and the `crossover` table of rows `{m, period, delta, s}` with $m=\log_2(p/p_0)$, as `flip_cascade` writes
  it;
- `accumulation_aitken`, from the last three flips;
- `stop`, which says why and where the search ended.

### Return-time drift

At a flip of a forced system the doubled orbit's period is exactly twice the parent's, because both are multiples of the
forcing period. A flow has no such constraint. Past an autonomous flip, let $\Lambda<-1$ be the parent cycle's flip
multiplier and $\sigma=\ln\vert\Lambda\vert/T_p$ its expansion rate. Then

$$\frac{T_{2p}}{2T_p}-1=-\frac{q}{k}\thinspace\sigma+O(\sigma^2).$$

Here $q/k$ is a ratio of normal-form coefficients of the flip: the coupling of the return time to the square of the
amplitude, over the cubic coefficient. `return_time_drift` measures $-(T_{2p}/(2T_p)-1)/\sigma$ at the given offsets past
the flip of level `level`. It reports the limit extrapolated linearly from the two smallest offsets.

### Band merges

Past the accumulation point, the merge of $2^k$ bands into $2^{k-1}$ is located as a homoclinic tangency of the cycle $Q$ that
flip $k$ left behind (Grebogi, Ott and Yorke 1983). That is the merge to $O(b_k)$, $b_k$ the Jacobian of the level map; the
exact planar merge is the heteroclinic tangency of $W^u(P_k)$ with $W^s(Q)$, which `heteroclinicTangency` locates
([MAP_RENORMALIZATION.md](MAP_RENORMALIZATION.md)). For a three-dimensional flow the return map is planar, so the core routine
`homoclinicTangency` (`core/HomoclinicTangency.hpp`) applies to it through `poincarePlanarFamily`. It is the same
fold-on-the-unstable-manifold test as `band_merges` and the research driver `flowmerge.cpp`. It does not scan for a gap
between sampled bands, which is biased because the attractor's edge is visited rarely.

The merges are searched from the merges predicted by the flips (`predictMerges`, which needs four flips) or from
`merges.starts`. Other options: `segment` (default $0.005\cdot2.5029^{-(k-1)}$), `samples` and `max_images`. Each row
reports the merge parameter and its refinement, the saddle and its multipliers, the homoclinic crisis exponent (the
heteroclinic one, $\tfrac12+x$, is the case of an exact merge; see MAP_RENORMALIZATION.md), and the
ratio $\rho_k=\vert m_k-c_\infty\vert/\vert c_\infty-c_{k+1}\vert$ when the accumulation point is known.

## Systems and sections used in the tests

| System | Parameters | Section | Cascade |
|---|---|---|---|
| Rössler (Rössler 1976) | $a=b=0.2$, parameter $c$ | $y=0$, $y$ decreasing | increasing $c$ from 2.5 |
| Lorenz (Lorenz 1963) | $\sigma=10$, $\beta=8/3$, parameter $\rho$ | $z=98.5$, $z$ decreasing | decreasing $\rho$ from 100 |
| Chua (Matsumoto 1984) | $\beta=28$, $m_0=-1.143$, $m_1=-0.714$, parameter $\alpha$ | $y=0$, $y$ decreasing; switching planes $x=\pm1$ | increasing $\alpha$ from 13 |

## Checks

`native/tests/poincare_cascade_tests.cpp` and `workflow/native/tests/poincare_cascade_query_tests.cpp`:
- **Return map.** $\mathrm{D}P$ and $\partial T/\partial y$ agree with central differences to $4\cdot10^{-9}$, on a coordinate
  section and on a tilted one. The determinant agrees with the Liouville form to $10^{-11}$.
- **Liouville along cycles.** `log_det` and `log_det_flow` agree to $10^{-10}$. For Lorenz both equal
  $-(\sigma+1+\beta)T$.
- **Rössler.** $c_1=2.8324450279$, the value the Taylor-series driver found by Newton's method on the cycle
  (2.8324450278629). The next flips are $c_{2..6}$ = 3.8373581684, 4.1242147321, 4.1869969994, 4.2005372930, 4.2034406287.
  These agree with the survey's extrapolated flips to within its fit spread, and halving the step moves them by less
  than $10^{-11}$. The ratios $\delta$ are 3.5032, 4.5691, 4.6367 and 4.6637.
- **Return-time drift.** Past $c_1$, the ratio $-(T_2/(2T_1)-1)/\sigma$ is 0.146378, 0.146823 and 0.147046 at
  $c-c_1$ = 0.01, 0.005 and 0.0025. These are the Taylor driver's numbers to every printed digit, and the limit is
  $q/k\approx0.1473$.
- **First Rössler merge.** The homoclinic tangency is at $c=4.506989346$. The survey's gap scan gave 4.5069934, biased by
  $4\cdot10^{-6}$ as expected.
- **Lorenz.** The base period is three returns, and $\rho_1=99.9796511055$, $\rho_2=99.6285454218$. The survey gave
  99.9796667 (fit spread $10^{-5}$) and 99.6285456.
- **Chua.** With the switching planes, $\alpha_{1..5}$ = 13.1355633064, 13.5752825319, 13.6644481163, 13.6833635488,
  13.6874066939, with ratios 4.9315, 4.7139 and 4.6784. They agree with the survey to $2\cdot10^{-6}$ and do not change
  when the step is halved.
- **Crossover.** The query's `crossover` table is read by `crossover_curve` as it stands.

**Cost.** A variational return of the Rössler flow takes about 1.5 ms. Building a catalogue system takes about 0.1 s, and
the search builds one per parameter value it visits, so that dominates the run time. The tests take about 40 s and 75 s.

## References

- M. Hénon, On the numerical computation of Poincaré maps, *Physica D* 5 (1982) 412–414.
- O. E. Rössler, An equation for continuous chaos, *Phys. Lett. A* 57 (1976) 397–398.
- E. N. Lorenz, Deterministic nonperiodic flow, *J. Atmos. Sci.* 20 (1963) 130–141.
- T. Matsumoto, A chaotic attractor from Chua's circuit, *IEEE Trans. Circuits Syst.* 31 (1984) 1055–1058.
- M. J. Feigenbaum, Quantitative universality for a class of nonlinear transformations, *J. Stat. Phys.* 19 (1978) 25–52.
- C. Grebogi, E. Ott and J. A. Yorke, Crises, sudden changes in chaotic attractors, and transient chaos, *Physica D* 7
  (1983) 181–200.
- E. Hairer, S. P. Nørsett and G. Wanner, *Solving Ordinary Differential Equations I*, 2nd ed. (Springer, 1993).
