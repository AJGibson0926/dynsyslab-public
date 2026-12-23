# Cascade analysis: the crossover curve and the corrections

The flip ratios of a period-doubling cascade in a planar map, or in the period map of a forced planar flow, depend on one
number beyond the first levels: the area shrink of the flipping orbit,

$$s_m=-\ln\det\mathrm{D}F^{2^m}$$

along the orbit of period $2^m$. The ratio $\delta_m=(a_m-a_{m-1})/(a_{m+1}-a_m)$ around that flip follows a universal
curve $D(s_m)$. The curve falls from the area-preserving value 8.7211 at $s=0$ (Benettin, Cercignani, Galgani and Giorgilli
1980; Greene, MacKay, Vivaldi and Feigenbaum 1981) to Feigenbaum's 4.6692 (Feigenbaum 1978; Collet, Eckmann and Koch 1981).
It dips just below 4.6692 near $s\approx8$ (Zisook 1981; van der Weele, Capel, Calkoen and Post 1986; Quispel 1985). This
page describes the operations that measure that curve and the corrections to it. All results are numerical evidence, not
certificates.

Sources: `native/include/dynsyslab/core/CascadeAnalysis.hpp`, `native/src/CascadeAnalysis.cpp`,
`workflow/native/src/CascadeAnalysisQuery.cpp`. Inputs come from `flip_cascade`
([FORCED_PERIODIC_ORBITS.md](FORCED_PERIODIC_ORBITS.md)) and `map_cascade` ([MAP_RENORMALIZATION.md](MAP_RENORMALIZATION.md)).
Both report `"shrink_s"` per flip and a `"crossover"` table of $(m,s_m,\delta_m)$.

## Operation `crossover_curve`

```json
{"schema":"dynsyslab.analytic-query/v1","operation":"crossover_curve",
 "henon_grid":{"c_min":1.2e-4,"c_max":0.5,"per_octave":4},"levels":13,"min_level":4,"max_level":10,"bin_width":0.125,
 "runs":[<flip_cascade result>, <map_cascade result>, {"label":"x","m":[1,2],"s":[0.1,0.2],"delta":[8.6,8.5]}],
 "henon_reference_levels":9,"law_min_level":1,"even_fit":{"s_max":0.35}}
```

**The curve.** The Hénon cascades (Hénon 1976) at constant log-Jacobian $c$, with $b=-e^{-c}$ (`"henon_c"` or
`"henon_grid"`), have $s_m=2^mc$. Their points with `min_level` ≤ m ≤ `max_level` are binned in $\log_2s$ and averaged to
give $D(s)$. Outside the table, $D$ is 8.7211 below and 4.6692 above. A stored table can be given instead as
`"curve":{"log2_s":[...],"D":[...]}`.

**What is reported.**
- `spread_same_s`: the largest disagreement between different cascades at equal $s$.
- `midpoint`: the $s_{1/2}$ where $D$ crosses the mean of the two limits, and the area $e^{-s_{1/2}}$ an orbit period keeps
  there.
- `minimum`: the minimum of $D$ and where it lies.
- `even_fit`: the fit $\delta_c-D=\kappa s^2-\kappa_4s^4$ over the points with $s\le$ `s_max`, beside a fit in $s$ and $s^2$
  whose linear coefficient should vanish. $D$ is even in $s$ because $F$ and $F^{-1}$ flip at the same parameters, while
  $s(F^{-1})=-s(F)$.

**Per run and level.** Each row gives:
- the deviation $e_m=\delta_m-D(s_m)$;
- the products $A_m=e_m\prod_{k\le m}D(s_k)$ and $K_m=A_m/(D(1+D))$;
- up to `henon_reference_levels`, the Hénon ratio at the same level and the same shrink (the cascade with $c=s_m/2^m$),
  and the residual $r_m=\delta_m-\delta_m^{\text{Hénon}}$, which holds only the two systems' non-universal parts.

**Correction laws.** `correction_laws` fits two laws, each by one constant over the rows with m ≥ `law_min_level`, and
reports each law's rms:

$$e_m=\frac{A}{\prod_{k\le m}D(s_k)},\qquad e_m=\frac{K\,D(s_m)\big(1+D(s_m)\big)}{\prod_{k\le m}D(s_k)}.$$

The second law comes from writing the flip gaps through a flip curve $\Xi$ of the renormalization path. With

$$w(s)=\Xi(s)-\frac{\Xi(2s)}{\delta_c},$$

the first-order shift of $\mu_{m-1}-\mu_{m+1}$ carries the factor $D(1+D)$.

**From a flip curve.** `"flip_curve":{"sigma":[...],"Xi":[...],"s":[...]}` returns $D(s)=\delta_c\thinspace w(s/2)/w(s)$ at the given
$s$ (default: the curve's bins), with $\Xi$ interpolated linearly, beside the measured curve. The operator computation of
$\Xi$ itself is not in the pipeline. Give $\Xi$ as a table.

## Operation `cascade_corrections`

```json
{"schema":"dynsyslab.analytic-query/v1","operation":"cascade_corrections",
 "report":<map_cascade or flip_cascade result>,
 "curve":{"log2_s":[...],"D":[...]},
 "decomposition":{"terms":[8,9,10],"top":15},
 "log_periodic":{"x":[...],"y":[...],"period":1.5410,"harmonics":[0,1,2],"x_max":[1e-3,1e-4]}}
```

The flip parameters come from `"report"`, or from `"parameters"` as decimal strings, `[hi, lo]` pairs or numbers. The
shrinks come from the report or from `"s"`.

**Ratios.** Each $\delta_m$ is compared with $D(s_m)$ from the curve, or with the constant `"D"` (default 4.6692). Each row
gives $e_m$, $A_m$ and $K_m$, and `correction_laws` fits the two laws above.

**Limits.**
- `aitken`: the limit $x_2-(x_2-x_1)^2/((x_2-x_1)-(x_1-x_0))$ of each triple of successive flips.
- `limit_by_ratio`: $a_K+(a_K-a_{K-1})/(D-1)$.

**Decomposition.** At each number of terms,

$$a_k=a_\infty+\sum_jc_j\mu_j^k$$

is solved in double-double from the deepest levels up to `top` (Feigenbaum 1979; Collet and Eckmann 1980). The default
exponents are $1/\delta$ times 1, $1/\delta$, $\ell_2$, $1/\delta^2$, $\ell_2/\delta$, $\ell_2^2$, $\ell_3$, and so on.
Here $\ell_2=-0.123652712$ and $\ell_3=-0.057307021$ are the leading nontrivial contracting eigenvalues of the doubling
renormalization (operation `renormalization_modes`). `"exponents"` replaces the basis, and `"limit"` fixes $a_\infty$ (as for
merges). The result reports $C=c_1$, $A=c_2/c_1$, $B=c_3/c_1$, and the spread of $a_\infty$ between term counts.

**Log-periodic fits.** The model is

$$\ln y=c_0+\chi\ln x+\sum_{h=1}^{H}\Big(a_h\cos\frac{2\pi h\ln x}{P}+b_h\sin\frac{2\pi h\ln x}{P}\Big),$$

fitted on the points with $0<x\le$ `x_max`. The result gives $\chi$ with its standard error and the rms. $H=0$ is the plain
power-law slope. This is the fit of a scaling exponent with a log-periodic factor, such as a Lyapunov exponent near the
accumulation point with $P=\ln\delta$.

## Systems with a variable Jacobian

The Duffing oscillator takes an optional nonlinear damping `"damping_cubic"` $\varepsilon$:

$$x^{\prime\prime}+\delta(1+\varepsilon x^2)x^{\prime}-\alpha x+\beta x^3=u.$$

The parameter is recorded only when it is set, so existing parameter sets keep their fingerprints. The catalogue's principal
eigenfunctions require it to be zero. With `henon_variable`, this tests the area-shrink variable when $\det$ varies along the
orbit. $s$ is then measured on the orbit, and $s_{m+1}/s_m\to2$ only in the limit.

## Checks

The checks are in `native/tests/cascade_crossover_tests.cpp` and `workflow/native/tests/cascade_analysis_query_tests.cpp`:
- **Hénon, $b=-1$.** The ratios reach 8.72110.
- **Hénon, $c=\beta T$ at $\beta=0.005$.** $\delta_{3..6}$ = 8.5883, 8.2475, 7.2549, 5.6819.
- **Pendulum.** At $\beta=0.75$, $\gamma_1=1.0663728624552$. At $\beta=0.02$, the ratios 8.630, 8.254, 7.255, 5.682, 4.775,
  with no flip missed.
- **Even fit.** $\kappa=2.068\pm0.03$.
- **Logistic decomposition.** $a_\infty$ to 20 digits.
- **Flip curve.** $D$ is reproduced from a sampled $\Xi$.
- **Log-periodic fit.** The exponent is recovered from synthetic data.
