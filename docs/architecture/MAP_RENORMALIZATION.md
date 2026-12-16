# Period doubling in map families, renormalization modes and the half-period map

Three tools for quantitative renormalization studies. All are numerical evidence, not certificates.

## Map cascades in double-double arithmetic

`core/MapCascade.hpp` (library `dynsyslab_numerics`) follows the period-doubling cascade of a one-parameter family of maps in
double-double arithmetic (`numerics/DoubleDouble.hpp`, about 32 digits; Dekker 1971; Hida, Li & Bailey 2001), so that flips
and band merges can be followed to levels where the corrections to Feigenbaum scaling fall below double precision.

| Family | Map | Critical point |
|---|---|---|
| `logistic` | a x (1 − x) | 1/2 |
| `quadratic` | 1 − a x² | 0 |
| `sine` | a sin(πx) | 1/2 |
| `quartic_quadratic` | 1 − a x² + ε x⁴ | 0 |
| `henon` | (x, y) ↦ (1 − a x² + y, b x) | — |

- **Flips.** The flip of level k is the parameter a_k where the period-2^(k−1) orbit has a multiplier −1. Newton's method
  on (z, a) solves f^p(z) = z, det(Df^p(z) + I) = 0, with the monodromy and its derivatives in z and a propagated along the
  orbit (Feigenbaum 1978; Derrida, Gervois & Pomeau 1979; Collet, Eckmann & Koch 1981 for the Hénon map). The search marches
  to each flip from the doubled orbit and predicts the next gap by δ.
- **Merges** (one-dimensional families). 2^k bands merge into 2^(k−1) at the Misiurewicz parameter where f^(3q)(c),
  q = 2^(k−1), lands on the repelling orientation-reversing period-q orbit: the q-fold renormalization is at its 2 → 1 merge,
  where g³(c) is g's fixed point (Lorenz 1980; Misiurewicz 1981). Newton's method on f^(4q)(c) − f^(3q)(c) = 0 starts from
  a∞ + ρ∞ (a∞ − a_(k+1)), ρ∞ = 0.876943, and reports the multiplier of the orbit it lands on (it must be below −1).
- **Renormalizations** of a map symmetric about c: g_k(x) = (f^(2^k)(c + L_k x) − c) / L_k, L_k = f^(2^k)(c) − c, so that
  g_k(0) = 1 (Collet & Eckmann 1980).

Compiled gate: analytic query operation `map_cascade`:

```json
{"schema":"dynsyslab.analytic-query/v1","operation":"map_cascade",
 "family":{"name":"logistic"},"parameter_start":2.8,"parameter_step":0.01,"levels":18,"merges":15}
```

The result, `dynsyslab.map-cascade/v1`, gives per flip the period, a_k (as a double and as the pair [hi, lo]), an orbit point
and, for the Hénon map, the other multiplier (−det = −(−b)^p); the Aitken accumulation a∞; the ratios δ_k and δ_k − δ; the
rescaled positions s_k = (a∞ − a_k) δ^(k−1) / (a∞ − a_1); per merge m_k, the landing point and its orbit multiplier; and
ρ_k = (m_k − a∞)/(a∞ − a_(k+1)). Read the [hi, lo] pairs exactly (for example as Decimal(hi) + Decimal(lo)) for deep levels.

## Renormalization modes

`core/RenormalizationModes.hpp` computes the fixed point g* of (Rg)(x) = α g(g(x/α)), α = 1/g(1), on even maps normalized by
g(0) = 1, and the spectrum of DR at g*:
- g is a Chebyshev series in t = 2x² − 1 whose basis functions vanish at 0; the fixed-point equation is collocated at
  Chebyshev nodes and solved by Newton's method with the analytic derivative
  DR h(x) = α h(g(y)) + α g′(g(y)) h(y) + α² h(1) [g′(g(y)) g′(y) y − g(g(y))], y = x/α
  (Feigenbaum 1979; Lanford 1982).
- The leading real eigenvalues come with right and left eigenvectors. Each is classified as `unstable` (δ), `coordinate_change`
  (α^(−2m): the eigenvector is an infinitesimal conjugacy u_m = g′x^(2m+1) − g^(2m+1) − (xg′ − g), which moves no flip or
  merge) or `nontrivial` (an irrelevant direction that does move them).
- With a family and its accumulation parameter, the query also returns the coordinates c_j(k) = w_j · (g_k − g*) of the
  renormalizations along each mode, and c_j(k)/λ_j^k. Their limit is the family's projection onto mode j.

Compiled gate: analytic query operation `renormalization_modes` with `terms` (Chebyshev terms, default 16; far more lose digits to rounding), `modes`, and
optionally `family`, `parameter` (a decimal string, read to double-double) and `levels`. Result:
`dynsyslab.renormalization-modes/v1`. `core/FeigenbaumFixedPoint.hpp` solves the same fixed-point equation with a
finite-difference DT; this module adds the analytic DR, the left eigenvectors, the conjugacy classification and the family
coordinates.

## Event jets and the complete set of universal constants

`core/UniversalJets.hpp` generalizes the amplitudes. The parametrization method (Cabré, Fontich & de la Llave 2003) gives the
slow–unstable manifold K(u, v) of renormalization, with R K(u, v) = K(δu, λv) for the expanding eigenvalue δ and the first scaling fields
λ_j. Each event surface meets it in a graph u = H_E(v), and the Taylor coefficients H_E,n are computed by Newton's method in jet
arithmetic. The universal constants are the combinations of the H_E,n that rescaling the eigenfunctions leaves unchanged. Gauge fixed on
the flips, they are the positions and I_E,n = (H_E,n/H_E,0)/∏_j(H_flip,e_j/H_flip,0)^n_j. The smallest distance from δ^p λ^n to an
eigenvalue of DR(g) is reported as the resonance margin.

Compiled gate: analytic query operation `universal_jets` with `terms` (16..36, default 24), `modes` (1..3, default 2) and `order`
(1..3, default 2). Result: `dynsyslab.universal-jets/v1`. Theory: `docs/reports/koopman-renormalization-2026-12/KOOPMAN_UNIVERSALITY.md`,
sections 2b–2d. Test: `native/tests/cascade_certificate_tests.cpp`. Shared series code: `native/src/RenormalizationSeries.hpp`.

## Universal amplitude ratios

`core/UniversalAmplitudes.hpp` computes, from the operator alone, the numbers that every family shares beyond δ and α. An event (a flip, a
band merge, a superstable orbit, a window) is a surface in the space of maps that crosses the unstable manifold W^u(g*). Its
position there gives the ratios C_M/C_F and ρ; its slope along an eigenvector e_j carried along W^u gives the ratio of the
corrections B_j λ_j^k, for example 2.951007 for merges over flips along λ₂ = −0.1236527126. W^u is a Taylor series (the
parametrization method) in double-double arithmetic. Directions that only change coordinates give 0 and are reported as such.

Compiled gate: analytic query operation `universal_amplitudes` with `terms` (default 24) and `modes` (default 4). Result:
`dynsyslab.universal-amplitudes/v1`. Derivation and checks: `docs/reports/koopman-renormalization-2026-12/INFINITE_CASCADE.md`,
section 5. Tests: `native/tests/cascade_certificate_tests.cpp`.

## Spectrum of other renormalization operators

`core/RenormalizationSpectrum.hpp`: R f(x) = f^n(s x)/s, s = f^n(0), on maps f(x) = Σ cᵢ|x|^(zi) with f(0) = 1, for a turning point of
degree z = 2 or 4 and period doubling (n = 2) or tripling (n = 3). The fixed point comes from the accumulation of superstable
parameters of 1 − a|x|^z, renormalized and then solved by Newton's method in double-double arithmetic; the eigenvalues of DR(g) come
from the QR algorithm, and only those on which two truncations agree are reported. Each eigenvalue is labelled `expanding` (δ),
`coordinate_change` (α^-k: a change of coordinates, invisible in every observable) or `scaling` (a correction to scaling, with
exponent ln|λ|/ln δ). References: Feigenbaum 1978; Collet, Eckmann & Lanford 1980; Derrida, Gervois & Pomeau 1979; Varin 2011
(arXiv:1202.4672). Compiled gate: analytic operation `renormalization_spectrum` with `degree`, `tupling`, `terms` (20–60).
Result: `dynsyslab.renormalization-spectrum/v1`. What the eigenvalues mean is in
`docs/reports/koopman-renormalization-2026-12/THEORY.md`, section 3.

## Half-period map

`core/HalfPeriodMap.hpp`: for x′ = f(x) + B(x) A cos(2πt/T + φ) with a reflection S (diagonal signs, default −I) such that
S f(x) = f(Sx) and S B(x) = −B(Sx), the map Q(x) = S φ_(0→T/2)(x) satisfies Q∘Q = P and commutes with P (Swift & Wiesenfeld
1984). Q permutes the attractors of P: a symmetric attractor is Q-invariant, an asymmetric one has the mirror twin Q(A). On a
twin pair the twin index is a Koopman eigenfunction of Q with eigenvalue −1 (tower lemma, period 2); a symmetry-increasing
crisis (Chossat & Golubitsky 1988) moves that eigenvalue inside the unit circle.

The flow is integrated by fixed-step DOP853 with the variational equation. `halfPeriodDefect` measures |Q(Q(x)) − P(x)|,
which vanishes exactly when the symmetry holds. `halfPeriodOrbit` solves Q^p(x) = x by Newton's method (an odd p is a
symmetric orbit of P), and `halfPeriodIterates` returns Q-orbits for Koopman fits.

Compiled gate: analytic query operation `half_period_map` with `system` (including `driver`), `angle_components`,
`steps_per_period`, `reflection`, and any of `points` (Q, Q∘Q, P and the defect per point), `orbit` (`guess`,
`half_periods`) and `iterate` (`start`, `settle`, `count`). Result: `dynsyslab.half-period-map/v1`.

Tests: `native/tests/map_renormalization_tests.cpp`.

## Band merges and crises as homoclinic tangencies

`core/HomoclinicTangency.hpp` locates the parameter where a fold of the unstable manifold of a saddle touches the saddle's
stable manifold, for any one-parameter family of planar diffeomorphisms (`PlanarFamily`). With the saddle of period
q = 2^(k−1) left behind by flip k, this is the merge of 2^k bands into 2^(k−1) (Grebogi, Ott & Yorke 1983). With the
symmetric fixed point of the half-period map it is the crisis that fuses two mirror-image attractors. For interval maps it
reduces to the Misiurewicz condition of `map_cascade`.

Use it instead of measuring gaps between sampled bands: the edge of a band is visited rarely, so a gap measured on an orbit
closes late or early by much more than the solver's error.

- `homoclinicTangency` continues the saddle from a parameter where a guess is good, finds the first image of a fundamental
  domain of W^u in which a fold comes near W^s, and refines the parameter by the secant method for three successive images.
  `refinement` is the change over the last image. It also returns both multipliers and the two crisis exponents of Grebogi,
  Ott & Yorke (1987): 1/(2(1−x)) (homoclinic, the case here) and 1/2 + x (heteroclinic), x = ln|μ_u| / |ln|μ_s||.
- `predictMerges` needs only the flips a_1..a_n (n ≥ 4). It fits a_∞ − a_k = C δ^(−k)(1 + A δ^(−k) + B λ^k) to the last four and
  returns the merges from the universal ratios of the three amplitudes.

Compiled gate: analytic query operation `band_merges`:

```json
{"schema":"dynsyslab.analytic-query/v1","operation":"band_merges","map":{"kind":"forced"},"angle_components":[0],
 "system":{"name":"nonlinear_pendulum","parameters":{"length_m":1,"mass_kg":1,"gravity_m_s2":2.25,"damping_n_m_s":0.75},
           "driver":{"frequency_hz":0.15915494309189535,"phase_radians":0}},
 "merges":[{"period":1,"saddle_parameter":2.385,"saddle_guess":[X,Y],"start":2.44328,"second":2.44339}],
 "flips":[2.3993389405,2.4284562883,2.4346898647,2.4360262936],"predict":4}
```

`kind` is `forced` (stroboscopic map; the parameter is the driver amplitude), `half_period` or `henon` (with `b`). The saddle
guess is the attracting orbit just below the flip that makes it a saddle. `flip_cascade` supplies it: give its whole report as
`"cascade"` instead of `merges` and `flips`, with `"levels"` (default 1) the number of merges to locate. The result's `clock`
(flips, merges, accumulation point) is read directly by `sweep clock --scale S`, which marks them in the Viewer's bifurcation
diagram. In Python: `dynsyslab_client.bifurcations` (`flip_cascade`, `band_merges`, `sweep_clock`). Result:
`dynsyslab.band-merges/v1`. These are numerical results, not enclosures. Tests: `native/tests/homoclinic_tangency_tests.cpp`,
`workflow/native/tests/band_merge_query_tests.cpp`.

## References

- Chossat, P., Golubitsky, M. Physica D 32 (1988) 423.
- Collet, P., Eckmann, J.-P. Iterated Maps on the Interval as Dynamical Systems (1980).
- Collet, P., Eckmann, J.-P., Koch, H. J. Stat. Phys. 25 (1981) 1.
- Dekker, T. J. Numer. Math. 18 (1971) 224.
- Derrida, B., Gervois, A., Pomeau, Y. J. Phys. A 12 (1979) 269.
- Feigenbaum, M. J. J. Stat. Phys. 19 (1978) 25; 21 (1979) 669.
- Grebogi, C., Ott, E., Yorke, J. A. Physica D 7 (1983) 181; with Romeiras, F., Phys. Rev. A 36 (1987) 5365.
- Hida, Y., Li, X. S., Bailey, D. H. Proc. ARITH-15 (2001) 155.
- Lanford, O. E. Bull. AMS 6 (1982) 427.
- Lorenz, E. N. Ann. N.Y. Acad. Sci. 357 (1980) 282.
- Misiurewicz, M. Publ. Math. IHÉS 53 (1981) 17.
- Swift, J. W., Wiesenfeld, K. Phys. Rev. Lett. 52 (1984) 705.
