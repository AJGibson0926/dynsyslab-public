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

Compiled gate: analytic query operation `renormalization_modes` with `terms` (Chebyshev terms, default 40), `modes`, and
optionally `family`, `parameter` (a decimal string, read to double-double) and `levels`. Result:
`dynsyslab.renormalization-modes/v1`. `core/FeigenbaumFixedPoint.hpp` solves the same fixed-point equation with a
finite-difference DT; this module adds the analytic DR, the left eigenvectors, the conjugacy classification and the family
coordinates.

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

## References

- Chossat, P., Golubitsky, M. Physica D 32 (1988) 423.
- Collet, P., Eckmann, J.-P. Iterated Maps on the Interval as Dynamical Systems (1980).
- Collet, P., Eckmann, J.-P., Koch, H. J. Stat. Phys. 25 (1981) 1.
- Dekker, T. J. Numer. Math. 18 (1971) 224.
- Derrida, B., Gervois, A., Pomeau, Y. J. Phys. A 12 (1979) 269.
- Feigenbaum, M. J. J. Stat. Phys. 19 (1978) 25; 21 (1979) 669.
- Hida, Y., Li, X. S., Bailey, D. H. Proc. ARITH-15 (2001) 155.
- Lanford, O. E. Bull. AMS 6 (1982) 427.
- Lorenz, E. N. Ann. N.Y. Acad. Sci. 357 (1980) 282.
- Misiurewicz, M. Publ. Math. IHÉS 53 (1981) 17.
- Swift, J. W., Wiesenfeld, K. Phys. Rev. Lett. 52 (1984) 705.
