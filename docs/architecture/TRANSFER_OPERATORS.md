# Transfer operators on chosen function spaces

`core/TransferOperator.hpp` (module `dynsyslab_transfer`) discretizes the transfer (Perron-Frobenius) operator of a map,

$$
(\mathcal{L} f)(x) = \sum_{T y = x} \frac{f(y)}{\lvert \det DT(y) \rvert},
$$

and computes its spectrum, its Ruelle-Pollicott resonances and the essential spectral radius. The analytic query
`transfer_operator` exposes it, and the Viewer draws the results. Ulam's method for one-dimensional maps stays in
[ERGODIC_THEORY.md](ERGODIC_THEORY.md) (`invariant_density`); this module reuses it.

## The space is part of the question

The spectrum of $\mathcal{L}$ is not a property of the map alone. It depends on the space of functions it acts on. The
doubling map $x \mapsto 2x \bmod 1$ shows this:

- On functions analytic on [0, 1], the eigenvalues are $2^{-k}$ and the eigenfunctions are the Bernoulli polynomials.
- On analytic functions of the circle, the spectrum is $\lbrace 0, 1\rbrace$.
- On $L^2$ of the circle, every $z$ with $\lvert z\rvert < 1$ is an eigenvalue, with eigenfunction $\sum_k z^k e_{2^k m}$ for an odd $m$.
- On $C^k$ of the interval, the eigenvalues $2^{-j}$ with $j < k$ remain, and the essential radius is $2^{-k}$.

So every computation records its space (`FunctionSpace`), and the space is never implied by the discretization.

| `kind` | Space | Discretization | Essential radius | References |
|---|---|---|---|---|
| `bv` | $L^1$ / bounded variation | Ulam: bins (1-D), boxes (2-D) | $\lim (\sup 1/\lvert (T^n)^{\prime}\rvert)^{1/n}$ | Ulam 1960; Li 1976; Hofbauer & Keller 1982; Dellnitz & Junge 1999 |
| `analytic` | holomorphic on a complex neighbourhood | Chebyshev collocation (interval), Fourier (circle, Hardy space of an annulus) | 0 for analytic expanding maps with full branches | Ruelle 1976; Bandtlow & Jenkinson 2008; Wormell 2019; Slipantschuk, Bandtlow & Just 2013 |
| `ck` | $C^k$ of an interval | Chebyshev collocation | $\exp P(-(k+1)\ln\lvert T^{\prime}\rvert)$ | Ruelle 1989; Collet & Isola 1991 |
| `l2`, `sobolev` | $L^2$, $H^s$ of the circle or torus | Fourier Galerkin | $\exp\bigl(P(-(1+2s)\ln\lvert T^{\prime}\rvert)/2\bigr)$ on the circle; 1 on the torus | Baladi 2018, ch. 2 |
| `anisotropic` | hyperbolic torus maps: analytic (`radius`) or order `order` | Fourier Galerkin | 0 (analytic, SBJ maps); $\max(\Lambda_u^{-t}, \Lambda_s^{t})$ (order t, an estimate) | Baladi & Tsujii 2007; Gouëzel & Liverani 2006; Faure, Roy & Sjöstrand 2008; Slipantschuk, Bandtlow & Just 2017 |

Here P is the topological pressure, and the radii are sampled n-step bounds with n ≤ 6, which is numerical evidence and
not an enclosure. A one-dimensional map with a lift can be treated as a map of the interval or of the circle, so
`geometry` chooses between them.

## What a computation returns

`transferSpectrum(map, space, options)` returns a `TransferSpectrum` with these parts:

- **Eigenpairs.** The leading eigenvalues, by modulus. Each eigenvalue carries four numbers and two flags:
  - its drift to the nearest eigenvalue at the refined size;
  - its shift under small Gaussian noise (Keller & Liverani 1999; Blank, Keller & Liverani 2002);
  - its residual in the space's norm;
  - its condition number;
  - `inside_essential`: the eigenvalue lies inside the essential radius, so it is not spectral data of that space;
  - `stable`: the eigenvalue lies outside the essential radius, and both its drift and its noise shift are below the tolerance.
- **Eigenvectors.** Right eigenvectors are the densities (or resonant states) on a grid. Left eigenvectors are either
  Koopman eigenfunctions (Fourier, Ulam) or dual functionals on the Chebyshev coefficients.
- **The essential radius**, with its formula, its reference and its status: `exact`, `bound`, `estimate` or `none`.
- **The pseudospectrum** in the space's norm, for the Fourier discretizations.
- **The error against exact resonances**, when the map knows them.

The discretizations:

- **Chebyshev collocation.** Values of $\mathcal{L} T_j$ at the Chebyshev points are taken from the preimages on each
  monotone lap, then expanded back on Chebyshev polynomials. On polynomials it is exact.
- **Fourier Galerkin.** The coefficients are $L_{mn} = \overline{\langle e_n, e_m \circ T\rangle}$, computed by the
  trapezoidal rule. Truncation to $\lvert n\rvert \le K$ is the orthogonal projection in every space whose weights depend
  on n alone. So the square matrix, and its eigenvalues, are the same in $L^2$, in $H^s$ and in the analytic and
  anisotropic spaces. The eigenvalues converge to the resonances where $\mathcal{L}$ is compact (Slipantschuk, Bandtlow &
  Just 2020). The space shows in the residual $\lVert(\mathcal{L}-z)v\rVert$, computed with rows up to
  $\lvert m\rvert \le 2K$ in the space's weighted norm, and in the pseudospectrum, the smallest singular value over the
  truncation. This is the Galerkin analogue of ResDMD's residual (Colbrook & Townsend 2024), with exact quadrature in
  place of snapshots. The weights:
  - $L^2$: 1;
  - $H^s$: $(1+\lvert n\rvert^2)^{s/2}$;
  - analytic: $e^{2\pi a\lvert n\rvert}$;
  - anisotropic: $e^{2\pi a(\lvert n_u\rvert-\lvert n_s\rvert)}$ or $(1+\lvert n_u\rvert)^t(1+\lvert n_s\rvert)^{-t}$, where $n_u$ and $n_s$ are the components along the eigenvectors of $A^{\mathsf{T}}$.
- **Ulam's method in 2-D.** Boxes of a rectangle are sampled and the images of the samples counted. The chain keeps its
  strongly connected components that are closed or that carry its quasi-stationary distribution (Darroch & Seneta 1965),
  which are the box covering of the attractors. Rows are then conditioned on staying in the kept classes, so 1 is an
  eigenvalue. `escape` is the mass that left per step before conditioning. The leading eigenvalues come from Arnoldi's
  method above 1500 boxes. Only the eigenvalue 1, its density and the peripheral spectrum are reliable for a hyperbolic
  or dissipative map, so no essential radius is claimed.

Noise:

- Fourier: multiplication by $e^{-2\pi^2\sigma^2\lvert n\rvert^2}$.
- Ulam, 1-D: a Gaussian smoothing of the bins.
- Ulam, 2-D: a Gaussian displacement of each sample's image.
- Chebyshev: none; stability is checked by refinement only.

## Ruelle-Pollicott resonances from periodic orbits

`cycleExpansion(map, maxPeriod, geometry)` computes the flat traces from the fixed points of $T^n$:

$$
\operatorname{tr} \mathcal{L}^n = \sum_{T^n x = x} \frac{1}{\lvert \det(DT^n(x) - I)\rvert}.
$$

Newton's identities turn the traces into the Taylor coefficients of the dynamical determinant,

$$
d(z) = \det(1 - z\mathcal{L}) = \exp\Bigl(-\sum_{n\ge1} \frac{z^n}{n} \operatorname{tr}\mathcal{L}^n\Bigr),
$$

and the roots of its truncation are the resonance estimates (Ruelle 1976; Cvitanović et al., ChaosBook; Christiansen,
Cvitanović & Rugh 1990; Baladi & Tsujii 2008 for the torus). Each estimate carries its drift from the truncation one
period shorter. The fixed points are found in three ways:

- full-branch expanding interval maps: one fixed point per word of inverse branches;
- expanding circle maps: the roots of the increasing function $F^n(x) - x$;
- torus maps: the fixed points of the linear map $A^n$, continued to the map by Newton's method with adaptive steps. The
  count $\lvert\det(A^n - I)\rvert$ is checked.

The query compares each converged resonance with the stable eigenvalues of every space it computed.

## Maps

All interval maps of [INTERVAL_MAPS.md](INTERVAL_MAPS.md), and four more:

- `blaschke_circle`: $z \mapsto z(z-\mu)/(1-\bar\mu z)$ with $\mu = r e^{i\alpha}$. Its resonances are 1,
  $(-\mu)^n$ and $(-\bar\mu)^n$: the Koenigs eigenvalues of the fixed points 0 and $\infty$ (Slipantschuk, Bandtlow & Just 2013).
- `anosov_torus`: the map of Slipantschuk, Bandtlow & Just 2017, eq. (1), a perturbation of the cat map. Its resonances
  are 1, $(-\lambda)^n$ and $(-\bar\lambda)^n$ (their Theorem 1.1). The map preserves area, so its invariant density is 1; the computed one is flat to $3\times10^{-7}$. With $b_\lambda(z) = (z-\lambda)/(1-\bar\lambda z)$,

  $$
  (z_1, z_2) \mapsto \bigl(z_1 b_\lambda(z_1) z_2,\; b_\lambda(z_1) z_2\bigr).
  $$

- `cat_map`: the linear map, with resonances $\lbrace 0, 1\rbrace$ on anisotropic spaces.
- `henon_map`.

A stroboscopic period map of a planar driven system (`system` in the query) is integrated by `stroboscopicPowers`
(ForcedPeriodicOrbits.hpp) for 2-D Ulam.

## Query

```json
{"schema":"dynsyslab.analytic-query/v1","operation":"transfer_operator",
 "map":{"name":"blaschke_circle","parameters":{"r":0.5,"alpha":0.7}},
 "spaces":[{"kind":"analytic","radius":0.05},{"kind":"l2"},{"kind":"sobolev","order":1}],
 "size":24, "refine":1.5, "noise":0.001, "eigenvalues":16, "vectors":4,
 "pseudospectrum":{"box":[-1.2,1.2,-1.2,1.2],"points":31},
 "cycle_expansion":{"max_period":10}, "resdmd":{"degree":24,"samples":2000}}
```

The query returns `dynsyslab.transfer-operator/v1`: per space its eigenpairs, essential radius, densities, Koopman
eigenfunctions and pseudospectrum; the cycle expansion with its cross-check; and, for 1-D maps, the $L^2$ Koopman view by
ResDMD (`fitKoopmanSpectral`, Chebyshev dictionary, uniform samples). The ResDMD residuals are those of $L^2$ of Lebesgue
measure, which is invariant for the doubling and Blaschke maps. For a period map, replace `map` with `system`, `box`,
`angle_x`, `steps_per_period` and `threads` (at most 2), and use the space `bv`. `size` means one of four things:

- the number of bins (1-D Ulam);
- the number of Chebyshev nodes;
- the Fourier cut-off K (|n| ≤ K, at most 14 on the torus);
- the number of boxes a side (2-D Ulam).

The Viewer page (`viewer/native/src/TransferOperatorPayload.cpp`) has three parts per space:

- the eigenvalues against the unit circle and the essential radius, on the pseudospectrum in banded viridis, with:
  - stable eigenvalues as stars;
  - unverified eigenvalues as gold crosses;
  - artefacts inside the essential radius as grey crosses;
  - exact resonances as red rings;
  - converged cycle-expansion resonances as diamonds;
- the densities;
- a table of the eigenpairs.

## Checks in the tests

`native/tests/transfer_operator_tests.cpp` checks these cases:

- **Doubling map on analytic functions of [0, 1].** The eigenvalues are $2^{-k}$, with a relative error up to $2\times10^{-5}$ for k < 9. The error follows the condition number, which grows to $10^{12}$ at k = 11, because the dual eigenvectors are derivatives at the ends.
- **Doubling map, essential radii and cycle expansion.** The essential radii are 1/8 on $C^3$ and 1/2 on BV, and on $C^3$ the eigenvalue 1/8 is flagged. The cycle expansion gives $2^{-k}$ to $9\times10^{-7}$ at period 10.
- **Doubling map on the circle.** The spectrum is $\lbrace 1, 0\rbrace$. The essential radii are 1 on $L^2$ and 1/4 on $H^2$. The $L^2$ pseudospectrum is 0.012 at z = 0.5, inside the disc, and 0.5 at z = 1.5. On $H^2$ it is 0.26 at z = 0.5. $d(z) = 1 - z$.
- **Blaschke map,** r = 0.5. Fourier with K = 24 matches the exact resonances to $4\times10^{-11}$. The cycle expansion matches the leading five to $1.2\times10^{-7}$ at period 12.
- **Anosov torus map,** r = 0.4. Fourier with K = 8 (289 modes) matches $(-\lambda)^n$ to $8\times10^{-12}$. On $L^2$ every resonance is flagged. The residual of the second pair is 0.06 in the anisotropic norm and 0.67 in $L^2$. The cycle expansion uses all 841 fixed points of $T^7$.
- **Logistic map, Ulam with 400 bins.** At r = 3.6, the two bands give the eigenvalue −1. At r = 3.7, $\lvert\lambda_2\rvert$ = 0.84.
- **Hénon map,** a = 1.4, b = 0.3, Ulam on 80 × 80 boxes. $\lambda_1 = 1$, and $\lvert\lambda_2\rvert$ = 0.87.

`workflow/native/tests/transfer_operator_query_tests.cpp` runs the query on two cases:

- the Blaschke map on two spaces, with the cycle-expansion cross-check and the ResDMD view;
- 2-D Ulam on the forced pendulum's period map past the Feigenbaum point.

`viewer/native/tests/transfer_operator_payload_tests.cpp` checks the Viewer page.
