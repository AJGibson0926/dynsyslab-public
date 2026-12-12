# Spectrum and eigenfunctions of a K-ROM

A Koopman reduced-order model is a spectrum and a set of eigenfunctions
(`native/include/dynsyslab/core/KoopmanModel.hpp`, the one class `core::KoopmanModel`), independent
of the method that found them; input maps B and readouts C are optional parts
([DATA_OBJECTS.md](DATA_OBJECTS.md)). This page describes the eigenfunctions as data. H-DMD is the
first method that produces them.

## Input: time-series records

A time-series method takes one or more `TimeSeriesRecord`s (`core/TimeSeriesRecord.hpp`) and
nothing else. A record holds:

- the samples, as a `core::TimeSeries`;
- one `ChannelDescriptor` per column: the name, and the catalog observable that produced it, such
  as `state` for a solve or `echo` after a coordinate change. The observable is empty for a raw
  measurement;
- an `origin` (`DataOrigin`): the producing method, its settings and its input `DataReference`s
  (path plus SHA-256);
- the producing system's configuration, if one exists;
- `stateSource`: the solver record the channels were computed from. It is absent for measured
  data, and then no state domain exists.

`workflow/native/src/TimeSeriesSource.cpp` builds a record from any archived solve or coordinate
change. H-DMD reads extra records from `additional_time_series`, and
`joinTimeSeriesRecords` joins them. The records must share one clock, because nothing is
resampled.

## Domains

Every representation is evaluated on a domain: the coordinates q it takes as input. `FunctionDomain`
(`core/FunctionDomain.hpp`) is the single type for this. It is used by expansions, interpolations,
interpolation domains and K-ROMs. A domain is:

- **Identity:** the dimension and `names`, one per coordinate. These are the catalog observables or
  channel names that `recognizeDomain` matches.
- **State map:** one optional `Observable` q(x) of the physical state. The identity (q = x, built by
  `FunctionDomain::physicalState`), a formula of x (`fromStateMap`) and catalog observables
  (`fromCatalog`) are all just observables. When the map is absent, q cannot be computed from x and
  the caller supplies it (measured or history coordinates, `FunctionDomain::supplied`).
- **Catalog maps** are stored by name (`stateMapFromCatalog`, with `names` the catalog observables)
  and bound from the system's `ObservableCatalog` by `bound(catalog)` when the domain is loaded
  without one. `Observable::fromRepresentation` and `KoopmanModel` bind them automatically when a
  system is attached.
- **Measurement map:** an optional frozen provider that produces q online from measurements,
  recorded as `providerIdentity` (SHA-256) and `providerArtifact`.

The archive format (`dynsyslab.function-domain/v1`) is unchanged: `state_map` is written as
`identity`, `expression` (with the formula), `catalog` or `none`. The former four exclusive
coordinate kinds map as follows:

| Former kind | State map | Measurement map |
|---|---|---|
| physical-state | the identity | — |
| analytic-observable | a formula, or catalog observables | — |
| causal-history | none | yes |
| measured | none | — |

Old archives that use the former kinds still read correctly.

`workflow/native/src/MeasurementMap.cpp` is the single loader for measurement maps. It reads either
a history-basis archive or an H-SVD archive and checks the identity the same way for every
consumer: controllers, input maps, target lifts, certificates and trajectory audits. An end-aligned,
single-channel, uncentered H-SVD archive is itself a measurement map. Coordinate SINDy fitted on its
coordinates records that archive as its provider, so a controller projects live windows through the
same basis.

## Output: spectrum and eigenfunctions

- **`Spectrum`** (`core/Spectrum.hpp`). The one spectrum class, used by every producer and by
  `KoopmanModel`. Each mode is stored in the time domain it was produced in: a continuous rate
  λ, or a sampled multiplier μ = e^{λΔt} with its logarithm branch. Conversions are explicit and
  lossless, and a zero multiplier is allowed. `eigenvalue(j)` (or `spectrum[j]`) and
  `eigenvalues()` give `Eigenvalue` objects with conjugate partners paired. The spectrum also
  carries the origin that produced it, each eigenpair's residual, its continuous part and an
  optional pseudospectrum ([below](#eigenpairs-spectrum-and-pseudospectrum)).
- **`KoopmanModel`** (`core/KoopmanModel.hpp`): the eigenfunctions of one spectrum, stored
  together because they share their samples and each representation's dictionary, window layout or
  base points. For each training sample it holds the eigenfunction values (`samples()`,
  `EigenfunctionSamples`), the label time and the input-record row the sample belongs to. It also
  carries the origin (method, runtime settings, input records) and an ordered list of named
  representations, each one multi-output `FunctionRepresentation`; the first is the one the model
  evaluates (`useRepresentation` chooses another).
- **`Eigenfunction`** (`core/Eigenfunction.hpp`): one eigenfunction, an `Observable` with an
  eigenvalue. `KoopmanModel::eigenfunction(j)` gives mode j with every representation;
  `psi.as("interpolation")` makes another the default, and `psi.representationNames()` lists them.
  Any `Observable` can hold several named representations the same way
  (`Observable::withRepresentation`).

### Eigenpairs, spectrum and pseudospectrum

| Class | Header | What it is |
|---|---|---|
| `Eigenvalue` | `core/Eigenvalue.hpp` | One eigenvalue: λ, μ, Δt, the logarithm branch through the spectrum. |
| `Eigenfunction` | `core/Eigenfunction.hpp` | One function with its named representations, sharing dictionaries and interpolation data with its siblings. |
| `Eigenpair` | `core/Eigenpair.hpp` | A view: an `Eigenvalue`, its `Eigenfunction` (absent when the spectrum has no representations), an optional `EigenpairResidual {value, definition, scope}` and the observables' `KoopmanMode`s on it. |
| `Spectrum` | `core/Spectrum.hpp`, `core/SpectralDecomposition.hpp` | The computed spectrum, by Lebesgue decomposition: the atomic part (eigenvalues with mode ids, residuals, and the eigenfunctions' representations and training samples), the continuous part (`ContinuousComponent`s: subsets of C on a grid, without eigenvalues), the observables' decomposition (Koopman modes per observable; an `SpectralMeasure` per observable and component, with its wave packets), an optional `Pseudospectrum` and the compressed operator. |
| `SpectralRegion`, `SpectralLattice` | `core/SpectralRegions.hpp` | Sets of C a spectrum holds beside its pairs, each in a stated function space: a region every point of which is an eigenvalue (`part: point`) or which is continuous spectrum (`continuous`), as rectangles in λ with infinite or open sides; a lattice, the eigenvalues Σ n_j λ_j of products of generator pairs (named by mode id). In discrete time a region is its image under μ = e^{λΔt}. Archived as `spectral_regions_json` and `spectral_lattices_json`. |
| `Pseudospectrum` | `core/Pseudospectrum.hpp` | Grid points z with the minimum residual at each (and the minimizers); `levelSet(ε)` is the sampled ε-pseudospectrum. |
| `KoopmanModel` | `core/KoopmanModel.hpp` | The K-ROM, a plant for estimation and control: a spectrum (`eigenpair(j)` and `for (const auto& pair : krom.pairs())` assemble its pairs on access, so nothing is copied or stored twice), input maps B_ψ, measurements (observables read out through their Koopman modes, which the spectrum stores), the bound system, and a spectral fit's `spectralDiagnostics()`. |

The residual is a property of the pair: it measures how well this function and this value satisfy
the eigen-equation together, so it sits on neither the eigenvalue nor the eigenfunction. Each
method stores its own definition; definitions are never mixed or converted.

| Definition | Producer | Value |
|---|---|---|
| `one-step` | `dmd`, `hdmd`, `edmd` and the `koopman_spectral` family (ResDMD; Colbrook & Townsend, *Comm. Pure Appl. Math.* 77, 2024, in the EDMD dictionary of Williams, Kevrekidis & Rowley, *J. Nonlinear Sci.* 25, 2015) | ‖ψ(y) − μψ(x)‖ / ‖ψ(x)‖ as a weighted quadrature over the training snapshot pairs (scope `empirical-training`) |
| `one-step-mean` | `stochastic_resdmd` | ‖mean_r ψ(y_r) − μψ(x)‖ / ‖ψ(x)‖ over replicated successors; the pathwise residual, with the innovation, is the diagnostics' `total` |
| `one-step-with-input` | the krom `dmdc` / `edmdc` export | ‖ψ(y) − μψ(x) − bu‖ / ‖ψ(x)‖ over the fitted pairs |
| `generator` | `sindy` (Kaiser, Kutz & Brunton, *Mach. Learn.: Sci. Technol.* 2, 2021) | RMS over the training rows of ∇ψ·f − λψ for the published (calibrated) eigenfunction, in the units of ψ |
| `one-step-successor-mean` | history EDMD (`history_koopman` (formerly `echo_history_koopman`, still accepted)) | the one-step residual over ‖ψ(y)‖, averaged over the training runs (its mode score) |

H-DMD's (Arbabi & Mezić, *SIAM J. Appl. Dyn. Syst.* 16, 2017) is on its own window pairs, one
`sample_stride` apart whatever the spacing of the labels. Boundary eigenfunctions,
`eigenfunction_expansion` and polynomial fits compute none: their pairs' residuals are empty.
H-DMD's per-representation value error stays its method property.

The pseudospectrum is computed evidence about the spectrum, not part of it: σ ⊂ σ_ε for every ε and
σ = ∩_ε σ_ε (Trefethen & Embree, *Spectra and Pseudospectra*, Princeton 2005). ResDMD evaluates it
on the `residual_grid` you give, in the plane of μ, with the definition and scope of its eigenpair
residuals.

By the Lebesgue decomposition of an observable's spectral measure (Halmos, *Lectures on Ergodic
Theory*, 1956; Mezić, *Nonlinear Dyn.* 41, 2005) the spectrum has an atomic part, the eigenpairs, and
a continuous part. A `SpectralBand` is a connected piece of the continuous part: a subset of C given
by a real parameter p on a support (`unit-circle`, p an angle and the multiplier e^{ip};
`imaginary-axis`, p a frequency and the rate ip; `bandPoint`), optionally sampled on a grid of p. The
continuous part splits further into absolutely and singularly continuous parts; a band records which
(`continuity`) only when its source distinguishes them, and none does today.

A band holds its **generalized eigenfunctions** ψ_p when they are known: the operator-level
counterpart of the eigenfunctions, not square integrable (they live in a rigged Hilbert space;
Gelfand & Vilenkin, *Generalized Functions* 4, 1964). Two forms: *sampled*, one function per grid
point; and *level set*, ψ_p(x) = δ(level(x) − p) profile(x), where `level` is a scalar map and the
profile satisfies ∇profile·f = bandPoint(level(x)) profile. The system library's shell entries are
of the second form (below), and a library band also carries the same functions written out as one
explicit expression over (state, p), its `family` (archive key `band/<name>/family`): by default
`dirac(level - p)*(profile)`, or the entry's own `generalized_eigenfunction` text. As distributions,
these are never evaluated pointwise on their support: the family is 0 off it and refuses (NaN, so the
dictionary reports an overflow) on it; they are used by pairing with test functions, as the
`band_projection` stage below does along orbit records. Rigged DMD gives bands without generalized eigenfunctions: it computes,
with the `rigged_measure` stage on a unitary compression such as measure-preserving EDMD's
(Colbrook, Drysdale & Horning, arXiv:2405.00782; Colbrook, *SIAM J. Numer. Anal.* 61, 2023), an
observable's measure and wave packets, which are observable-level.

Observables are decomposed over both parts in one table: an observable's Koopman modes c_j (g ≈ offset
+ Σ c_j ψ_j, the readout C), and its `SpectralMeasure` μ_g(A) = ⟨E(A)g, g⟩ on each band (density,
moments, mass) with its wave packets there (the smoothed projection of g onto the band's generalized
eigenfunctions, one per grid point, on the frozen dictionary). The parallel is exact: an eigenpair is to
its Koopman mode what a band's generalized eigenfunctions are to an observable's measure and wave
packets. The atoms of an observable's measure are |c_j|² ‖ψ_j‖² at the eigenvalues, so they are derived
from its Koopman modes (`Spectrum::atoms`), never stored twice. The views run both ways over the same
table: a pair lists the observables' modes on it (`Eigenpair::modes`), an observable its modes and
measures (`Spectrum::decomposition`), a band the measures on it (`Spectrum::bandMeasures`). Pairs carry stable mode ids (`Spectrum::modeId`): a fit numbers them
0..n-1 and every selection keeps them, so references to pairs (atoms, a child krom's parent link)
need no renumbering. The trial space's invariance, stochastic residuals and RKHS adjoints are
the krom's spectral diagnostics.

Selecting modes (`extract`, `krom_extract`) keeps the selected pairs' residuals and the operator's
continuous part (measures with their generalized eigenfunctions) and pseudospectrum; it clears the diagnostics of the original trial space. The
Viewer's K-ROM spectrum shows each eigenvalue with its residual and, when the grid is a rectangular
lattice, the pseudospectrum as a heat map of log₁₀ of the minimum residual under the eigenvalues.

### Representations: two kinds

Every representation is a `FunctionRepresentation` that evaluates all eigenfunctions at a point of
its own domain. There are two kinds, and they are the same two that any `Observable` uses. Each has
a name, unique within the object (`representationName`): `interpolation`; `time-delay` for an
expansion on series windows; `polynomial` for monomials; else the dictionary's one term kind.

**Expansion: ψ_j(q) = Σ_k c_jk φ_k(q).** The dictionary (`core/ExpansionDictionary.hpp`) is one
ordered collection of basis functions, and it may mix any term kinds:

- monomials;
- orthogonal polynomials: Chebyshev, Laguerre, Hermite and Fourier–Hermite;
- radial kernels: Gaussian, Laplacian, Lorentzian and Matérn;
- sine, cosine and exponential terms;
- Voronoi partitions;
- any analytic expression.

Each term may carry its own centre and scale. A method only chooses terms and supplies
coefficients:

- SINDy, EDMD and EDMDc fit monomials;
- EDMD may also use Gaussian radial-basis terms;
- DMD and DMDc use degree-one monomials;
- spectral fits convert their dictionary term for term, so the values are identical;
- H-DMD's window map, `time-delay`, is one coordinate term per window entry on the window domain
  (`windowMapFromModes`, `core/HankelRepresentations.hpp`), stored as the matrix T;
- `eigenfunction_expansion` takes the terms and coefficients from the job.

The method is recorded in the origin, not in the type. Gradients are exact for monomials, Gaussian,
trigonometric, exponential and expression terms, and finite differences otherwise. A dictionary
made only of monomials sharing one normalization uses the established polynomial arithmetic, so
SINDy results are unchanged.

**Interpolation: anchored to sampled values.** There is one framework for every observable built
from samples, eigenfunctions included, and no method owns its own:

- `core::interpolateSamples(states, samples, domain, values, method, neighbors)`
  (`core/FunctionInterpolation.hpp`) takes the full states x_k at the samples. It maps them
  through the domain's state map to the base points q_k = q(x_k), which the interpolation stores.
  The default domain is the full state (identity map). A domain without a state map takes the
  given points as q_k (measured or history coordinates).
- In the workflow, `sampledDomain` (`workflow/native/src/SampledDomain.hpp`) finds x_k by following
  the sampled series' origin back to the solver record of the dynamical system, matched by time.
  The setting `interpolation_domain` picks the domain:
  - `null` or `"state"`: the full state (the default);
  - a list of catalog observables, e.g. `["far_field_acoustic_echo", ...]`;
  - an expression definition q(x);
  - `"input"`: the series' own channels, computed from x when every channel is a catalog
    observable, otherwise the sampled values themselves.

  Without a producing system, only `"input"` exists.
- `Observable::fromRepresentation` and `Eigenfunction::fromRepresentation` wrap the result. The
  eigenfunctions hold it directly, one domain for every mode, named `state` or after its
  coordinates.

The framework is shared, but each observable chooses its own interpolant. The method and its
neighbour count belong to the interpolation object, so two observables of the same samples may
use different ones. The methods (`interpolationMethods()`) are:

| Method | Interpolant over the k nearest samples |
|---|---|
| `inverse_distance` (default) | Shepard weights 1/dᵖ, p = 2 |
| `nearest` | the nearest sample's value |
| `gaussian_kernel` | Nadaraya–Watson weights exp(−d²/2h²) |
| `local_linear` | weighted affine least squares at the query (moving least squares) |
| `rbf_gaussian`, `rbf_multiquadric`, `rbf_thin_plate` | local radial-basis interpolation through the k samples; the thin-plate spline adds an affine term |

A method is `{"name", "neighbors", "power", "width"}`, where a `width` of 0 means the mean
neighbour distance. To sweep, call `setInterpolationMethod(set, method, neighbors)`, evaluate
`set.errors()`, and repeat. The job method `eigenfunction_errors` sweeps them on an
archive, scoring each by leave-one-out (at its own nodes an interpolant that reproduces them has no error).
`interpolation_methods` lists the candidates, and defaults to every method. With
`include_expansion` it also scores the other representations, at the samples. The output has one row of value error and one row
of Koopman residual per method. The method is set by H-DMD's `interpolation_method`, stored in the
archive, and can be overridden with `krom_extract`'s `interpolation_method`.

`KoopmanModel` has exactly these two backends. A spectral K-ROM step publishes a krom with both
representations of its eigenfunctions: the frozen-dictionary expansion and an interpolation over
the training states. DMD, EDMD and DMDc kroms store their expansion, so `loadKoopmanModel`
evaluates them in their own dictionaries. A step that adds to a K-ROM publishes a child krom that
references it and its modes ([DATA_OBJECTS.md](DATA_OBJECTS.md)).

**Eigenfunctions given by hand.** `eigenfunction_expansion` is a delivery method, not a kind of
eigenfunction. You choose dictionary terms and coefficients:

```json
{"name": "eigenfunction_expansion", "settings": {
  "domain": "state", "variables": ["r", "v"], "eigenvalues": [[-0.1, 1.7]],
  "dictionary": [{"monomial": [1, 0]}, {"exponential": [0, -1]}, {"expression": "sin(r)*v"},
                 {"gaussian": {"node": [1, 0], "width": 0.3}}, {"cosine": [2, 0], "phase": 0.1}],
  "coefficients": [[2, [0, -1], 0.1, [0, 1], 0]]}}
```

There is one coefficient row per eigenvalue, and each entry is real or `[re, im]`. The shorthand
`"eigenfunctions": [{"real": "r", "imag": "-v/1.7"}]` decomposes each text into dictionary terms
(polynomial parts become monomials). `"library": true` or `"library": ["x_1", "eta"]` loads the
source system's own library entries instead (see below): entries with a constant eigenvalue become
the krom's eigenpairs and shell entries its spectral bands. `domain` may instead list catalog observables, such as
`["echo", "echo_dot"]`. Expressions support `+`, `-`, `*`, `/`, `^` (any exponent), `exp`,
`log`, `sin`, `cos`, `tanh`, `sech`, `sqrt`, `pi`, `atan2(y, x)` and the elliptic integrals in the
parameter m = k² (`ellipk(m)`, `ellipe(m)`, `ellipf(phi, m)`, `ellipe(phi, m)`, and the third kind
`ellippi(phi, n, m)` = Π(n; φ|m) for n < 1, through Carlson's R_F, R_D, R_C and R_J by duplication;
Carlson 1995, *Numer. Algorithms* 10:13–26; DLMF 19.25.14, 19.36), and `polyroot(k, c_0, ..., c_d)`, the
k-th largest real root of c_0 x^d + … + c_d (Aberth iteration with Newton polishing). Every function
has an exact symbolic derivative (DLMF 19.4 for Π; implicit differentiation for a root). A text may
name intermediates before its result, `a = …; b = …; result`; a named intermediate is one shared node,
evaluated, differentiated and serialized once (JSON `analytic-state-expression/v2`, a node table,
whenever a node is shared; v1 trees otherwise).

Special functions take their parameters first; a parameter may depend on a summation variable but not
on the state. Values come from Boost.Math and the elliptic integrals; each derivative is exact (DLMF):

| Family | Functions |
|---|---|
| Elementary | `tan`, `asin`, `acos`, `atan`, `sinh`, `cosh`, `asinh`, `acosh`, `atanh`, `abs` |
| Bessel and Airy | `besselj(nu, x)`, `bessely`, `besseli`, `besselk`, `sphbesselj(n, x)`, `sphbessely`, `airyai(x)`, `airybi`, `airyaiprime`, `airybiprime` |
| Gamma and error | `gamma`, `lgamma`, `digamma`, `polygamma(n, x)`, `beta(a, b)`, `gammap(a, x)`, `gammaq(a, x)`, `erf`, `erfc`, `zeta(s)` (no derivative) |
| Exponential integrals, Lambert W | `expint(x)` (Ei), `expintn(n, x)` (E_n), `lambertw`, `lambertwm1` |
| Hypergeometric | `hyp0f1(b, x)`, `hyp1f1(a, b, x)`, `hyp2f1(a, b, c, x)` |
| Elliptic | `jacobiam(u, m)`, `sn(u, m)`, `cn(u, m)`, `dn(u, m)`, `jacobizeta(phi, m)`, `weierstrassp(g2, g3, z)`, `weierstrasspprime(g2, g3, z)`, `theta1`…`theta4(z, q)` (nome q) |
| Van der Pol cycle | `vdp_cycle_period(mu)`, `vdp_cycle_frequency(mu)`, `vdp_cycle_floquet(mu)`: the limit cycle's period, 2π/T and Floquet exponent (1/T)∮μ(1 − x²)dt, computed by shooting on v = 0 (`core/VanDerPolCycle.hpp`; no closed form; constant parameters only) |
| Orthogonal polynomials | `legendre(n, x)`, `hermite(n, x)`, `laguerre(n, x)`, `chebyshevt(n, x)`, `chebyshevu(n, x)`, expanded by their recurrences |

Series are `sum(k, from, to, term)`, with `k` bound in `term` and `to` an integer or `inf`; for example
Kepler's equation by its Kapteyn series, `M + sum(n, 1, inf, 2/n*besselj(n, n*e)*sin(n*M))`. An infinite
sum adds terms until five in a row fall below 1e-17 of the partial sum and is NaN if that does not
happen within a million terms: convergence is checked, never assumed. Derivatives are taken term by
term (valid when the differentiated series converges uniformly, as power and Fourier series do in
their domains), and sums nest.

Distributions: `heaviside(x)` (½ at 0), `sign(x)`, `dirac(x)` and its derivatives `diracderiv(n, x)`
(δ⁽ⁿ⁾). Off the singular point they are ordinary functions (heaviside and sign are constant, dirac and
its derivatives 0); at it, `dirac` and `diracderiv` are NaN, since a distribution has no pointwise
value there (Gelfand & Shilov, *Generalized Functions* 1, 1964). Derivatives follow the distributional
rules: heaviside′ = δ, sign′ = 2δ, (δ⁽ⁿ⁾)′ = δ⁽ⁿ⁺¹⁾. They let a generalized eigenfunction be written as
it is, for example the real part `dirac(Omega - p)*cos(phi)` of a shell family.

- **One domain, chosen where the eigenfunctions are made.** H-DMD's `interpolation_domain` sets it
  (the former `interpolation_domains` list is read as its first entry). The K-ROM loader uses
  the domain it finds and refuses a request for a different one; it never re-domains.
- **Domain recognition.** `KoopmanModel::recognizeDomain(observables, representation)` names the
  representation's domain and checks it against the observables of the data handed in. For
  example, echo windows are the `time-delay` representation's `window` domain.
- **No copies of the input.** H-DMD stores neither its input channels nor the states. The
  interpolation stores its base points, the one copy the framework allows, because they define the
  function. Stages that need the training states, such as refit reconstructions, find them
  through the K-ROM's origin.

### Errors

`KoopmanModel::errors(representation, input)` evaluates one representation at the training
samples. With no arguments it uses the first representation on its domain. Per
mode, it reports:

- the value error ‖R(p_k) − ψ_k‖ / ‖ψ_k‖;
- the Koopman residual ‖R(p_{k+1}) − μ^Δt R(p_k)‖ / ‖R(p_k)‖.

The interpolation reproduces its own samples, so its value error is zero by construction; for
interpolation, the Koopman residual is the meaningful number. H-DMD writes the default value error as
`eigenfunction_value_error`; the `one-step`, `empirical-training` residual on each of its eigenpairs
(`core/Eigenpair.hpp`) is that of ψ = W⁻¹Uᵀh on the fit's window pairs.

## Observables and eigenfunctions

An eigenfunction is an observable with an eigenvalue. Along a solution it evolves as
ψ(x(t)) = e^{λt} ψ(x(0)). The classes say exactly that.

| Class | Header | What it is |
|---|---|---|
| `Observable` | `core/Observable.hpp` | A function of the state. It has a `representation()` property (`representationKind()`: `expansion`, `interpolation` or `evaluator`). A formula observable (`fromExpressions`) is an expansion with one expression term per output; `expressions()` reads the closed form back from the expansion. |
| `Eigenfunction : Observable` | `core/Eigenfunction.hpp` | One scalar observable plus its `Eigenvalue` (`eigenvalue()`, `propagate(value, t)`). |
| `Eigenvalue` | `core/Eigenvalue.hpp` | λ, the multiplier e^{λΔt}, Δt, and the conjugate partner. `transition(t)` = e^{λt}. |
| `FunctionRepresentation` | `core/FunctionRepresentation.hpp` | The interface both representations implement: domain, outputs, `evaluate`, `jacobian`, `exactJacobian`, `selectOutputs`. It holds no eigenvalues. |
| `FunctionExpansion` | `core/FunctionExpansion.hpp` | Dictionary terms and coefficients, g_r(q) = Σ_k A_rk φ_k(q). |
| `FunctionInterpolation` | `core/FunctionInterpolation.hpp` | Sampled values at scattered points, with a selectable interpolant. |
| `Spectrum` | `core/Spectrum.hpp` | The eigenvalues of a set of eigenfunctions, stored with their time domain and branches. `eigenvalue(j)` gives one `Eigenvalue`. |

How the pieces connect:

- A representation may hold several outputs, so that one dictionary evaluation or one neighbour
  search serves every eigenfunction. Each `Eigenfunction` points at the shared representation and
  selects its own output.
- `Observable::fromRepresentation(descriptor, representation, catalog)` gives g(q(x)) on the
  physical state through the domain's state map (the optional `catalog` binds a catalog map); with
  no map it is a function of q. When the representation and the map are exact, the Jacobian is the
  exact chain rule, so partial derivatives, Jacobians and the Koopman generator ∇ψ·f work the same
  way for observables and eigenfunctions.
- `Eigenfunction::fromRepresentation(descriptor, representation, output, eigenvalue, catalog)`
  builds one eigenfunction the same way.
- Producers (SINDy, EDMD, DMD, DMDc, EDMDc, spectral fits, H-DMD, the library, jobs) return
  `EigenfunctionFitResult {functions, spectrum, diagnostics}`. That is the shared `FunctionExpansion`
  and, separately, its `Spectrum`, with the pairs' residuals when the fit computed them.
- `KoopmanModel(functions, spectrum, …)`, `KoopmanModel(InterpolationData, spectrum, …)` or
  `KoopmanModel(spectrum, samples, origin, representations)` holds them. `model.eigenfunction(j)`
  hands out an `Eigenfunction` with every representation attached (the evaluated one first). Each
  representation is a `FunctionRepresentation` on its own domain: an interpolation, a dictionary
  expansion, or the window map as a `FunctionExpansion` in coordinate terms of the window.

**Expansion tools** (`FunctionExpansion`, `core/ExpansionProjection.hpp`).

- Expressions are not a separate representation. Every expression is an expansion: at worst one
  expression term with coefficient 1. The expansion classes therefore live in the foundation
  library beside `Observable`.
- `FunctionExpansion::fromExpressions` turns analytic expressions into dictionary terms.
  Polynomial parts become monomials, and other pieces become expression terms. A hand-written
  eigenfunction and a fitted bank therefore share terms.
- `canonical()` rewrites normalized monomials as raw monomials, so equal functions have equal
  coefficients.
- `realExpressions()` and `expressionObservable(expansion, descriptor)` give the closed form as an
  expression `Observable`, when every term has one (every kind except Matérn kernels and
  partitions). That observable has `partialDerivative`, `flowDerivative` and
  `inputFlowDerivative`.
- `stackExpansions` and `mergeDictionaries` put several expansions in one dictionary.

**Projection onto eigenfunctions.** `projectObservable(g, eigenfunctions, samplePoints, tolerance)`
finds B in g_r ≈ Σ_j B_rj ψ_j, for an observable and eigenfunctions whose representations are
expansions. `projectExpansion` does the same directly on expansions. Both are canonicalized and
written in the union of their dictionaries.

- With no sample points, the fit is least squares on the dictionary coefficients. When every g_r
  lies in span{ψ_j}, this is an identity of functions, `exact` is set, and B is the analytic
  K-ROM reconstruction.
- With sample points, the fit is least squares over those points.

The result also holds the residual g − Bψ as an expansion in the merged dictionary, plus a
relative residual per output. For example, on the triangular system 2x₁ + 3x₂ − 3x₁² projects onto
(x₁, η) exactly with B = (2, 3), and x₂ alone leaves the residual −k x₁².

**System catalogue.** A system's known Koopman spectrum is information stored with the system, not
code: the catalogue file `native/catalog/systems/<system id>.json` (schema
`dynsyslab.system-catalog/v1`), compiled into the library at build time
(`native/cmake/EmbedCatalog.cmake`) so every caller reads the same data. One loader
(`SystemCatalog.cpp`) serves every system, and a system's `DynamicalKnowledge::eigenfunctions` are
its catalogue entries; adding an exact expression is a data change. A file holds named references,
shared `definitions` (ordered `[name, expression]` pairs, the expression language's named
intermediates) and `eigenfunctions`, each with:

- an `id`, a `title` and a `kind`;
- `psi` and `psi_imag`, the eigenfunction's real and imaginary parts, and `eigenvalue` and
  `eigenvalue_imag` (for a shell entry, its level map), optionally after entry `definitions`;
- `conditions` and `derivation` as text, and reference keys;
- `requires`: the checks that make it applicable, lists of expressions that must be `zero`,
  `positive` or `nonnegative`, and `near` pairs [expression, tolerance].

Expressions name the system's state, its parameters, its dimensionless groups and the driver
(`driver_amplitude`, `driver_frequency_hz`, `driver_phase_radians`).

There are four kinds of entry:

- **exact**: one eigenvalue on the stated region;
- **principal**: the linearization wᵀ(x − x*) at an equilibrium, where w is a left eigenvector of
  Df(x*). It is accurate near x* only. With a `series` (`equilibrium`, its own `requires`, and
  optional `coordinates` of the basin) it is the power series of the principal eigenfunction there. The entry
  stores no order and no coefficients: the linear part and ∇ψ·f = λψ with the configured equations define every
  coefficient, and a load sums as far as it needs (see "Principal eigenfunctions" below);
- **approximate**: an explicit expression that is an eigenfunction only to a stated order (its `conditions` say which, e.g.
  relative O(μ) from first-order averaging), with the exact eigenvalue. It loads only when named, so a default load holds exact
  entries alone;
- **shell**: a phase e^{iφ} with frequency Ω(H) through a conserved quantity, so along every orbit
  e^{iφ(x(t))} = e^{iΩ(H)t} e^{iφ(x(0))}. Where the frequency varies (twist) it is not an eigenfunction
  on the phase space: the fixed-eigenvalue objects are the distributions δ(Ω(H(x)) − p) e^{iφ(x)}, the
  generalized eigenfunctions of a band of the imaginary axis (Mezić 2020, *J. Nonlinear Sci.* 30,
  section 11). A shell entry therefore loads as a `SpectralBand` (`libraryBands`) in level-set form:
  profile e^{iφ}, level map Ω(H). It is never an eigenpair.

`libraryEigenfunctions(system, ids)` substitutes the configured parameters and groups and returns
`Eigenfunction` objects on the physical state, named by entry id. `libraryEigenfunctionBank` returns
the same entries as one shared expansion plus spectrum, for building a K-ROM or projecting.
`eigenfunctionGeneratorResidual` checks any eigenfunctions against the configured equations,
using |∇ψ·f − λψ|. The job method `eigenfunction_expansion` with `"library": true` (or a list of
ids) publishes them as a K-ROM: the system's known spectrum, its eigenpairs and bands, ready for the
Viewer or for fitting input maps B_ψ and readouts like any other krom. The triangular benchmark registers x₁, η = x₂ + c x₁²/(b − 2a),
and the principal pair x₁ and x₂ at the origin; x₂ is the linearization of η (Brunton et al.
2016, PLOS ONE 11(2):e0150171; Kaiser, Kutz and Brunton 2021, Mach. Learn.: Sci. Technol.
2:035023). `system_eigenfunction_library_tests` checks every entry against the configured equations:

| System | Entries |
|---|---|
| `nonlinear_pendulum` | `energy`; `libration_phase` e^{iφ}, φ = πF(α\|k²)/(2K), α from sin(θ/2) = k sin α, Ω = π√a/(2K) (shell); `rotation_phase` (shell, H > 2a); `principal` and `principal_conjugate` damped modes at the bottom (power series when damped) |
| `duffing` (δ = 0) | `energy`; `outer_phase` (H > 0, x = A cn) and `well_phase` (either well, x = ±A dn) (shell) |
| `duffing` (δ > 0, α, β > 0) | `principal_right`, `principal_left` and their conjugates: the damped modes of the two wells (power series) |
| `harmonic_oscillator` | `mode`, `mode_conjugate`: (λ + c/m)x + v, exact for any underdamped damping |
| `isotonic_oscillator` | `energy`; `isochronous_mode` Z = q² − H/ω² − iqp/ω with λ = 2iω (exact on the whole half-plane) |
| `morse_oscillator`, `poschl_teller`, `cosh_oscillator` | `energy`; `phase` (shell, closed form; the cosh phase is elliptic) |
| `radial_twist` | `action`; `rotation` q − ip, λ = i(ω + αI) (shell) |
| `kepler_planar` | `energy`, `angular_momentum`; `mean_anomaly` e^{iM}, M = E − e sin E from the state, Ω = √(μ/a³) (shell) |
| `rpe` (inviscid, unforced) | `energy` E = r³v²/2 + U(r) (κ ≠ 1); `phase` e^{iθ} (κ = 4/3), θ = Ω(T/2 − t(r)) with t(r) the time from the outer turning radius, in elliptic integrals of the first and third kind by the substitution of Byrd & Friedman 259.00 on the radius quartic r⁴v² = 2(Er − G − Ar⁴/3 − Sr³/2) (turning radii from `polyroot`), Ω = 2π/T (shell) |
| `rpe` (viscous, unforced) | `principal`, `principal_conjugate`: the damped mode at r = 1, λ = −ν/2 ± i√(3κG − S − ν²/4), as power series |
| `van_der_pol` | `harmonic`, `harmonic_conjugate` x ± iv, λ = ∓i (μ = 0); `principal`, `principal_conjugate` at the repelling focus, λ = μ/2 ± i√(1 − μ²/4) (0 < μ < 2, power series, the interior of the cycle in backward time); `principal_slow`, `principal_fast` at the repelling node
(μ > 2), v − λ_f x and v − λ_s x with λ_sλ_f = 1, power series (the fast mode does not apply at its resonances λ_f² = n,
μ = (n + 1)/√n); approximate, from first-order averaging (relative O(μ)): `isostable_averaged` 4/r² − 1 (κ), `isochron_averaged`
(x − iv)/r (iω), `principal_averaged` and its conjugate (v ± ix)/√(1 − r²/4) (the resummed near-resonant normal form); from second-order
multiple scales (relative O(μ²), derived for the entry and checked by ω₂ = −1/16): `isostable_second_order`
4/r² − 1 + μxv(4 − x² + v²)/r⁴, `isochron_second_order` e^{iΦ}, Φ = θ + μ((1/4 − r²/8)cos 2θ − (r²/32)cos 4θ − 11r²/64 + (ln r)/8);
regions: the cycle's lattice i nω + mκ on its basin, with ω and κ from `vdp_cycle_frequency(mu)` and `vdp_cycle_floquet(mu)` (computed: `core/VanDerPolCycle.hpp`), C⁰ Re λ < 0 on the cycle's basin, C⁰ Re λ > 0 and L² Re λ > −tr Df(0)/2 inside (focus or node); the focus's lattice and the node's |
| `euler_top`, `coupled_duffing_hamiltonian`, `triple_well_duffing`, `three_leaf_hamiltonian_clover` | conserved quantities (eigenvalue 0) |

Conservative entries require zero damping and no driver; their `applicable` flag is false otherwise.

### Principal eigenfunctions

At an equilibrium x* of x′ = f(x) each left eigenvector w of Df(x*) (wA = λw) is the linear part of one
smooth eigenfunction ψ with ∇ψ·f = λψ, unless a sum of eigenvalues equals λ (a resonance). On an attracting
equilibrium it exists, unique up to its scale, on the whole basin (Kvalheim and Revzen 2021, *Physica D*
425:132959; Mezić 2020).

- **Power series** (`core/EquilibriumSeries.hpp`, any system with its equations as expressions):
  `principalSeries` solves the equation degree by degree in balanced coordinates (x − x*)/s, s the diagonal that balances
  the Jacobian (Parlett and Reinsch 1969, *Numer. Math.* 13:293-304; the dictionary keeps s as its scale). In raw x − x* each
  degree's equations have a condition number near (ω²)^d for an oscillation of frequency ω, about 10³⁰ for the RPE at degree
  40, and the solve then dropped terms: before 2026-12-02 the RPE series lost every pure (r − 1)^d term from degree 20 on and
  was wrong at r = 0.6 by 0.6. It is exact, with exact gradients, and
  converges only up to the nearest complex singularity of ψ, usually a small part of the basin; `seriesTail`
  tells where it holds. The catalogue's `series` entries are this function. The scale is the entry's
  linear part (by default w ends in 1). A library load (`libraryEigenfunctionBank`, stage `eigenfunction_expansion` with
  `library`) sums to `series_order`, or to the first of 10, 20, 30, 40 whose generator residual on the source's states is at
  most `series_tolerance` (default 10⁻¹⁰); the krom's metadata records `series_order` and its pairs that residual.
  Without a record, a job names the system instead of sources and loads its library alone (no residual check; series to
  `series_order`, default 30): `{"kind": "postprocess", "system": {"name": "rpe", "preset": "air_water_20c"}, "methods":
  [{"name": "eigenfunction_expansion", "settings": {"library": true}}]}`. The system's configuration is archived under
  `<root>/systems` as the krom's input.
- **Analytic continuation.** The series converges on the largest polydisc-like domain free of ψ's complex singularities.
  For the viscous RPE in the energy coordinates that is E < 19.6 (√E ≈ 4.43, 0.31 < r < 2.05 at rest), set by the complex
  equilibria r ≈ −0.037 ± 1.033i. ψ itself is analytic on the whole real basin, and it is continued exactly along the flow:
  ψ(x) = e^{−λt} ψ(φ_t(x)) is analytic and agrees with the series on an open set, so by the identity theorem it is the analytic
  continuation (along the real characteristics of ∇ψ·f = λψ). Homogeneous Padé approximants on rays (Chisholm 1973, *Math.
  Comp.* 27:841-848; Cuyt 1983, *Numer. Math.* 43:293-303) do not continue it past the disc for the RPE: with complex-conjugate
  branch points the cut on which Padé approximants converge crosses the real axis (Stahl 1997, *J. Approx. Theory* 91:139-204),
  and the approximants were as wrong as the series there (research note, 2026-12-02).
- **Complex states** (`core/ComplexContinuation.hpp`, `domain_field` with `complexified`). ψ is real-analytic, so it extends
  to a holomorphic function of the complexified state z ∈ ℂⁿ satisfying the same equation. `continueComplexified` evaluates
  it: the series where its last eight degrees are below `series_tolerance` (two are not enough: they can vanish on a line
  where the series has not converged), elsewhere ψ(z) = e^{−λt} ψ(φ_t(z)) along the complexified flow in real time
  (Dormand–Prince on the complex state, the field compiled by `AnalyticExpression::complexified`). Real time is the only
  useful path for a weakly damped focus: the equilibrium attracts along complex times τ = |τ|e^{iθ} only for
  |θ| < arctan(|Re λ|/|Im λ|) (0.0096 rad for the RPE). So the function defined is ψ on the basin of x* in ℂⁿ, which is the
  domain of Poincaré's linearizing map (Ilyashenko and Yakovenko, *Lectures on Analytic Differential Equations*, 2008, ch. 1).
  States whose runs never reach x* are left undefined. For the RPE slice ṙ = 0, r complex (κ = 4/3, so the field is rational
  and has no cuts of its own), the basin is a lens about r = 1, |Im r| up to about 0.35 near Re r ≈ 1, narrowing to cusps on
  the real axis toward r → 0 and large r. The real segment lies inside it. Runs from outside stay bounded and do not approach x*
  in 2000 time units, so its edge is the basin's boundary, not a set of poles. The Viewer draws it as an analytic landscape (|ψ| as
  height, arg ψ as hue).
- **Resummed series** (`principalContinuation`, a planar oscillation with two coordinates; a resummation, not an analytic
  continuation): ψ = e^{h(E)} P(q), h and P
  polynomials computed from the equations alone, h the angle average of ln(ψ/linear part). The winding of ψ's phase makes
  the terms of its Taylor series large long before any singularity; with it taken out the same number of terms reaches
  much further inside the disc (RPE, order 30: 5·10⁻⁴ at r = 1.9, where the Taylor series is off by 10⁶). Catalogue `series` entries with
  `coordinates` load in this form when the entries asked for share the equilibrium, otherwise as Taylor series. It
  carries its twist, so `klqr` takes `twist: true`.
- **On the basin** (`core/PrincipalEigenfunctions.hpp`, stage `principal_eigenfunctions`): a free trajectory gives
  ψ at its samples exactly, ψ(x_k) = e^{λ(t_k − t)} ψ(x(t)) with t the time it enters the region where the series
  holds (Lan and Mezić 2013, *Physica D* 242:42-53); a record that ends earlier is continued by the
  integrator. One expansion per mode is fitted to these values, with ψ and ∇ψ exact at x*:

  ψ(x) ≈ e^{h(E)} Σ c_ij T_i(q₁/s) T_j(q₂/s), E = q₁² + q₂².

  The factor e^{h(E)} (the *twist*; a planar oscillation only) takes out how the phase and size of ψ wind with
  amplitude when the frequency and damping depend on it. h is the even part of ln(ψ/linear part) along the q₁
  axis, which equals the averaged equations' phase and amplitude (Sanders, Verhulst and Murdock 2007) to
  leading order and needs no average. q(x) are coordinates that vanish at x*: the catalogue's (square roots of the
  potential and kinetic energy above x*), the job's `coordinates`, or the linear ones. Without the twist, or in
  coordinates whose E is not the energy, polynomials may not converge at all.

```json
{"name": "principal_eigenfunctions", "settings": {"degree": 12, "additional_sources": ["..."]}}
```

  Other settings: `equilibrium` (a guess; default the end of the first record), `coordinates` (expressions, or `"linear"`),
  `twist`, `twist_degree`, `series_order`, `series_tolerance`, `maximum_time`, `sample_stride`. The krom holds ψ at every
  sample, its pairs' generator residual on the leading record, and in `principal_eigenfunctions` of its
  metadata the error of the expansion on the fifth of the samples kept out of the fit. The expansion holds on
  the part of the basin the records cover (it is a polynomial: it fails quickly outside). Its gradient is exact, so
  `control_representation: exact` uses ∇ψ·g directly. The values are as accurate as the records' integration.
  Refused: an equilibrium that does not attract, a resonance, a record of another basin, forced data.

**Regions and lattices of an attracting focus** (catalogue `regions` and `lattices`, loaded with the eigenfunctions into the
spectrum). With λ₁ = σ + iω, σ < 0, the principal coordinate w = ψ makes the flow linear, w′ = λ₁w. For every μ, G(w) =
|w|^{Re μ/σ} e^{ik arg w} times any function constant along the spirals is an eigenfunction with eigenvalue μ, with infinite
multiplicity. Its square is integrable at w = 0 exactly when Re μ < −σ = −tr Df(x*)/2, so in L² of a compact forward-invariant
neighbourhood every point of the half-plane Re μ < −σ is an eigenvalue (in discrete time the disc |z| < e^{−σΔt}, just outside the
unit circle) and the line Re μ = −σ is continuous spectrum, the eigenvalues' limit points. In continuous functions only Re μ < 0 and
μ = 0 remain (the open unit disc and 1). Smooth eigenfunctions are the lattice ψ^m ψ̄^n, μ = mλ₁ + nλ̄₁ (Kvalheim and Revzen
2021). For the RPE −σ = viscosity/2, for the Duffing wells δ/2, for the pendulum b/2. The inviscid RPE (κ = 4/3) has eigenvalue 0
with every function of the energy and continuous spectrum on the whole imaginary axis: Ω(E) falls from ω₀ = √(3κG − S) toward 0
(about E^{−1/3}), so the bands n Ω(E) cover it (Mezić 2020, section 11).

**Smoothness orders and completeness.** Between C⁰ and C^∞, a region with `"orders": [1, 2, 3]` loads one region per order k
(`"<k>"` in its id and texts becomes k, and `k` is defined for its bounds): non-polynomial C^k eigenfunctions exist exactly for
Re μ < k λ_slow, λ_slow the largest real part of the linearization (functions |ψ_slow|^ν, ν > k not an integer), and off the
lattice none has Re μ > k λ_slow (Kvalheim and Revzen 2021, Prop. 6); the line itself is open. Any region or lattice may carry
`"completeness": {"status": "proved" | "open", "statement": ...}`, archived as `completeness` and `completeness_statement`:
"proved" means the set holds every eigenfunction of its function space on its stated domain. The proofs: on a basin every
eigenfunction is e^{−μτ(x)} g(σ(x)), with τ and σ the time and point at which the orbit crosses a closed surface around the
equilibrium, for any μ and any g, so the function space decides everything at the equilibrium; the C^∞ lattice is complete when
the field is C^∞, the linearization diagonalizable and the rates non-resonant (Kvalheim and Revzen 2021, Thm. 3; Thm. 4 for an
attracting cycle). A planar lattice function is unbounded at its basin's boundary, so a phase space with several basins (Duffing,
the pendulum's cylinder) has no globally smooth eigenfunctions but constants. The viscous RPE has one basin, the whole phase space
(its energy decreases, its sublevel sets are compact for κ ≥ 1, and it has one equilibrium), so its lattice is its complete smooth
spectrum. On escaping orbits (Morse, Pöschl–Teller, Kepler with H at or above the escape energy) every μ is a C⁰ eigenvalue and
L² has none. Lattices whose non-resonance or basin is unchecked (Lorenz, Rössler, Chua, Hindmarsh–Rose, Hodgkin–Huxley, the
Van der Pol node, Marmottant across its kink, Reddy–Szeri, Liu, FPUT, Hénon–Heiles) are marked "open".

**Isochrons, isostables and B_ψ as fields** (stage `domain_field`). `operation: "phase_amplitude"` turns an eigenfunction (from the
library, any krom, or a `laplace_average`) into its phase arg ψ, whose level sets are the isochrons, and ln|ψ|/Re λ, whose level
sets are the isostables (Mauroy, Mezić and Moehlis 2013, *Physica D* 261:19-30). `operation: "input_action"` is ∇ψ·g, the
input map B_ψ of each mode. `function: {"laplace_average": {"observable": ..., "eigenvalue": [re, im]}}`
(`core/LaplaceAverage.hpp`) computes the eigenfunction inside any scalar measurement by averaging along trajectories from the
grid's points: no fit, and no smoothness at the equilibrium is needed. With Re λ = 0 it is the Fourier average of a limit
cycle, whose phase is the asymptotic phase (Mauroy and Mezić 2012, *Chaos* 22:033112). Its error falls with the duration; near an
equilibrium the duration is limited by the integration error growing as e^{-Re λ t}.
Sources: Brizard (arXiv:1108.4970) and Jaffé and Brumer (1984, *J. Phys. Chem.* 88) for the
pendulum; DLMF §22.19 for the elliptic solutions; DeMarcus (1978), Kuru and Negro (2008,
arXiv:0709.4649), Delisle-Doray et al. (2019, arXiv:1812.11582) and Henrici and Kappeler
(arXiv:0802.4252) for the Morse, isotonic, Pöschl–Teller and cosh oscillators; Murray and Dermott
(1999), chapter 2, for Kepler's equation; Mezić (2005, *Nonlinear Dyn.* 41) for linear modes.

## H-SVD: Hankel basis and coordinate record

`hankel_svd` (also `hankel_pod`) takes the same time-series records as H-DMD and produces two
objects:

- **`HankelBasis`** (`core/HankelBasis.hpp`, `dynsyslab.hankel-basis/v1`): the window layout, U,
  Σ, the optional mean and the origin. `coordinates(window, scaling)` gives either
  q = Uᵀ(h − mean) (`energy`) or ξ = Σ⁻¹q (`whitened`, the history-basis convention).
- **A coordinate time series.** The output archive stores `time` and `values` = coordinates, one
  row per window, labelled by the window's newest sample when `window_alignment` is `end`. Its
  channels are `hsvd[k]`, `value_space` is `history-coordinates` and `state_source_archive` names
  the original solve. It loads as an ordinary time series, so it can feed H-DMD, SINDy or a
  controller.

For the same uncentered window matrix and rank, H-DMD's eigenfunctions are ψ = W⁻¹q, so they are a
fixed linear change of basis of the H-SVD coordinates. States are matched to the samples by time,
so an H-DMD fitted on H-SVD coordinates still interpolates on the original solve's full state.

### Window settings

Use the `window` object, `{"delays", "columns", "sample_stride", "delay_stride",
"snapshot_stride"}`, together with `window_alignment` (default `"end"`: a window is labelled by its
newest sample, so values use only history), for both methods. The legacy keys disagree:
`matrix_size` means the number of delays in H-SVD but the number of columns in H-DMD. They remain
readable only for old jobs.

## Adding representations with SINDy

Representations have names, unique within an object: `interpolation`, `time-delay` (H-DMD's window
map) and `polynomial` (a monomial dictionary expansion; other dictionaries are named after their
term kind). Jobs, the Viewer and K-ROMs choose a representation by name. A kind such as `expansion`
still works when only one representation has it.

The `sindy` method publishes a krom. What it is given decides what it does:

| Given | SINDy does | Publishes |
|---|---|---|
| `"eigenvalues": [[re, im], …]` | fits each eigenvalue's eigenfunction and normalizes it | a new krom |
| a spectrum (any archive with eigenvalues that is not a krom) | the same, for all modes or `modes` | a new krom |
| a krom (`krom`, `eigenfunctions`, `spectrum_archive`, or the preceding method's object) | fits the selected modes, calibrates them to the eigenfunctions' own values, and adds the polynomial | the krom's child |
| nothing, or `"eigenvalues": "from_data"` | also finds the eigenvalues from the training data | a new krom |

In H-DMD → SINDy, SINDy receives H-DMD's krom. It keeps its eigenvalues and publishes a child with
three representations. The polynomial is evaluated; `make_default: false` keeps H-DMD's.

**Fit.** The default `fit: "nullspace"` solves the generator equation alone, as published (Kaiser,
Kutz & Brunton, *Mach. Learn.: Sci. Technol.* 2, 035023, 2021). Given eigenfunctions, it then takes
the least-squares complex scale c_j = p_jᴴψ_j / p_jᴴp_j, where ψ are the eigenfunctions' values at
their samples. Eigenfunctions are defined up to such a factor. `fit: "anchored"` (opt-in) solves, for
each mode, min ‖Θ(X_a)ξ − ψ‖² + w‖(Γ − λΘ)ξ‖². Here X_a are the states at the samples (through the
origin), Θ the polynomial library and Γ its rate along the dynamics. The weight w is `anchor_weight`
(default 1) times tr(Θ_aᵀΘ_a)/tr(G(λ)). The anchored fit trades generator residual for agreement, so
when the library cannot represent the references it no longer returns an eigenfunction. H-DMD's
values, for example, cover only its last window (near rest for a decaying trajectory).

**Normalization.** Without reference values, or for a mode whose polynomial disagrees with its
references beyond `agreement_tolerance`, each eigenfunction has unit RMS over the training rows and
is real and positive at the first row. A disagreeing reference fixes no meaningful factor.
`metadata.agreement.calibration` records `reference`, `normalized` or `anchored` for each mode. If any mode
is not on its reference, the polynomial krom is another set of functions: input maps are dropped
(`agreement.dropped_input_maps`), catalog readouts are refitted, and what cannot be refitted is listed.

**Agreement.** `agreement_mismatch` records ‖c_j p_j − ψ_j‖/‖ψ_j‖ for each mode, at the samples.
Modes above `agreement_tolerance` (default 0.1) are listed in `metadata.agreement.flagged_modes`, and
SINDy warns.

**Eigenvalues from data** follow Kaiser, Kutz & Brunton (2021), Algorithm 1:
1. The initial guesses are the eigenvalues of the library generator K = Θ⁺Γ, the generator EDMD
   matrix (Klus et al., *Physica D* 406, 132416, 2020).
2. For each guess, SINDy takes the sparse minimizer of ‖(Γ − λΘ)ξ‖/‖Θξ‖ (with Θξ − mean in the denominator when λ ≠ 0 and the library holds the
   constant, which is then the residual-minimizing one). It uses sequential thresholding,
   not their alternating-directions search.
3. It updates λ ← ⟨Θξ, Γξ⟩/⟨Θξ, Θξ⟩ until λ settles.
4. It validates each eigenpair along the training series by the error of φ(x(t)) against c e^{λt}
   (their Eq. 47), with c fitted by least squares. The trivial λ = 0 and eigenvalues above
   `validation_tolerance` are dropped; `metadata.eigenvalue_estimate` records the candidates.

A finite library may not be closed under the dynamics, so this can miss eigenvalues. Use one
trajectory.

**Children.** Archives are immutable, so SINDy publishes a new krom: a child of the one it was
given, `krom.parent = {path, sha256, modes}`. It holds its own coefficients, its readouts, the
calibration and the agreement. Readers rebuild the parent's representations, samples, readouts and
maps from the parent archive, refusing it if it is missing or changed. Nothing large is copied:
H-DMD's window map and samples stay in H-DMD's krom.

**Representation choice.** `krom_extract` (and `control_regression`) take
`eigenfunction_representation`; the default is the krom's first. The child krom lists it first in
its `order` (also written as `eigenfunction_representation_name`). A K-ROM's input map needs ∇ψ
with respect to the state, so a `time-delay` K-ROM (a function of past windows) refuses a state and
its exact map. To compare representations in control, change this setting in the K-ROM stage and
rerun the experiment.

## Archive: the krom (`dynsyslab.krom/v1`)

The arrays are:

- `continuous_eigenvalues`, `discrete_eigenvalues`, and the spectrum's evidence (`eigenpair_residual`,
  `pseudospectrum_*`, `spectral_bands_json`, `spectral_measures_json`; `core/SpectrumArchive.hpp`);
- `eigenfunction_values`, `training_time`, `training_sample_indices`;
- `interpolation_points`, the interpolation's base points q_k (samples × domain dimension);
- `window_map` (modes × rows): row j is eigenfunction j's own linear map from a raw window, so each
  eigenfunction stands alone.

`loadKoopmanModel(path).eigenfunction(j).as(representation)` gives one eigenfunction on its own,
with every representation it has and `representation` as its default. Its window map reads raw
windows built by `HankelWindowLayout::window_at` from the channels and layout its description
names, so new windows of the right length evaluate without the producing method. The archive is
the `krom` data object ([DATA_OBJECTS.md](DATA_OBJECTS.md)), which also holds the readouts and
input maps.

`metadata_json.krom` holds the origin (the input series, by path and SHA-256), the
input channels, the representations in order and any parent; H-DMD's default errors are in
`metadata_json.eigenfunction_errors`. The interpolation's
description holds its domain, with its state map, and its interpolant. The window map's
description holds the window layout: the record columns, lags, scales, delays and strides. Together
with `training_sample_indices`, this says exactly which input values each eigenfunction value came
from, without copying them. `loadKoopmanModel` uses the interpolation as stored. Archives written
before the shared interpolation (with `domain__<name>` arrays) are refused and must be regenerated.

## Planned: SINDy model access

SINDy still reaches past its inputs. On a coordinate-change archive, it reloads the solve and
recomputes q(x). Its default `gamma_method: system_rhs` also evaluates a fixed model f(x, u).

The fix: SINDy must take the dynamical system only from what it is handed, through the origin
pointer of its time-series record, of its spectrum or of another input object. When a system is
found, it may use that system's equations for Γ. When none is found, it falls back to finite
differences or another numerical derivative of the record. It must never assume a model.

## Known limits

- **An interpolated scalar domain can be multivalued.** ψ(h) depends on the whole window, so a
  scalar channel such as echo does not determine it. On the RPE baseline, the best single-valued
  function of e leaves about 70% of ψ's variance unexplained.
- **Start-aligned windows are not causal.** Legacy H-DMD jobs align windows at their start, so
  ψ_k depends on later samples. The window map records `causal: false` for them. Use
  `window_alignment: "end"` for an online map.
- **Full-set window-map evaluation is expensive.** It costs one ΦᴴH product and a Cholesky solve
  of the rank × rank Gram matrix, which is factored once. Extraction materializes T rows only for
  the kept modes.
- **Interpolant gradients are finite differences** of the chosen interpolant.

References: Arbabi & Mezić, *SIAM J. Appl. Dyn. Syst.* 16 (2017); Brunton et al., *Nat. Commun.* 8
(2017); Schmid, *J. Fluid Mech.* 656 (2010).
