# Ergodic partition and ergodic quotient

The ergodic partition splits state space into invariant sets on which the time average of every
observable is constant (Mezić & Wiggins 1999). Time averages are the projections of observables onto
the invariant (eigenvalue 1) eigenspace of the Koopman operator (Mezić 2005). Colouring each initial
condition by its averages is the mesochronic plot (Levnajić & Mezić 2010). The vector of averages of a
fixed dictionary is a point of the ergodic quotient. Its geometry separates tori, islands, chaotic seas
and coexisting attractors (Budišić & Mezić 2012; reviewed in Budišić, Mohr & Mezić 2012).

DynSysLab computes the partition from sampled orbits: the stroboscopic samples of a sweep or of a run,
the orbits of a map, or the samples of an autonomous flow at a fixed clock.

## Core (`core/ErgodicPartition.hpp`, `core/ErgodicQuotientEmbedding.hpp`)

- **Dictionary.** Fourier harmonics f_k(u) = exp(2πi k·u) of the box coordinates
  u = (x − lower)/(upper − lower), for 0 < |k|∞ ≤ K, one of each pair ±k. An angle uses the box
  [−π, π), so its harmonics are exact. Automatic K is the largest with at most 64 wave vectors
  (K = 8 in one dimension, 5 in two, 2 in three).
- **Averages.** a_k = (1/N) Σ f_k(x_n) over the N samples (`ergodicAverages`).
- **Distance.** The Sobolev H^−s norm of the difference of the two empirical measures (Budišić & Mezić
  2012, eq. 3): D² = Σ w_k |a_k(x) − a_k(y)|², with w_k = [1 + (2π|k|)²]^−s and s = (dim + 1)/2.
  It is divided by √(Σ w_k), so it lies in [0, 2] (`ergodicDistance`). The distance is Euclidean in
  the weighted coordinates √w_k (Re a_k, Im a_k) (`ergodicCoordinates`).
- **Convergence.** The averages over the first and second halves of the samples are compared, and
  error = D(halves)/2. An orbit is *converged* when error ≤ `tolerance` (default 0.05) and it has at
  least 16 samples. A regular orbit converges as 1/N and a mixing one as 1/√N; a transient or an
  intermittent orbit may not converge at all. **An orbit that has not converged is never given a
  component**, and the Viewer draws it grey. This rule is ours, after the averaging tolerance that
  Budišić & Mezić use (2012, appendix A).
- **Components.** Single linkage joins two converged orbits when
  D ≤ max(0.02, 3 (error_i + error_j)) (`ergodicComponents`). This is the connected-component
  segmentation Budišić & Mezić suggest as an alternative to k-means. Two samples of one torus or one
  attractor join. Neighbouring tori of an integrable family stay apart, because each torus is its own
  ergodic set.
- **Reduced embedding.** A diffusion map of the converged orbits (`diffusionMap`), as in Budišić &
  Mezić 2012 after Coifman & Lafon 2006. The kernel is exp(−d²/4h), normalised first for density and
  then to a Markov matrix. The coordinates are λ_k χ_k. Automatic h is the smallest bandwidth that
  gives every point `neighbours` others with kernel ≥ e^−1.
- **Sweep coordinates.** `ergodicSweepColours` splits each parameter column into components and
  projects each component's mean quotient point on the two leading principal axes of all component
  means of the diagram. Because D is Euclidean in the weighted coordinates, this is classical
  multidimensional scaling of the quotient (Torgerson 1952). The ranks of the two coordinates colour
  the Viewer's ergodic mode. The same component keeps the same colour in every column.

## CLI gate: the `ergodic_partition` analytic query

```
dynsyslab-cli analytic query.json
```

```json
{"schema":"dynsyslab.analytic-query/v1","operation":"ergodic_partition",
 "map":{"name":"standard","k":0.9},
 "grid":{"x":[0,6.283185307179586,40],"y":[0,6.283185307179586,40]},
 "transient":0,"samples":4000,"diffusion":{"coordinates":4,"neighbours":8}}
```

- **Source.** Either `map` (the Chirikov standard map; Chirikov 1979), or `system` with a `driver`.
  A system is sampled once per drive period. For an autonomous flow, set amplitude 0 and give the
  sampling rate as `frequency_hz`.
- **Starts.** `starts` (a list of states) or `grid` (cell midpoints in the plane), up to 20,000.
- **Settings.** `transient`, `samples`, `angle_components`, `steps_per_period`, `box` (default: angles
  [−π, π), the map's torus, otherwise the samples' range plus 5 %), `max_wave`, `tolerance`,
  `min_samples`, `join_floor`, `join_factor` and `threads`.
- **Result** (`dynsyslab.ergodic-partition/v1`):
  - for each orbit: its start, error, converged flag, component (−1 when not converged) and diffusion
    coordinates;
  - the component sizes;
  - the dictionary and the settings used;
  - the references.

## Pipeline step for sweeps: `sweep labels`

The `sweep labels` command and the `sweep_labels` job (SWEEP_COLOURING.md) also write each chunk's
averages, once, to `<root>/sweep_ergodic/<the labels' hash>.json` (`dynsyslab.sweep-ergodic/v1`).
They do the same for each indexed run. Only the stored samples are read; nothing is re-swept.

The dictionary box is fixed once per root in `<root>/sweep_ergodic/box.json`, from the sample ranges of
the first sweep labelled (5 % margins, angle [−π, π)). Every later chunk uses that box, so averages from
all sweeps of a problem are comparable. A sidecar computed with another box is left unlabelled.

The convergence verdict is not stored. It is decided when drawn, from the stored error and the core's
default tolerance. The Viewer and the CLI therefore share one rule.

## Viewer: the **Ergodic** mode

`--sweep-mode ergodic` and `render --view sweep_composite:ergodic` open it. In this mode:

- the first quotient coordinate sets the hue, on a ramp from blue through green, orange and red to violet;
- the second coordinate sets the lightness (dark, middle, light);
- dark slate marks orbits whose averages had not converged;
- the usual slate marks orbits with no averages yet.

Ergodic components refine attractor identity. In a column, coexisting tori, islands and chaotic
components that share an attractor label get different colours, and components that sit on one
attractor share a colour. Code: `viewer/native/src/SweepErgodicColouring.cpp`.

## Tests

- `native/tests/ergodic_partition_tests.cpp`:
  - standard-map tori at k = 0.05: invariance along an orbit, and a monotone diffusion coordinate in the action;
  - pendulum librations and rotations: one component per energy level and sense of rotation;
  - damped double well: components equal attractor identity, and a transient is flagged;
  - chaotic standard map: 32 samples are flagged, 200,000 converge;
  - sweep colours and sidecars.
- `workflow/native/tests/ergodic_partition_query_tests.cpp`:
  - the query on the standard map and on the conservative pendulum;
  - on the driven damped pendulum, components are checked against attractor identity found independently from the stroboscopic samples.

## References

- I. Mezić & S. Wiggins, A method for visualization of invariant sets of dynamical systems based on the ergodic partition, Chaos 9:213–218 (1999), doi:10.1063/1.166399.
- I. Mezić, Spectral properties of dynamical systems, model reduction and decompositions, Nonlinear Dynamics 41:309–325 (2005), doi:10.1007/s11071-005-2824-x.
- Z. Levnajić & I. Mezić, Ergodic theory and visualization I: mesochronic plots for visualization of ergodic partition and invariant sets, Chaos 20:033114 (2010), doi:10.1063/1.3458896.
- M. Budišić & I. Mezić, Geometry of the ergodic quotient reveals coherent structures in flows, Physica D 241:1255–1269 (2012), doi:10.1016/j.physd.2012.04.006.
- M. Budišić, R. Mohr & I. Mezić, Applied Koopmanism, Chaos 22:047510 (2012), doi:10.1063/1.4772195.
- R. R. Coifman & S. Lafon, Diffusion maps, Applied and Computational Harmonic Analysis 21:5–30 (2006).
- W. S. Torgerson, Multidimensional scaling: I. Theory and method, Psychometrika 17:401–419 (1952).
- B. V. Chirikov, A universal instability of many-dimensional oscillator systems, Physics Reports 52:263–379 (1979).
