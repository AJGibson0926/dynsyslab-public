# Functions on their domains and coordinate maps

A function (an observable or an eigenfunction) lives on a domain: the coordinates q it takes as
input (`FunctionDomain`, see [Spectrum and eigenfunction objects](EIGENFUNCTION_OBJECTS.md#domains)).
This guide covers sampling a function on its domain, moving functions between state spaces through a
coordinate map, the Koopman action of the flow on a function, and how Viewer draws all of these.

## Core objects

| Object | Header | What it is |
|---|---|---|
| `DomainGrid` | `core/DomainGrid.hpp` | A rectangular grid on some axes of a `FunctionDomain`. Coordinates that are not gridded stay at `anchor`, so a grid is also a slice of a larger domain. The first axis varies fastest. |
| `GridField` | `core/DomainGrid.hpp` | Complex values at every grid point (points × outputs) and a status per point: `valid`, `undefined` (evaluation failed or was not finite), `conflict` or `noPreimage`. Push-forwards also keep the fibre `spread` and sample `counts`. |
| `evaluateOnGrid` | `core/DomainGrid.hpp` | The one grid service: an `Observable` (grid in its state space), a `FunctionRepresentation` (grid in its own q) or any point function. Viewer's observable and K-ROM heat maps use it, on a few threads (`workers`, for functions that may be called concurrently). |
| `dynsyslab.grid-field/v1` | `core/GridFieldArchive.hpp` | The archive of one or more `GridField` frames on one grid, written by the `domain_field` job and read by Viewer. |

## Coordinate maps (`core/CoordinateMaps.hpp`)

An instantaneous coordinate transformation is an `Observable` h: X → Q of the state; the
`coordinate-transform` job applies such a map to time series and pushes rates through Dh. History
(Hankel) coordinates are measurement maps. They are a map of the state only while no input acts:
then the window holds the measurement along the unforced orbit that ends at x, and
`historyMap(system, m, transform)` is that map, Φᵢ(x) = Σₖ Uₖᵢ m(φ₋ₛₖ(x))/σᵢ with the frozen
transform's U, σ and clock (the same convention as `CausalHistoryProjector`; delay embedding: Takens
1981, Broomhead and King 1986). States whose backward orbit leaves the valid set within the window
are undefined. Under control the window also holds the recent input, so ξ is not a function of the
state. On functions a map acts two ways:

- **Pull-back** `pullBack(G, h)` = G ∘ h, with the exact chain-rule Jacobian. It is defined wherever
  h(x) lies in G's domain. A domain's state map is exactly this pull-back.
- **Push-forward** `pushForward(g, h, source, target)` = E[g | h = q], the average of g over the
  source samples that land in each target cell. It is a function of q only where g is constant on
  each fibre h⁻¹(q). The fibre spread max |g − mean| measures how far it fails: above the tolerance
  (relative to max |g|) the cell is a `conflict`, and cells no source sample reaches have
  `noPreimage`. (Conditional expectation; Lasota and Mackey, *Chaos, Fractals, and Noise*, 1994.)
  It takes g as a function or as samples already on a grid (`pushForward(GridField, h, target)`),
  so functions computed on a whole grid at once (a continued eigenfunction, a Laplace average, a
  stored field) push forward too.
- **Round trip** `roundTripError` = |h^* h_* g − g| on the source grid: zero exactly where g factors
  through h, and large where h loses information about g. This marks where a function pushed to,
  say, (e, e′) cannot be pulled back cleanly to (r, r′).
- **Fold set** `mapVolumeFactor(h, grid)` = √det(Dh Dhᵀ), the local volume factor (area formula;
  Evans and Gariepy, 2015). It vanishes where Dh loses rank, where sheets of h meet.
- **Flow map and Koopman action.** `flowMap(system, t)` is the flow Φᵗ of the unforced system
  (classical RK4, Hairer, Nørsett and Wanner 1993) as a map X → X. Its pull-back is the Koopman
  operator, Uᵗ g = g ∘ Φᵗ (Koopman 1931, *PNAS* 17). `koopmanAction(g, system, grid, dt, steps)`
  samples g ∘ Φ^{k dt} for k = 0…steps; it shows the flow acting on the function rather than on
  the state, and Uᵗ ψ = e^{λt} ψ for an eigenfunction.

The objects stay layered: `FunctionDomain`, `Observable`, `DomainGrid` and the expansions are in the
foundation library, the coordinate maps in the observation library, the job in the workflow and
the drawing in Viewer. Nothing below depends on anything above it.

## The `domain_field` job

```json
{"name": "domain_field", "settings": {
   "function": {"expression": "x_1*cos(x_2)"},
   "domain": {"lower": [-1, -1], "upper": [1, 1], "points": 101},
   "operation": "koopman_action", "time_step": 0.1, "steps": 8}}
```

- `function`: `{"observable": name}`, `{"observables": [...]}`, `{"expression": text or [texts],
  "variables": [...]}` (parameters are constants), `{"library": id}` (a shell entry plots its band's
  profile e^{iφ}) or
  `{"krom": path, "modes": [...]}`. A K-ROM whose coordinates cannot be computed from the state is
  sampled on its own q. `{"complexified": {"library": "principal", "axis": 0, "at": [1, 0], "order": 40,
  "maximum_time": 300}}` evaluates a principal series entry at complex states (`core/ComplexContinuation.hpp`): the domain
  is the complex plane (Re, Im) of state `axis`, the others held at `at`, and `domain` must give its bounds. States the
  complexified flow does not carry to the equilibrium are undefined. `{"continued": {"library": "principal"}}` is the same
  entry on the real state grid: the exact eigenfunction on the whole basin, or for a repelling equilibrium (Van der Pol's
  focus) on its backward basin, the interior of the cycle. A system with no catalogue entry, but whose equations are
  expressions, gives `{"continued": {"equilibrium": [6.1, 6.1, 14], "mode": 0, "order": 20}}` instead: the Poincaré series
  of linear mode `mode` (by decreasing real part, a pair's upper member first; 0 is the slowest) computed from the
  equations at the equilibrium near the guess (`core/EquilibriumSeries.hpp`), continued the same way; `complexified`
  takes it too.
- `domain`: bounds, points, `axes` to grid and `anchor` for the rest. The default is the source
  trajectory's bounds with 4% padding, on every coordinate up to three.
- `operation`: `evaluate` (default), `koopman_action`, `push_forward`, `pull_back` (the function is
  then written in the map's output coordinates), `round_trip` or `fold_set`.
  `{"field": "grid-field.npz"}` (or `{"archive": ..., "frame": k}`) reuses a stored `domain_field`
  result on its own grid, so a costly ψ is computed once and then pushed forward through several maps.
- `map` (a coordinate map, given like a function point by point, or `{"history": {"transform_archive":
  path}}` for the history coordinates of the unforced system, `path` a history basis or coordinates
  built with one) and `target` (the grid on Q, by default the bounds of h over the domain) for the
  map operations; `tolerance` for conflicts and `oversampling` (default 3) for the source refinement.
  A function computed on a whole grid is evaluated on the refined grid, which multiplies its cost by
  oversampling²; a stored field is used as it is.

  ```json
  {"function": {"field": "${psi.archive}"},
   "map": {"history": {"transform_archive": "${xi.archive}"}},
   "operation": "push_forward", "target": {"points": 121}, "tolerance": 0.02}
  ```

  `examples/native/experiments/rpe-psi-pushforward/psi-pushforward.json` pushes the continued RPE ψ
  onto the echo e and onto (ξ₁, ξ₂) of the 0.05 τ and 1.275 τ history windows this way.

### K-ROMs of a measurement, gradients and scaling

- `{"krom": ..., "modes": [0], "coordinates": {"observable": "far_field_acoustic_echo"}, "coordinate_range":
  [[low, high]]}` draws a K-ROM fitted on a measurement q as ψ(q(x)) over the state space. States with q(x) outside
  the range are undefined; give the training range to avoid drawing extrapolation. ψ(q(x)) takes one value on each
  level set of q, so it cannot separate states that q does not.
- `operation: "input_action"` is β = ∇ψ·g and `"gradient_norm"` is |∇ψ| over the state (the quantities that scale the
  input of KLQR on eigenfunctions; Kaiser, Kutz & Brunton, *Mach. Learn.: Sci. Technol.* 2, 2021).
- `operation: "conformal_distortion"` (planar states) gives, per function, two real outputs: the distortion
  $D = \lvert \nabla \psi \rvert^2 / (2 \lvert \det J \rvert)$, with $J$ the Jacobian of
  $(\operatorname{Re} \psi, \operatorname{Im} \psi)$, which is 1 exactly where ψ is conformal (the Cauchy-Riemann
  equations) and larger the more ψ stretches one direction against the other; and the shear share, the part of
  $\lvert \nabla \psi \rvert^2$ from the phase changing across the level sets of $\lvert \psi \rvert$ (0 where ψ
  vanishes). `scales` divides each partial derivative, to read D in coordinates such as $(\omega_0 r, \dot r)$.
  Ported from the isochron study of 2026-12-01, where the mean of $\log D$ along a target ranked how hard a K-ROM's
  eigenfunction is to control.
- `divide_by`: `[re, im]`, `{"input_map_of": krom}` or `{"input_action_at": [x...]}`, so that eigenfunctions with
  different normalisations can be compared.

## Lifting a function over folded coordinates

`operation: "lift"` draws ψ on the graph of a coordinate `map` h instead of pushing it forward: the state grid is kept,
and ψ is single valued on the surface (y₁, y₂, y₃) it parametrises, even where h folds the state plane. The map gives
three coordinates, or two with `"height": i`, state component i as the third. Fold lines are where the sign of
det ∂(y₁, y₂)/∂x changes. Unlike a Riemann surface (`RIEMANN_SURFACES.md`), sheets of a real map meet along fold lines,
not at branch points.

The report `lift` tests the triangulated image of the grid: `overlap_2d`, the share of states whose (y₁, y₂) a distant
triangle also covers, and `crossing_3d`, the share of cells of the lifted surface that a distant cell crosses (Möller &
Trumbore, *J. Graphics Tools* 2, 1997). Grid neighbours within two steps are not counted. These are exact for the mesh,
not proofs that the coordinates are one-to-one (Takens, 1981; Sauer, Yorke & Casdagli, *J. Stat. Phys.* 65, 1991).
A `{"history": ...}` map gives the H-SVD latent coordinates of any scalar observable (a catalog name or an
`expression`); `"coordinates"` picks which of them to draw. A coordinate whose singular value is at roundoff level is refused. `resources/latent-lift/latent-lift.job.json` does the whole
chain for any system: observable, H-SVD fit, lift and both figures.

```powershell
dynsyslab-cli run resources\latent-lift\latent-lift.job.json --archive-root out --param run=... --param observable=... --param delays=... --param domain=...
```

`run` is an unforced trajectory archive. `function` defaults to the continued principal eigenfunction, which needs a
system that provides it (otherwise pass, e.g., `{"laplace_average": {"observable": "position"}}`); the lift itself needs a 2-D grid of states (a 2-D slice of a larger system) and one function.

## The Koopman analysis plot set

`resources/koopman-analysis/koopman-analysis.job.json` draws the standard figures for one fit and one controlled run:
the spectrum with its pseudospectrum (Colbrook & Townsend, *Comm. Pure Appl. Math.* 77, 2024; EDMD: Williams,
Kevrekidis & Rowley, *J. Nonlinear Sci.* 25, 2015), ψ, |∇ψ|, |β|, arg β, and r, echo and u with their amplitude spectra.

```powershell
dynsyslab-cli run resources\koopman-analysis\koopman-analysis.job.json --archive-root out --param fit=... --param krom=... --param run=... --param target_states=... --param function=... --param divide_by=...
```

Each `--param` value is JSON. `fit` needs a stored pseudospectrum (a ResDMD fit with `residual_grid`). The other
parameters have defaults at the top of the job file. SVG and HTML export do not draw the contours or colour bands;
use PNG.

## Viewer: plotting a function on its domain

Opening a grid-field archive offers **Function on its domain**:

- **2-D domain.** Heat maps. A complex scalar defaults to domain coloring (hue = phase,
  brightness = magnitude; Wegert, *Visual Complex Functions*, 2012), with a magnitude panel beside
  it. The toolbar switches to real/imaginary or magnitude/phase in place, without re-evaluating the
  grid; the same switch now works on observable phase maps of complex observables.
- **Analytic landscape.** A `complexified` field opens on a 3-D surface of |g| coloured by arg g (`ComplexLandscape.hpp`),
  heights clipped at three times the 75th percentile, with a mesh every twentieth node. This is the classical picture of a
  complex function (Jahnke and Emde, *Tables of Functions*, 1909; Abramowitz and Stegun 1964, fig. 6.1 for Γ).
- **Real, unit-modulus and unbounded functions.** A complex function that is real everywhere (an isostable) is drawn as a real
  heat map, centred on zero when it changes sign so its zero set is the middle colour; one of constant modulus (an isochron)
  by its phase alone. Colour ranges stop at the 2nd and 98th percentiles, magnitude panels and domain-colouring brightness at the
  95th, so a function that grows without bound toward a cycle or a basin's edge does not wash out the rest.
- **Status.** Points that are not valid are blank in the value panels. A separate status panel
  shows undefined, conflict and no-preimage points, and push-forwards add a fibre-spread panel.
- **Frames.** Each frame, such as each step of the Koopman action, is its own page.
- **3-D domain.** Five slices across the third axis as 2-D panels, plus a 3-D view of the same
  slices as translucent stacked planes (farthest drawn first, invalid points transparent) that the
  3-D camera can orbit.
- **1-D domain.** Curves (real and imaginary parts for complex values).
- **Four or more dimensions.** A grid gridding two or three axes with the rest at `anchor` is a
  slice; the job grids at most three axes by default.

Observable phase maps and K-ROM heat maps evaluate through the same `evaluateOnGrid` service.

## Animations

An animation is a Viewer payload whose pages are frames. The plot toolbar then shows first, back,
play/pause, forward and stop controls and plays the frames on a timer; animations play on opening
by default.

- **Frame series.** A grid-field archive with several frames (the Koopman action) is an animation.
  Its real-valued panels share one colour range across all frames, so colours compare between
  frames. `"animation": {"frame_seconds": 0.25, "loop": true, "autoplay": true}` in the
  `domain_field` settings sets the timing.
- **Composed animations.** The `animation` job strings any views of any archives into one
  animation (`dynsyslab.animation/v1`):

  ```json
  {"kind": "postprocess", "sources": ["${action.archives[0]}", "${solve.archives[0]}"],
   "methods": [{"name": "animation", "settings": {
     "title": "Pendulum", "frame_seconds": 0.25, "columns": 2,
     "panels": [{"view": "domain_field"}, {"view": "phase"}]}}]}
  ```

  Each source is a panel drawn in its view. Frame k shows page k of every panel; a panel has
  either one page (held in every frame) or the full frame count, so panels stay in place.
- **HTML player.** `DynSysLabViewerCli animate --source ARCHIVE --view animation --output
  player.html [--every n] [--width W --height H]` renders every frame with the Viewer canvas into
  one self-contained HTML page with the same controls (first, back, play/pause, forward, stop), a
  frame slider and a speed choice, for chats, reports and browsers.
- **Catalog.** Animation and grid-field archives are classified by their declared `format`, so a
  name such as "koopman-action" no longer makes Viewer open them as K-ROMs.
- **Example.** `examples/native/animations/koopman-action-demos.json` animates the Koopman action
  on a state component for the undamped pendulum, Duffing oscillator and Rayleigh-Plesset bubble
  beside their phase portraits, and pushes the bubble radius forward into the far-field echo
  coordinates (e, e′).
