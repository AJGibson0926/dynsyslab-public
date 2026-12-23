# Classical linear-systems toolkit

Every linear model DynSysLab produces is an ordinary LTI realization once a
measurement and an input are chosen: a K-ROM in real split coordinates
(`A = generatorSplit`, `C` = named reconstructions, `B` = a named control map),
an H-DMD model, a DMDc/EDMDc model, or the linear part of a SINDy fit. This
toolkit applies standard linear-systems theory to all of them through one
`StateSpaceModel` value type. It complements, and does not replace, the
earlier [observability/controllability diagnostics](JOINT_HDMD_AND_LINEAR_ANALYSIS.md)
and the KLQE/KLQR runtime controllers.

## Where it lives

| Layer | Files | Role |
|---|---|---|
| Dense kernels (`dynsyslab_numerics`, `EigenNumerics*.cpp`) | `StateSpace.hpp`, `BalancedTruncation.hpp`, `SystemStructure.hpp`, `ControlDesign.hpp`, `SystemNorms.hpp` | algorithms on row-major `std::vector<double>` matrices |
| Classical frequency domain (`dynsyslab_numerics`, Eigen-free) | `TransferFunction.hpp`, `LoopMargins.hpp` | channel transfer functions and Bode data; loop robustness of LQR, Kalman, LQG and LTR loops |
| Adapters (`dynsyslab_linear_analysis`, Eigen-free) | `KoopmanStateSpace.hpp`, `analyzeStructure` (Kalman report plus PBH check) | K-ROM to `StateSpaceModel`; structure verdicts |
| Estimation and control sidecars (`dynsyslab_control`) | `ReducedOrderEstimation.hpp`, `ReducedOrderControl.hpp` | balanced-truncation LQE and LQR for K-ROMs |
| Workflow | `linear_systems` post-processing method (`LinearSystemsPostprocess.cpp`, `LinearSystemsClassical.cpp`) | KROM or A/B/C/D archive in, one immutable `.npz` out |
| Viewer | `LinearSystemsPayload.cpp`, `LinearSystemsLoopPayload.cpp` | `hankel_spectrum`, `gramian_spectrum`, `frequency_response`, `pole_zero`, `bode`, `nyquist`, `loop_bode`, `sensitivity` |

The library has no dependency on Koopman types except `KoopmanStateSpace.hpp`,
which converts a K-ROM into a `StateSpaceModel`.

`ControlDesign.hpp` is the single gain path. KLQR's `solveContinuousLQR` calls
`designLQR`, and KLQE's `solveContinuousLQE` calls `designLQE` (CARE by
duality). Only `ControlDesign.cpp` calls the numerics Riccati solver. Finite-horizon
KLQR still calls `numerics::solveFiniteHorizonLqr` directly, because the toolkit
has no finite-horizon design.

Eigen stays inside `dynsyslab_numerics` (see [NATIVE_COMPILE_GRAPH.md](NATIVE_COMPILE_GRAPH.md)).
No public header exposes Eigen types. The toolkit shares numerics' kernels rather
than duplicating them: one Lyapunov/Stein solver, one finite-horizon gramian, the
numerics zero-order hold, and the numerics CARE.

## Capabilities

**Model and simulation** (`StateSpace.hpp`)
- Continuous and discrete models (`TimeDomain`), validation, poles, stability.
- Discretization: zero-order hold, Tustin (exact inverse `continuousFromTustin`),
  forward Euler. ZOH simulation, impulse and step responses.
- Parallel connection (`G1 ± G2`, used for error systems) and similarity transforms.
- Stable/unstable additive split by a real matrix-sign spectral projection.
  Modes with `Re λ ≥ -margin` (`|μ| ≥ 1 - margin`) count as unstable, so marginal
  Koopman modes (equilibrium offsets, λ ≈ 0) are kept intact.

**Gramians** (`StateSpace.hpp`)
- Continuous Lyapunov `A X + X Aᵀ + Q = 0` and discrete Stein `A X Aᵀ − X + Q = 0`
  by Bartels–Stewart on the complex Schur form, with residual checks.
- Infinite-horizon controllability/observability gramians (stable models only).
- Finite-horizon gramians: Van Loan block exponential (continuous, any stability)
  and finite sums (discrete).
- Empirical gramians (Lall–Marsden–Glavaski): impulse responses and ±perturbed
  initial states averaged over perturbation scales; `snapshotGramian` builds
  `Σ w_k x_k x_kᵀ` from recorded snapshots, which is the data-driven route for
  nonlinear plants.

**Balancing and reduction** (`BalancedTruncation.hpp`)
- Hankel singular values by the square-root algorithm (SVD of `L_oᵀ L_c`).
- Balanced realization; directions with negligible HSV are dropped (numerically minimal).
- Balanced truncation and singular-perturbation residualization. Residualization
  keeps the DC gain exactly; truncation keeps `D`. Both satisfy
  `σ_{r+1} ≤ ‖G − G_r‖∞ ≤ 2 Σ_{i>r} σ_i`, and both are reported.
- Order selection by explicit order, by error tolerance, or numerically minimal.
- Unstable plants: the unstable/marginal part is kept exactly and only the stable
  part is balanced (`stablePart` and `reducedStablePart` give the exact error system).
- Every reduction returns `projection` `P` (`z_r = P x`) and `lift` `L` (`x ≈ L z_r`, `P L = I`).
- Data-driven realization: ERA (eigensystem realization from Markov parameters),
  OKID (Markov parameters from arbitrary input/output records through an ARX
  observer), and balanced POD (Rowley) from primal/adjoint snapshots.

**Structure** (`SystemStructure.hpp`)
- Controllability/observability staircases (orthonormal Krylov bases).
- Four-part Kalman decomposition with a structure residual, minimal realization.
- `analyzeStructure`: controllable/observable dimensions, uncontrollable and
  unobservable modes, stabilizable/detectable, and the PBH (`Pbh.hpp`) verdicts
  and smallest margins as an independent check.

**Design** (`ControlDesign.hpp`)
- Pole placement: Ackermann (single input, repeated poles allowed) and
  Kautsky–Nichols–Van Dooren robust eigenvector assignment (multi-input).
  Observer placement by duality. Every placement is verified.
- LQR: continuous CARE (the suite's Hamiltonian solver, reused) and discrete DARE
  (structure-preserving doubling).
- LQE: continuous and discrete steady-state Kalman filters (predictor gain and,
  for discrete models, filter gain).
- LQG compensator and closed loop; the closed-loop poles equal the union of the
  regulator and observer poles (separation principle, tested).

**Input/output** (`SystemNorms.hpp`)
- Frequency response (Schur-based, O(n²) per frequency) and singular values.
- H2 norm; H∞ norm by the Boyd–Balakrishnan/Bruinsma–Steinbuch Hamiltonian
  iteration (discrete models via the bilinear map).
- Transmission zeros of square systems (Rosenbrock pencil, QZ). Non-square
  systems are rejected explicitly.
- DC gain, modal damping table, SISO gain/phase margins.

**Transfer functions** (`TransferFunction.hpp`)
- `transferFunction(model, output, input)`: poles `eig(A)`, invariant zeros of the
  channel, gain `k` in `G = k Π(s−z)/Π(s−p)`, numerator and monic denominator
  polynomials, relative degree, and near-coincident pole/zero pairs
  (`cancellations`: uncontrollable or unobservable modes of the realization, which
  are reported rather than removed). `channel` extracts one SISO channel.
- `bode`: magnitude in dB and phase unwrapped along the grid. `unwrappedPhaseDeg`.

**Loop robustness** (`LoopMargins.hpp`, SISO loops, negative feedback)
- Loops: `stateFeedbackInputLoop` `K(sI−A)⁻¹B` (LQR at the input),
  `estimatorOutputLoop` `C(sI−A)⁻¹L` (Kalman filter at the output),
  `outputFeedbackInputLoop` `−C_K(s)G(s)` and `outputFeedbackOutputLoop`
  `−G(s)C_K(s)` for any compensator `u = C_K(s) y`, for example
  `LqgDesign::compensator`.
- `loopRobustness`: classical gain margins both ways (`gainMarginUpper`,
  `gainMarginLower`) and phase margin (angular distance from −1, 0–180°) with
  crossovers; the disk measures from `α = min|1 + L(jω)| = 1/‖S‖∞` (tolerated input
  gains `[1/(1+α), 1/(1−α)]`, disk phase margin `2 asin(α/2)`); `‖S‖∞`, `‖T‖∞`;
  nominal closed-loop stability; and `L(jω)` on the grid. The grid extends upward
  until a high-gain loop has rolled off, and includes `L(0)` and `L(∞)`.
- `loopTransferRecoveryCovariance`: Doyle–Stein recovery `W + q² B Bᵀ`. As `q²`
  grows, the LQG input loop tends to the LQR loop for minimum-phase plants; with a
  right-half-plane zero it does not (check `transferFunction(...).zeros`).
- Guarantees used as tests: an LQR loop and a Kalman loop (scalar `R`, `V`) keep
  `α ≥ 1` (gain margin `[1/2, ∞)`, phase margin ≥ 60°); an LQG loop has no
  guaranteed margin (Doyle 1978).

**Empirical (nonlinear) observability** (`EmpiricalObservability.hpp`, `dynsyslab_linear_analysis`)
- `empiricalObservability(system, observable, x0, t0, options)`: from `x0`, perturb each
  state by ±e_i, simulate the nonlinear ODE over a horizon with the recorded input
  (fixed-step RK4, input sampled at every stage), and integrate the output sensitivities,
  `W_ij = ∫ dy_i·dy_j dt`. For a smooth system and small e this is the finite-horizon
  observability gramian of the linearization along the trajectory; on a linear plant it
  equals `finiteObservabilityGramian` (tested). Also returns eigenvalues/vectors, the
  condition number, the instantaneous output Jacobian, and whether every perturbed run
  stayed valid.
- `scaledObservability(result, scale)`: `S W S` re-decomposed, so states with different
  units are comparable (scale = orbit RMS in the workflow).
- `estimationBoundStd(result, V)`: Cramér–Rao bound `sqrt(V (W⁻¹)_ii)` on estimating the
  state from the output window under white measurement noise of intensity V. It is local
  (linearization) and says nothing about global ambiguity (distinct states with similar
  output histories).

**Loops with a given controller and root locus** (`LoopAnalysis.hpp`)
- `analyzeFeedback(plant, controller)`: `u = -e^{-sT} (C(s) + sum_k K_k e^{-s tau_k}) y` around a single-input
  plant. `C` is a static gain, a state-space compensator or a transfer function (`transferFunctionModel`); the
  taps are a delay-line (history) controller. Returns margins including the **delay margin**, the gang of four
  `S`, `T`, `P S`, `C S` (Astrom & Murray 2008), open- and closed-loop poles and zeros (delay-free loops), and
  the Nyquist count `Z` of closed-loop unstable poles (argument principle for delayed loops; Nyquist 1932).
- `rootLocus(loop, gains)`: poles of `1 + k L = 0` with matched branches and the stable gain intervals
  (Evans 1948, 1950). Delay-free loops only.

## `loop_analysis` workflow method

Analyzes controllers you already have; nothing is designed. Several loops go in one archive, so a model's loop
and the plant's own linearization can be compared.

```json
{"schema": "dynsyslab.compute-job/v1", "kind": "postprocess", "label": "loops",
 "sources": ["plant.npz"],
 "methods": [{"name": "loop_analysis", "settings": {"loops": [
   {"name": "model", "plant": {"A": [[-0.06, 6.28], [-6.28, -0.06]], "B": [0, 1], "C": [[1, 0], [0, 1]]},
    "controller": {"gain": [0.2, 1.1]}},
   {"name": "sampled", "controller": {"gain": [2.0]}, "input_delay": 0.05}]}}]}
```

| Setting | Meaning |
|---|---|
| `loops[].name`, `label` | unique id and legend text |
| `loops[].plant` | `{A, B, C[, D]}`; omitted: those arrays of the source archive |
| `loops[].controller` | `{"gain": [...]}`, `{"A","B","C","D"}`, `{"numerator","denominator"}`, and/or `{"taps": [{"delay", "gain"}]}`; sign convention `u = -C y` |
| `loops[].input_delay` | pure delay in model time units |
| other controllers | `{"pid": {"kp","ki","kd","filter_time"}}` or `{"pid": {"ziegler_nichols": {"type","ultimate_gain","ultimate_period"}}}`; `{"zeros","poles","overall_gain"}` (lead, lag, notch) |
| designs | `{"pole_placement": {"poles"}}`, `{"lqr": {"state_penalty","input_penalty"}}` (plant `C = I`), `{"lqg": {..., "process_covariance","measurement_covariance"}}` |
| `step_responses` | `{"horizon","samples"}`: reference and input-disturbance steps (delay-free loops) |
| `loops[].open_loop` | the controller is a prefilter with no feedback |
| `loops[].reference`, `unit_dc_gain` | which output follows the reference; prefilter to unit DC gain |
| `root_locus`, `root_locus_gains` | default on; multipliers of the loop (default 0 and 400 points on 1e-3..1e3) |
| `frequency_points` | base grid (default 2000), refined where the curve turns |
| `minimum_phase` | `true`: at the gain crossover of a stable open loop, the phase of $L$ (and, for one output, of the plant and the controller) against the minimum phase that Bode's gain-phase relation gives from $\lvert L \rvert$ alone (Bode 1945). `minimum_phase.excess_phase_deg` is the extra lag of delays and right-half-plane zeros, `equivalent_delay` that lag over the crossover frequency, and `phase_margin_if_minimum_phase_deg` the margin without it |
| `plant_fit` | `{"numerator_degree":2,"denominator_degree":2,"maximum_frequency":w}`: a rational fit of a single-output plant's response below `w` by Levy's linearised least squares (Levy 1959), with its `zeros`, `poles`, coefficients and `maximum_relative_error` |

A job whose loops all state their plants needs no sources (`"sources": []`). Worked example:
`examples/native/case-studies/classical-servo`.

Run with `dynsyslab-cli run job.json`; plot with the Viewer views `nyquist`, `loop_bode`, `sensitivity`,
`gang_of_four`, `root_locus` and `step_response`. Arrays are `loop__<name>__*`; metadata `loop_robustness.<name>` holds every
margin (null = infinite). `linear_systems` loops also record `delay_margin` now. These are linear, local
statements: they say nothing about large excursions from the operating point.

## `controller_loops`: the classical loop of a Koopman controller

`controller_loops` passes `minimum_phase` and `plant_fit` through to its loops. Both are in
`core/FrequencyResponseFit.hpp`.

Reads a control run (the source), rebuilds its controller from the controller and solver blocks the run recorded about
itself (or from `controller` / `solver` settings, when no run is kept), and freezes it at each time in `times` along the
target (default state: the target state; `state` overrides). Plant and law are linearized by central differences at
`(x0, u0)`, then closed by the same `loop_analysis` as above, so the archive and Viewer views are the same.

`times` is a list or `{"start", "stop", "count"}`; each loop records its time, target state and input, and the Viewer draws
margins, poles, Nyquist and Bode plots along the target ([CONTROLLER_WINDOW.md](CONTROLLER_WINDOW.md)). The source may also be
the K-ROM itself when `controller`, `solver` and `initial_state` are given: no run is needed.

A job without sources names the plant instead, `"system": {"name", "preset", "parameters"}` beside `"methods"`, and states the
controller. Any feedback law is accepted, with or without a K-ROM: `pid`, `lqr`, `sdre`, `mpc`, `klqr`, `kpid`, `kmpc`. Without a
`count`, `times` gives one loop where neither the target nor the plant changes with time, else 41 over the part of the interval
in which the target does something new (one turn of the slowest sine, after its ramp).

| Law | Plant output | Controller `u = -C(s) y` |
|---|---|---|
| state law (exact ψ, ResDMD, static ψ(e(x))) | `y = x` | `C = -du/dx`, a gain row |
| law with integrator or filter states (`pid`, `kpid`, `klqr` with `integral_action` or `pid_correction`) | `y = x` | `C(s) = D + C (sI - A)^{-1} B`, the states frozen at rest on the target (`KoopmanFrozenFeedback.cpp`) |
| causal-history law on a window of the measured echo | `y = e = ∇e · x` | delay line `-Σ w_j e^{-s (L-1-j) T}`, `w_j = du/dy_j`, window length `L`, sample interval `T` |

A sampled law adds the zero-order hold as an input delay of half a sample to first order (Åström & Wittenmark,
*Computer-Controlled Systems*, 3rd ed., 1997, §7.3). The closed-loop poles of a delayed loop are the roots of
`det(sI - A + B C e^{-sT}) = 0` continued by Newton's method from the undelayed poles; a history law lists `log(mu)/T` of its
frozen sampled loop. The coefficients are frozen at `t0`, as in `tracking_prediction`: the verdicts describe the loop at that
time, not the time-varying loop. `input_memory` laws, estimators in the loop and history laws that also read the
state are refused. Tests: `dynsyslab_principal_postprocess_tests` (open-loop poles of the plant at the equilibrium are the
eigenvalue pair, the principal-eigenfunction loop is stable and more damped); for a history law the stable/unstable
verdicts at ten times agree with the frozen sampled loop of `tracking_prediction`. `dynsyslab_controller_loops_tests`: the PID
poles are the roots of the characteristic polynomial, and LQR keeps `|1 + L| >= 1` (Kalman 1964, *J. Basic Eng.* 86:51-60).

**Along a moving target** the report also holds `moving_loop` {`rate`, `stable`, `periodic`, `start`, `span`, `multipliers`, `steps`}: the rate at
which small errors grow or decay along the target, from the loop linearised about it (`MovingLoop.hpp`). Where the target repeats it is
the leading Floquet exponent over one period, after any smooth onset, and it decides. Otherwise it is the mean rate of
$\lVert\Phi\rVert$ over `times`, which depends on the units of the states. The frozen loops decide neither way: a loop can be unstable at
some times and decay, or stable at all times and grow. When it cannot be computed, `reason` says why.

## `controller_floquet`: stability of the time-varying loop

`controller_loops` freezes the loop at single times. Where the target is periodic the linearization along it is a periodic
linear system, and its stability is that of the **monodromy matrix**, the product of the one-sample matrices over one period
(Floquet 1883; Hartman 1964, *Ordinary Differential Equations*, ch. IV; sampled data: Åström & Wittenmark 1997, ch. 7).
`{"name": "controller_floquet", "settings": {"period": P, "controller": ..., "solver": ..., "start": 0}}` reads the same run as
`controller_loops` and divides the period into `P / T` samples for a sampled law (`T` the control clock, the history transform's sample interval
for a window law; `samples_per_period` overrides).

| Law | One-sample matrix |
|---|---|
| continuous law | Runge-Kutta steps of the closed loop's own matrix, as short as the loop needs |
| sampled state law | `Φ_k + Γ_k (du/dx)_k`, the zero-order hold of the plant linearised at `(x_d(t_k), u_d(t_k))` |
| causal-history law | the frozen sampled loop of `tracking_prediction` on `[x_k, y_{k-1} … y_{k-L+1}]` |

The archive's `controller_floquet` block holds the multipliers, the exponents `ln μ / P`, the spectral radius, `stable`
(radius < 1), the Frobenius norm of the monodromy and its peak over the period (`partial_product_norm` is stored against time).
Like the other steps it describes the linearization on the target, not large excursions, and a period that is not a multiple of
the clock is rounded into equal samples. Test: at the equilibrium (a target of vanishing amplitude) the leading exponent equals
the least damped closed-loop pole of `controller_loops` with the continuous clock, to within the 0.002 clock's effect.

## Balanced-truncation sidecars for estimation and control

`designReducedLQE` / `designReducedKoopmanLQE` balance `(A, G, C)`, where `G` is
the process-noise input (identity unless a control map is named). They design
the LQE on the reduced model and lift the gain back as `L_full = L · L_r`. They
also report `eig(A − L_full C)` of the full model.

`designReducedLQR` / `designReducedKoopmanLQR` balance `(A, B, C_w)` with
performance output `C_w` (identity unless measurements are named). They design
the LQR on the reduced model with `Q_r = Lᵀ Q L` and lift the gain back as
`K_full = K_r P`. The acceptance check is `eig(A − B K_full)` on the full model.

The established full-order KLQE and KLQR are unchanged unless a stage asks
for a reduction.

### Stage option `balanced_truncation`

The KLQE stages (solve-job `estimator`, output feedback, offline `klqe`) and the
KLQR controller (`controller.settings`) accept one option:

| Value | Meaning |
|---|---|
| absent, `null`, `false` | full-order design (default) |
| `true` | numerically minimal order |
| integer `r` | reduced order `r`, counting retained unstable/marginal modes |
| `{"order", "error_tolerance", "method", "stability_margin"}` | as in `linear_systems`; `method` is `truncation` or `residualization` |

- **KLQE:** `reduceKoopmanLQEDesign` balances `(A, I, C_y)`, designs the LQE on
  the reduced model with `P W Pᵀ`, and writes the lifted gain, the full-KROM
  observer poles and the covariance `L P_r Lᵀ` into the design. The observer
  still runs at full order on the full lifted state, so archives keep their
  shapes. Metadata gains `balanced_truncation` (offline) or
  `estimator_balanced_truncation` (online), with the Hankel singular values and
  bounds. A lifted observer that is not asymptotically stable is rejected.
- **KLQR:** `KoopmanLQRController::setBalancedReduction` makes every gain solve
  balance `(A, B, I)`, solve on the reduced model with `Lᵀ Q L`, and apply
  `K_r P`. State-dependent `B_ψ` re-solves this whenever the input map changes,
  as the full KLQR does. A lifted closed loop that is not asymptotically stable
  throws. Archives gain `klqr_reduced_order`, `klqr_reduction_error_bound`,
  `klqr_gain` and `klqr_closed_loop_poles`, and evidence gains
  `controller_balanced_truncation`. KMPC rejects the option.

## `linear_systems` workflow method

Source: a K-ROM archive, or any archive with arrays `A` (and optionally `B`, `C`, `D`).

| Setting | Meaning |
|---|---|
| `measurements` / `measurement` | K-ROM reconstruction names stacked as `C` |
| `control_map` | K-ROM control map for `B` (constant maps directly; state-dependent maps need `operating_state` or `operating_lifted`) |
| `balancing_input` | `control_map` (default with a map), `process_noise` (`B = I`, estimation view), `none` |
| `selected_modes` | K-ROM mode subset (indices into the archived ordering) |
| `time_domain`, `sample_time` | `continuous` (default) or `discrete` (stored discrete input map, else ZOH) |
| `reduction_order`, `reduction_error_tolerance`, `reduction_method` | balanced reduction (`truncation` or `residualization`) |
| `stability_margin` | stable/unstable split margin (default `1e-8`) |
| `structure_tolerance` | Krylov staircase relative tolerance (default `1e-10`) |
| `frequency_points` | logarithmic grid size (default 400) |
| `lqr_state_weight`, `lqr_input_weight` | scalar Q, R; adds full and reduced (lifted) LQR |
| `lqe_process_weight`, `lqe_measurement_weight` | scalar W, V; adds full and reduced (lifted) LQE |
| both LQR and LQE weights | adds the coordinated output-feedback (LQG) design: LQE feeding LQR |
| `ltr_weights` | list of `q²`: loop-transfer-recovery LQG designs with `W + q² B Bᵀ`, one input loop each |
| `loop_frequency_points` | loop-robustness grid size (default 2000) |
| `readouts` | K-ROM reconstructions (e.g. `["state"]`) to analyze through the measurement: full observability gramian SVD and directions, each direction's readout signature, the fraction of each readout in the unobservable subspace, and with LQE weights the Kalman-predicted readout standard deviations and the covariance anisotropy inside the observable subspace |

The output schema is `dynsyslab.linear-systems/v1` (method `linear-systems`).
Arrays: `system_{A,B,C,D,poles}`, `modal_damping` (Re, Im, ωn, ζ),
`hankel_singular_values`, `hankel_error_bound[r] = 2 Σ_{i≥r} σ_i`,
`reduced_{A,B,C,D,poles}`, `reduction_projection`, `reduction_lift`,
`{controllability,observability}_gramian[_eigenvalues]` (stable part),
`frequencies`, `{full,reduced}_singular_values`, `{full,reduced}_phase` (SISO),
`transmission_zeros`, and optional `lqr_*`, `reduced_lqr_lifted_*`, `lqe_*`,
`reduced_lqe_lifted_*`, and with both weights `lqg_closed_loop_poles`,
`lqg_compensator_{A,B,C}`, `reduced_lqg_compensator_{A,B,C}` (designed on the
reduced model) and `reduced_lqg_full_closed_loop_poles` (that compensator closed
around the full model). Complex arrays are stored as `(count, 2)` real/imaginary.
Metadata records the structure report (with PBH verdicts and margins), the
reduction summary, the actual `reduction_error_hinf`, and the norms.

Classical frequency domain (always, when the model has inputs and outputs):
`transfer_function_poles`, `transfer_function_denominator`,
`transfer_function_zeros__y{i}_u{j}`, `transfer_function_numerator__y{i}_u{j}`, and
`bode_frequencies`, `bode_magnitude_db`, `bode_phase_deg` (frequency × channel);
metadata `transfer_functions` (gain, relative degree, cancellations per channel) and
`bode_channels`. Loop robustness (single input; LQR and/or LQE weights): for each
loop `lqr_input`, `kalman_output` (single output), `lqg_input`, `lqg_output`
(single output) and `ltr_{k}_input`, arrays `loop__<name>__frequencies`,
`loop__<name>__response` (complex) and `loop__<name>__return_difference`
(`|1 + L|`); metadata `loop_names` and `loop_robustness.<name>` with every margin
(null = infinite). The loops use the same split realization and scalar weights as
the runtime KLQR (`Q`, `R`) and KLQE (`W`, `V`) designs. Stable-part
norms are added when unstable modes make the full norms infinite.

### `empirical_observability` workflow method

Source: a solution archive of an ODE system. Settings: `observable` (default
`far_field_acoustic_echo`), `start`, `stop`, `points` (sample times spread over the window
on the output grid), `horizon`, `samples`, `substeps`, `relative_perturbation` (times the
state scale; default 1e-5), `state_scale` (default: orbit RMS over the window),
`noise_intensity` (default 1e-4). The run's applied input is replayed: the controller-clock
`applied_input` when present, otherwise `control_values`. Schema
`dynsyslab.empirical-observability/v1`; arrays `sample_times`, `sample_states`, `gramians`,
`eigenvalues`, `eigenvectors`, `condition_number`, `scaled_eigenvalues`,
`scaled_eigenvectors`, `scaled_condition_number`, `estimation_bound_std`,
`relative_estimation_bound`, `output_jacobian`, `valid`, `state_scale`; metadata medians,
the weakest scaled direction and invalid points. Plot with
`DynSysLabViewerCli time-series --time-key sample_times`.

## Numerical cautions

- **Conjugate pairs.** A pair whose second function is a constant times the
  conjugate of its first is one 2 x 2 real block (`KoopmanModel::splitModes`).
  A complex mode whose partner is missing, or is another function, keeps a block
  of its own. Scalar weights are per stored eigenfunction (`KoopmanSplit.hpp`).
- **Near-repeated eigenvalues.** The Krylov staircase decides rank against an
  absolute tolerance. When eigenvalues nearly repeat (H-DMD conjugate copies
  that agree only to rounding), it can count numerically distinct but practically
  unobservable directions. The PBH margins (`pbh.min_observability_margin`) and
  the Hankel singular values are the more reliable evidence. `pbh_agrees: false`
  flags the case.
- **Infinite gramians and H2/H∞** need asymptotic stability. Marginal and growing
  Koopman modes are excluded from balancing and kept exactly.
- **H∞** returns infinity for unstable models. It is an L∞ norm only for stable ones.

## Data roles

The toolkit analyzes a model; it reads no trajectories (`trainingDataRole` is
`any`). Report each analyzed model with the categories in
[CONTROL_DATA_ROLES.md](CONTROL_DATA_ROLES.md), because those are inherited from
the K-ROM's eigenvalues, eigenfunctions and `B_ψ`.

## Tests

- `dynsyslab_linear_systems_tests`: analytic Lyapunov/Stein solutions,
  finite/empirical gramian convergence, first-order HSV `|bc|/(2a)`, diagonal
  balanced gramians, both balanced error bounds, residualization DC gain,
  unstable-mode retention, ERA/OKID recovery, balanced POD, Kalman dimensions,
  minimal realization transfer equality, PBH agreement, split-doubled pairs,
  Ackermann/observer/KNV placement, DARE golden ratio, CARE, discrete Kalman
  filter, LQG separation, H2/H∞ closed forms (first order and resonant peak
  `1/(2ζ√(1−ζ²))`), discrete H∞, zeros of `(s+2)/((s+1)(s+3))`, damping, phase
  margin of `1/(s(s+1))` (51.83°), gain margin of `2/(s+1)³` (4), Tustin
  warping and round trip, ZOH.
- `dynsyslab_reduced_order_tests`: K-ROM realization entries and DC gain, sampled
  transition, refusal of state-dependent maps without an operating point, and
  lifted reduced KLQR/KLQE, `reduceKoopmanLQEDesign`, the KLQR controller with
  `setBalancedReduction`, and full-order balancing reproducing the KLQE/KLQR gains.
- `dynsyslab_linear_systems_postprocess_tests`: workflow archive contents, the
  unstable part retained, the actual error inside the bounds, the LQG
  output-feedback arrays, and the `balanced_truncation` parser.
- `dynsyslab_pipeline_boundary_tests`: offline `klqe` with `balanced_truncation`
  records the reduction and still estimates the full lifted state.
- `dynsyslab_loop_robustness_tests`: LQR and Kalman `α = 1` (reaching it at
  roll-off, also for a high-gain loop), loop algebra `−C_K G` at input and output,
  Doyle's counterexample (LQR keeps `α ≥ 1`, LQG drops below 0.1), LTR converging to
  the LQR loop on a minimum-phase plant, both gain margins and the sensitivity
  peaks of `2/(s+1)³`, transfer function of `(s+2)/((s+1)(s+3))`, a reported
  cancellation, Bode magnitude and unwrapped phase.
- `dynsyslab_loop_robustness_tests` also covers given controllers: delay margins of `2/(s+1)` and `2/(s-1)`,
  Nyquist counts either side of them (input delay and delay tap), gang-of-four closed forms, the root-locus
  limit `k = 8` of `1/(s+1)^3`, and agreement with the state-feedback and LQG loops.
- `dynsyslab_empirical_observability_tests`: the empirical gramian of a linear Duffing
  plant equals the finite-horizon gramian, descending positive eigenvalues, the output
  Jacobian, both Cramér–Rao bounds, scaling `S W S`, a nonlinear case.
- `dynsyslab_empirical_observability_postprocess_tests`: a forced solve analyzed by the
  workflow method (input replayed, exact gramian at every point, window checks).
- `dynsyslab_linear_systems_payload_tests`: all Viewer views, including the
  output-feedback pole figure, plant Bode, Nyquist (input and output loops,
  clipping, palette), loop Bode and sensitivity.

## Demonstration

See `examples/native/case-studies/rpe-echo-linear-systems-20261115/README.md`.
