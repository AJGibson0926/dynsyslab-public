# Integral action and PID in the controls framework

Two general components remove steady offsets that a model-based state feedback leaves when
its model is imperfect (an unmodelled input, a biased map, a readout error).

## Components (core)

| Component | Header | What it does |
|---|---|---|
| `PIDCompensator` | `core/PIDCompensator.hpp` | PID on any error vector (p channels → m outputs), sampled at monotonic times: u = Kp e + Ki ∫e + Kd ė. Options: first-order derivative filter, per-channel integrator limit, output limits, conditional-integration anti-windup. |
| `PIDController` | `core/ClassicalControl.hpp` | State-feedback PID (the `pid` controller kind) on e = x_target − x, built on `PIDCompensator`. |
| `solveContinuousLQI` | `core/LQR.hpp` | LQR with integral action: augments the state with q, q′ = C_i x − y_ref, penalty blkdiag(Q, Q_i). Control u = −K_x(x − x_ref) − K_q q. |
| `KoopmanLQRController::setIntegralAction` | `core/LQR.hpp` | LQI on a lifted output y = y₀ + C z (a KROM readout). The gain is designed on the augmented KROM. |
| `KoopmanLQRController::setPIDCorrection` | `core/LQR.hpp` | Adds PID(y_target − y(z)) to the KLQR input. |

Integral states make a controller stateful: it needs a sampled, monotonic clock and one
instance per trajectory. The factory enforces both.

## Settings

`pid` controller kind (state feedback):

| Key | Meaning |
|---|---|
| `Kp`, `Ki`, `Kd` | 1 × state gains (existing) |
| `derivative_filter_time` | τ of the derivative filter (0 = raw backward difference) |
| `integrator_limit` | |∫e| ≤ limit, scalar or per state |
| `control_limit` | the actuator cap; with it, PID output limits and anti-windup follow the cap |
| `conditional_integration` | anti-windup on/off when a cap is set (default true) |

`kpid` controller kind (PID on a K-ROM): the lifted error read along the input, σ = B_ψ(x)⁺ (z_ref − z), one number per
input, drives u = Kp σ + Ki ∫σ + Kd σ̇ (plus `feedforward` when asked). Along the K-ROM σ̇ = −u + …, so Kp is the rate at
which the error decays, per model time unit. It takes `krom`, `control_representation`, `Kp`, `Ki`, `Kd`,
`derivative_filter_time`, `integrator_limit`, `feedforward`, `twist` and `control_limit`, refuses `Q`, `R`, `loop_rate`,
`integral_action` and `pid_correction`, and runs on a sampled clock. PID terms: Åström & Hägglund, *Advanced PID Control*,
2006, ch. 3.

KLQR adapters (`controller.settings`, both full-state and KLQE-estimated feedback):

```json
"integral_action": {"reconstruction": "state", "components": [0], "penalty": 100,
                    "integrator_limit": [1.0], "target_components": [0]},
"pid_correction":  {"reconstruction": "state", "components": [0], "Kp": 0, "Ki": 2, "Kd": 0,
                    "derivative_filter_time": 0.05, "integrator_limit": [1.0],
                    "output_limits": 0.5, "conditional_integration": true}
```

The controlled output is rows `components` of the named KROM reconstruction (with its
intercept), applied to the lifted state the KLQR acts on: ψ(x) under full-state feedback, the
KLQE estimate ẑ under estimated feedback (then y is the estimated output, e.g. r̂, and the
loop still uses only the estimator's measurement online). It is compared with components
`target_components` of the dynamical-state target. Integral action cannot be combined with
`balanced_truncation`. Archives record the settings in `klqr_augmentations`.

## Tests

`dynsyslab_classical_control_tests`: integrator limit, derivative filter, conditional
integration and recovery, LQI removing a constant-disturbance offset that LQR keeps.
`dynsyslab_koopman_control_tests`: KLQR integral action and PID correction remove an
unmodelled input offset on a scalar KROM.

## Feedforward and twist (`klqr` with state feedback)

| Key | Meaning |
|---|---|
| `feedforward: true` | adds u_d = argmin over u of the size of B_psi(x_d) u - (grad psi . x_d' - Lambda psi(x_d)), the input that keeps the K-ROM on a moving state target (x_d' by central difference). LQR alone needs a tracking error to produce any input on such a target. Exact when the K-ROM is exact and the target is reachable; otherwise its error is the K-ROM's own. It is inverse dynamics in the lifted coordinates, so with a fitted input map (`control_regression`) it uses data only. The target may then also be given in the K-ROM's measured or history coordinates (`space: "observable"`); the exact map, a function of the state, is refused there, and so is an `input_memory` map. |
| `twist: true` or `{"real": ..., "imag": ...}` | for one conjugate pair with the exact map: feedback on z = psi/c instead of psi, c(x) the twist (how the phase and size of psi wind with amplitude; [EIGENFUNCTION_OBJECTS.md](EIGENFUNCTION_OBJECTS.md#principal-eigenfunctions)). Exactly z' = (lambda - (grad c . f)/c) z + (grad z . g) u, so the gain is solved with that state-dependent rate (a state-dependent Riccati equation: Cloutier 1997, Proc. ACC, 932-936; Cimen 2012, Annu. Rev. Control 36:32-47) and the error is z - z(target). It uses the system's equations f and g. `true` reads c from a `principal_eigenfunctions` K-ROM; expressions give c of the mode of positive frequency in the state names. |
| `moving_target: true` | `klqr` only: the gain is solved along the moving target, the Riccati equation's time derivative included, so that the linearised loop has no speed limit ([MOVING_TARGET_GAIN.md](MOVING_TARGET_GAIN.md)). |
| `loop_rate: w` or `[low, high]` | R is scaled at each state so that the loop rate sqrt(tr R^-1 B'Q B) is w, or stays in [low, high] (R^-1 grows where \|B\| is small). R then sets only the inputs' relative cost. `[0, 0.5 / T]` keeps a clock T out of trouble ([TRACKING_PREDICTION.md](TRACKING_PREDICTION.md)). B = 0 with a positive low end is refused at that state. Where \|B\| is small the feedback input is large: it divides by \|B\|. |

With a strong twist a small state error is a large phase error of psi, and the radius feedback of plain KLQR on psi
changes sign along an orbit; on z it does not.
