# A KLQR gain for a target that moves

`"moving_target": true` in the settings of `klqr` (**Gain for the moving target** on the Solver's Control page) solves the gain along
the target instead of at each state. Code: `core/MovingRiccati.hpp`, `native/src/KoopmanMovingGain.cpp`.

```json
{"kind": "klqr", "settings": {"krom": "a.krom.npz", "Q": 100, "R": 1, "control_representation": "exact",
                              "feedforward": true, "twist": true, "moving_target": true},
 "target": {"kind": "waveform", "offset": [1, 0], "amplitudes": [0.3], "angular_frequencies": [8], "phases_rad": [0]}}
```

## The law

In the lifted coordinates the K-ROM is $\dot z=G(x)z+B(x)u$. To first order the error $e=z(x)-z(x_d)$ obeys, about the target,

$$
\dot e=A(t)e+B_d(t)\thinspace u,\qquad A=G_d+D\thinspace J^{+},\qquad D=\partial_x\big[(G-G_d)\thinspace z_d+B\thinspace u_d\big]_{x_d},\qquad J=\partial_xz\big|_{x_d}.
$$

$u_d$ is the law's own input on the target: the feedforward, or zero without it. The gain solves the Riccati equation with its time
derivative (Kalman 1960, Bol. Soc. Mat. Mexicana 5:102-119),

$$
-\dot P=A^{\mathsf T}P+PA-PB_dR_d^{-1}B_d^{\mathsf T}P+Q,\qquad u=u_d-R(x)^{-1}B(x)^{\mathsf T}P(t)\thinspace\big(z-z_d\big).
$$

- **Why.** Plain KLQR solves this equation without $\dot P$ at each state, as if the target stood still there. For targets that move about as fast as the
  mode oscillates, that can make errors grow although every frozen loop is stable.
- **What is guaranteed.** If $p_1I\le P\le p_2I$ and $Q\ge qI$, the linearised loop decays at least at the rate $q/(2p_2){}$, at any speed of the
  target. Proof: research/moving-target-stability-2026-12-14/REPORT.md, section 7, checked in Lean (`riccati_moving`). It concerns small
  errors, a K-ROM that is exact and a continuous clock.
- **The input map is taken at the state**, not on the target, as in plain KLQR. Turning $P$ along with $B(x)$ as well was tried and recovers fewer
  starts.

## How $P$ is found

$P$ is integrated backwards, so the target must be known ahead of time. Each stretch starts beyond its end from two different end
values, and the distance is doubled until both give the same $P$ to $10^{-5}$. A target that repeats (`targetRepetition`: a fixed point, or sines with
a common period of up to twelve turns of the slowest) is solved for one period. All trajectories of a run share the schedule.

It stops with the reason when no such gain exists:
- the eigenfunctions **fold** on the target, so that $z$ is not a coordinate there;
- the input **does not reach** the errors over any stretch of time. An undamped mode whose input direction turns at exactly the mode's frequency is
  the simplest example.

It applies to state feedback with a target in the states. It is refused with integral action, a PID correction, `balanced_truncation`, a
`bilinear_certificate`, measured or history coordinates, and for other laws.

## When to use it

Rayleigh–Plesset bubble, exact pair with frequency 9.5, loop rate 24, exact feedforward, target radius $1+0.3\sin\Omega t$. The rates are
those of small errors along the moving target. "Recovered" counts 63 starts with errors up to 0.2 in radius and 1.5 in velocity.

| | $\Omega$ | rate, plain gain | rate, moving gain | recovered, plain | recovered, moving |
|---|---|---|---|---|---|
| $\psi$ | 2 | −11.4 | −15.7 | 63 | 60 |
| | 5 | −3.2 | −13.7 | 63 | 63 |
| | 8 | −1.4 | −5.5 | 16 | 53 |
| | 12 | −0.8 | −6.9 | 16 | 26 |
| twist removed | 2 | −8.3 | −10.1 | 63 | 63 |
| | 5 | −7.6 | −8.6 | 63 | 63 |
| | 8 | −7.6 | −8.0 | 63 | 63 |
| | 12 | −5.0 | −6.4 | 63 | 63 |
| both | 20 | −4.6, −7.6 | refused: folds | | |

- **Remove the twist first.** It does more for large errors than the moving gain does.
- **Use the moving gain when the twist cannot be removed** and the target moves about as fast as the mode.
- **Watch the input.** For plain $\psi$ the recovered runs at $\Omega=8$ needed a median peak input of 75, against 2 for the few that plain KLQR recovered.
- **A faster rate is not a larger region.** The region that `tracking_prediction` certifies (`nu_start_allowed`) is smaller with the moving gain: 0.0005
  against 0.0019 at $\Omega=2$.

It is off unless asked for.

## The rate along the moving target

`controller_loops` reports it as `moving_loop`, and the Stability tab shows it first, before the margins of the loops frozen in time. It is
computed for every law, with or without this option ([LINEAR_SYSTEMS_TOOLKIT.md](LINEAR_SYSTEMS_TOOLKIT.md)).

Tests: `dynsyslab_moving_riccati_tests` (a turning input direction, where $P(t)$ is known exactly and plain KLQR grows exactly between
the mode's and the loop's frequency), `dynsyslab_controller_loops_tests`, `dynsyslab_principal_postprocess_tests`.
