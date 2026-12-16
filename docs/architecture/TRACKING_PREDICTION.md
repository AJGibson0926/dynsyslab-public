# Predicting a tracking run before it is made

`tracking_prediction` (`core/TrackingPrediction.hpp`, `workflow/native/src/TrackingPredictionPostprocess.cpp`) says what a
controller will do along a target from the K-ROM, the weights, the target and the plant's equations. It accepts any controller whose
input depends on the state and the time only: `klqr`, `kmpc`, `lqr`, `sdre`, with feedforward, twist and cap, and KLQR on causal-history (echo) coordinates (statement 12). Integral action, PID
and estimators are refused.

```json
{"name": "tracking_prediction", "settings": {
   "controller": {"kind": "klqr", "settings": {"krom": "a.krom.npz", "Q": 50, "R": 1, "control_representation": "exact"},
                  "target": {"kind": "waveform", "offset": [1, 0], "amplitudes": [0.2], "angular_frequencies": [0.7], "phases_rad": [0]}},
   "kroms": ["a.krom.npz", "b.krom.npz"], "initial_state": [1, 0], "time": {"start": 0, "stop": 30, "step": 0.005},
   "settle": 10, "output": 0, "tolerance": 5}}
```

`kroms` compares candidates in one controller. `solver` takes a solve's `control_evaluation` and `control_sample_time`; a sampled clock
is included in the first order and in the run, and has no bound or tube. `path: false` skips the run, `tube: false` the tube, `bound: false`
the bound of statement 6.
`initial_radius` (in `state_scale`, default the target's rms deviations) and `disturbance` (a bound on an unknown input added to the
law's) widen the bound and the tube. Errors are the rms of the state `output` after `settle`, in percent of the target's standard deviation (absolute
for a constant target). `verdict`: `certified` (the bound or the tube keeps the error below `tolerance` and the linear error decays), `predicted` (the
computed run does), `predicted, not attracting`, `predicted to first order` (without a run), `fails`, `undefined`.

## The statements behind it

Plant $\dot x=f(x)+g(x)u$, target $x_d(t)$, $e=x-x_d$, law $u(t,x){}$.

1. **First order.** Let $k=-\partial u/\partial x$ and $d=f(x_d)+g\thinspace u(t,x_d)-\dot x_d$ on the target. Then
   $\dot e=A e+d+O(|e|^2)$ with $A=\partial_x(f+gu)|_{u\space\mathrm{held}}-g k$. Everything the eigenpairs, $Q$ and $R$ do to first order
   is in $k$ and in the law's input on the target. For a reachable target $d=g\thinspace\Delta u$: the law's input minus the one that keeps
   $x_d$. Without feedforward $\Delta u=-u_d$, whatever the eigenpair.
2. **One conjugate pair, scalar $Q$ and $R$, exact $B$.** With $b=\nabla\psi\cdot g$, $\rho=2Q|b|^2/R$ (half that when the K-ROM holds
   one member of the pair), $\lambda=\sigma+i\omega$, $\omega>0$, $a_0=|\lambda|\sqrt{|\lambda|^2+\rho}$,
   $a_1=\sqrt{\rho+2a_0+2(\sigma^2-\omega^2)}$:
   $u=u_{\rm ff}-\mathrm{Re}[(p-im)(\psi-\psi_d)/b]$, $p=a_1+2\sigma$, $m=(a_0-|\lambda|^2+\sigma p)/\omega$. The design's closed loop
   is $s^2+a_1 s+a_0$ (symmetric root locus; Kalman 1964, J. Basic Eng. 86:51-60; Anderson & Moore 1990). So
   $k=\mathrm{Re}[(p-im)\nabla\psi/b]$ on the target. For $\dot r=v$, $\dot v=a(r,v)+g\thinspace u$ and $\chi=\psi_r/\psi_v$: $g k_v=p$ exactly and
   $g k_r=p\thinspace\mathrm{Re}\chi+m\thinspace\mathrm{Im}\chi$. The pair enters the feedback only through $|b|$, $\chi$ and $\lambda$.
3. **Feedforward.** $\Delta u=\mathrm{Re}[(\nabla\psi\cdot f-\lambda\psi)/b]$ at $x_d$: the equation's residual, in input units, in
   phase with $b$.
4. **Rates.** $D=\mathrm{tr}(g k)$ is the fast rate; $w=K/D$ the slow rate, $K$ and $D$ the stiffness and damping of
   $\ddot e+D\dot e+Ke=d$ (the plant's own included). At high gain $D\to\sqrt\rho$ and

   $$w\to\mathrm{Re}\chi+\frac{|\lambda|+\sigma}{\omega}\,\mathrm{Im}\chi.$$

5. **Sufficient condition by hand.** With $\sigma=\dot e+we$: $\dot e=-we+\sigma$, $\dot\sigma=-(D-w)\sigma+(\dot w-w^2)e+d$ exactly. If
   $w\ge w_0>0$, $D-w\ge\Delta>0$ and $|\dot w-w^2|\le c<w_0\Delta$, then $\limsup|e|\le\sup|d|/(w_0\Delta-c)$ for the linear equation
   (comparison with a Metzler system; Khalil 2002, Nonlinear Systems, ch. 9). When the target is slow, $e\approx d/K$.
6. **Bound on the first order.** Let $e_1$ solve 1 without the remainder and $N(t,e){}$ be the remainder. Variation of constants gives
   $e-e_1=\Phi(t,0)(e-e_1)(0)+\int\Phi(t,s)N(s,e)\thinspace ds$. Let $M(s,r){}$ be the largest $|N(s,e_1+y)|$ over $|y|\le r$ and

   $$\delta=|\Phi(t,0)|\,r_0+\int|\Phi(t,s)|\,M(s,\delta)\,ds,$$

   componentwise. While $\delta$ is finite the run exists and $|e-e_1|\le\delta$, because
   $M$ grows with $r$ (Volterra comparison; Gripenberg, Londen & Staffans 1990, ch. 9). A bounded unknown input adds $|g|\thinspace\bar w$ to $M$. No
   run is computed. The output is `first_order_bound` and the array `first_order_offset`.
   By hand: with 5, $G=1/(w_0\Delta-c)$, $\Vert e\Vert=\max(|e|,|\dot e|/(w_0+w_{\max}))$, a run that starts on the target and $|N|\le L\Vert e\Vert^2$ up to
   $2G\sup|d|$: if $4G^2L\sup|d|<1$, then $\Vert e\Vert\le 2G\sup|d|$ for all time. (While it holds, $\Vert e\Vert\le G(\sup|d|+4LG^2\sup|d|^2)<2G\sup|d|$.)
7. **Clock.** For a double integrator under a held PD input with constant $D$ and $K=wD$, stability is $DT<2$ and $0<wT<2$ (Jury 1964, Theory and
   Application of the z-Transform Method). Along a target $D(t)T<2$ is the frozen form: a guide, since a short excess need not be fatal. With a
   constant `loop_rate` and frozen $B$ the sampled loop of one pair depends on $\lambda$, the rate and $T$ only. On a periodic target whose period is a
   multiple of $T$ the product of the one-step matrices decides local stability (Floquet).
8. **Attraction.** If the linear equation decays uniformly and $d=0$, small enough errors decay (Khalil 2002, thm 4.13). `growth_exponent` is the mean
   rate over the window; on a periodic target a window of whole periods gives its Floquet exponent.
9. **Tube.** With $V=(x-x_p)^\top W^{-1}(x-x_p)$ about the run $x_p$ and $\dot W=AW+WA^\top+N_W$, let $\rho(t)$ solve
   $\dot\rho=\max_{\sqrt V=\rho}\frac{d}{dt}\sqrt V$, including the worst unknown input. Every run that starts in the tube stays in it,
   for the time computed (comparison principle). On a periodic target a tube no wider after a period holds for all time.

6 and 9 are theorems; what is computed is a numerical certificate, not an interval-arithmetic proof: the largest values are searched over
sampled points of the box or boundary (`directions` and refined peaks for the tube), time is stepped, and derivatives are differences.

10. **Scale.** With a constant `loop_rate` and scalar $Q$, $R$, the law of one pair is unchanged by $\psi\to c\thinspace\psi$ for any complex $c\ne0$.
11. **A fitted input map.** With $b$ fitted rather than exact, statement 2 holds with $\beta=(\nabla\psi\cdot g)/b$:
    $g k_v=\mathrm{Re}[(p-im)\beta]$ and $g k_r=\mathrm{Re}[(p-im)\beta\chi]$. $\beta=1$ for the exact map. $|\beta|\ll1$ makes the loop
    weaker than $\sqrt\rho$ says, and an angle large enough to make $\mathrm{Re}[(p-im)\beta]<0$ makes the damping negative.
12. **Causal-history coordinates.** A law of $\xi=U^\top[y_{k-L+1}\dots y_k]/\sigma$, the frozen projection of a measured window, is
    analysed in two parts (`workflow/native/src/HistoryTrackingPrediction.hpp`):
    - **Equivalent law.** It is $u(t,x)=\mathrm{law}(\xi_{\rm ref}(t)+\xi(x)-\xi(x_d))$, with $\xi(x)$ the window the unforced plant
      leaves behind $x$. On the target it is the deployed law's input, and statements 1–5 apply to it. Its $D$ is the damping
      the law adds, and $\beta$ is reported along the target (`input_map_fidelity_*`). For a history map, $\arg\beta$ is the input
      memory's rotation of $b$.
    - **Frozen sampled loop.** The equivalent law leaves the window's delay out. At each sampled target time
      (`history_loop_stride`), the plant is linearised at $x_d$ and held over the clock, and the loop is closed through the law's
      weight on every window sample, with state $[x_k, y_{k-1}\dots y_{k-L+1}]$. A spectral radius above 1 means that loop is unstable
      there (`history_loop_radius`, `history_loop_verdict`). The verdict needs it stable.
    - **As a rule,** this generalises $DT<2$ (a held input lags by $T/2$) to $D\thinspace(T/2+\ell)\lesssim 1$, with $\ell$ the window's lag
      (`memory_lag_centroid` of an `input_memory` map). Damping through a delay is what goes unstable; stiffness is not.
    - **The run** is the deployed law with its measured window. There is no tube and no bound, because they would leave the delay out.
      The input-memory law is not analysed yet.

    Checked on the RPE (research/rpe-klqr-fair-gain-2026-12-03):
    - The frozen radius reproduces where each K-ROM's runs lose stability.
    - At r = 1 it matches an independent 51-state calculation.
    - On a linear oscillator it matches the brute-force sampled loop to 1e-5 (`bilinear_certificate_tests`).

13. **A tracking theorem for one exact eigenpair** (`core/OnePairCertificate.hpp`). The full, self-contained proof is in
    research/klqr-one-pair-certificate-2026-12-03/REPORT.md.

    **Setting.**
    - $\psi$ is an eigenfunction of the unforced plant: $\nabla\psi\cdot f=\lambda\psi$, with $\lambda=\sigma+i\omega$ and
      $\omega>0$.
    - $b(x)=\nabla\psi\cdot g$ is its exact input map.
    - On the target, $\psi_d$ and $b_d$ are $\psi$ and $b$ at $x_d(t)$.
    - The law is KLQR on this pair:

    $$
    u=u_{\rm ff}-\mathrm{Re}\left[(p-im)\thinspace \frac{\psi-\psi_d}{b(x)}\right].
    $$

    The gains come from the LQR design of statement 2:

    $$
    a_0=|\lambda|\sqrt{|\lambda|^2+\rho},\qquad a_1=\sqrt{\rho+2a_0+2(\sigma^2-\omega^2)},\qquad p=a_1+2\sigma,\qquad m=\frac{a_0-|\lambda|^2+\sigma p}{\omega}.
    $$

    - The loop rate is $w=\sqrt\rho$, where $\rho=2Q|b|^2/R$. A fixed `loop_rate` holds $\rho=w^2$ at every state.
    - The feedforward $u_{\rm ff}$ is zero, or the input that makes the K-ROM follow the target.

    **Exact error equation.** Measure the error in the target's input direction, and compare input directions:

    $$
    \nu=\frac{\psi-\psi_d}{b_d},\qquad \beta=\frac{b(x)}{b_d}.
    $$

    Along every closed-loop trajectory, with no approximation,

    $$
    \dot\nu=A_0\nu-\frac{\dot b_d}{b_d}\thinspace \nu-\Delta+\eta,\qquad A_0\nu=\lambda\nu-\mathrm{Re}\big[(p-im)\thinspace \nu\big],
    $$

    $$
    \Delta=\beta\thinspace \mathrm{Re}\left[\frac{(p-im)\thinspace \nu}{\beta}\right]-\mathrm{Re}\big[(p-im)\thinspace \nu\big],\qquad |\Delta|=|\sin\arg\beta|\medspace |p-im|\medspace |\nu| .
    $$

    - $A_0$, read as a real 2×2 matrix, is the design loop. Its trace is $-a_1$ and its determinant $a_0$, so it is stable for
      every $Q,R>0$.
    - Only the phase of $\beta$ enters $\Delta$, because the law divides by $b(x)$.
    - $\eta$ is everything else. For an exact eigenfunction and a reachable target, $\eta$ is $\beta u_{\rm ff}$ minus $u_d$.
      - With exact feedforward, $\eta=(\beta-1)\thinspace u_d$, which is zero on the target and grows away from it.
      - Without feedforward, $\eta=-u_d$ on the target.

    **Theorem.** Assume $f$, $g$ continuously differentiable, $\psi$ twice continuously differentiable, and a continuously
    differentiable target. The tube is a family of sets $C(t)$ where $|\nu|\le r$, such that:
    - they lie in one compact set of the trusted domain on which $b\ne0$;
    - the set of pairs $\left(t,x\right)$ with $x$ in $C(t)$ is closed;
    - a solution in the tube with $|\nu|<r$ stays in it a little longer.

    Let the turning rate, the forcing and the loop's gains be

    $$
    \delta=\sup_t\left(\left|\frac{\dot b_d}{b_d}\right|+|p-im|\sup_{C(t)}|\sin\arg\beta|\right),\qquad \bar\eta=\sup_{t,\medspace C(t)}|\eta|,
    $$

    $$
    G=\int_0^\infty\big\lVert e^{A_0s}\big\rVert\thinspace ds,\qquad K_0=\sup_s\big\lVert e^{A_0s}\big\rVert .
    $$

    If $G\delta<1$, $x(0)$ lies in $C(0)$, and

    $$
    N=\frac{K_0|\nu(0)|+G\bar\eta}{1-G\delta}<r,
    $$

    then the solution never leaves the tube and $|\nu(t)|\le N$ for all $t$.

    **Proof.**
    - A solution exists on a maximal interval, because the law is locally Lipschitz where $b\ne0$.
    - Write $\dot\nu=A_0\nu+v$. In the tube, $|v|\le\delta|\nu|+\bar\eta$, and variation of constants bounds $|\nu|$ by $N$.
    - The times spent in the tube so far form a set that is open and closed, hence the whole interval.
    - The state stays in a compact set, so the solution reaches the end of the run. (Small-gain theorem; Desoer &
      Vidyasagar 1975, *Feedback Systems*, ch. 3.)
    - Sections 2 to 4 are machine-checked in Lean, with existence of the solution assumed there.

    **Variants.**
    - *Time-varying.* Keep the target's turning (the first term of $\delta$) in the nominal loop, using its transition matrix $\Phi(t,s)$. Only the spread
      $|p-im|\sup|\sin\arg\beta|$ is then a perturbation.
    - *Lyapunov.* Let $P$ solve the Lyapunov equation of $A_0$ with right side $-I$, let $c_P$ be the condition number of $P$, and require $\delta<1/(2\lVert P\rVert)$.
      Then $|\nu|$ stays below $\sqrt{c_P}\max(|\nu(0)|,\mu)$ and decays toward $\sqrt{c_P}\thinspace\mu$, where
      $\mu=4\lVert P\rVert\bar\eta/(1-2\lVert P\rVert\delta)$ (Khalil 2002, thm 4.18).
    - The certificate uses the smallest valid bound.

    **What it says.**
    - Tracking is guaranteed when the input direction turns slowly compared with the loop:
      - along the target (the first term of $\delta$);
      - across the tube ($\sin\arg\beta$).
    - Gain does not cure the spread:
      - as the loop rate $w$ grows, $|p-im|$ grows like $w$;
      - $G$ tends to a constant set by the slow design pole $-|\lambda|$;
      - so the spread the condition allows falls like $\tfrac{1}{w}$.
    - The spread is small only for a small tube (good feedforward) or when $\arg b$ barely varies across it. Removing the
      twist (`twist`) is what keeps $\arg b$ nearly constant. **So the twist, not the gain, decides whether a large target
      can be certified.**

    **What `tracking_prediction` computes.**
    - When it applies: `klqr` on a complex pair with the exact map, a fixed `loop_rate`, no `twist`, two states and a
      continuous clock.
    - Settings:
      - `certificate` (default true);
      - `certificate_domain` `{lower, upper}`, the trusted domain;
      - `certificate_step`.
    - Outputs: `certificate` {`certified`, `error_bound` (% of the target's standard deviation), `turning_maximum`,
      `spread_maximum`, `forcing_maximum`, `small_gain_limit`, `varying_gain_limit`, `gamma`, `nu_ultimate`,
      `nu_run_maximum`, `reason`}.
    - A certified bound within `tolerance` gives the verdict `certified`.
    - The suprema are sampled along 24 rays from $x_d$, by bisection. Each ray must show $|\nu|$ increasing (the tube is
      star-shaped) and stay inside the domain. So this is a numerical certificate, like statement 9's tube.
    - Not covered: the twisted law and a state-dependent $\rho$, which statement 14 takes, and a sampled clock.

14. **The same with the twist removed** (`core/LinearizedCertificate.hpp`). Proof:
    research/klqr-one-pair-certificate-2026-12-03/REPORT.md, section 9.6.
    - **Nominal loop.** The law acts on $z=\psi/c$, whose rate $\mu(x)$ depends on the state, so no constant $A_0$ exists. Take instead
      $N(t)$, the exact linearisation of the closed loop about the target in the coordinate $\nu=(z-z_d)/b_d$, with transition
      matrix $\Phi(t,s)$.
    - **Constants.** $G=\sup_t\int_0^t\lVert\Phi(t,s)\rVert\thinspace ds$ and $K=\sup_t\lVert\Phi(t,0)\rVert$. In the tube $|\nu|\le r$ let
      $|\dot\nu-N\nu|\le\delta|\nu|+\bar\eta$.
    - **Theorem.** If $G\delta<1$ and $B=(K|\nu(0)|+G\bar\eta)/(1-G\delta)<r$, the state stays in the tube and $|\nu|\le B$.
    - **Why $N$ must be the linearisation.** Two terms are of first order in the error: the rate at the state differing from
      the rate on the target, and the input map doing so under feedforward. Left in the perturbation, they can make $G\delta\ge1$
      in every tube.
    - **Periodic target.** Small errors decay exactly when both Floquet multipliers, the eigenvalues of $\Phi$ over one period,
      are inside the unit circle (Floquet 1883; Khalil 2002, thms 4.13 and 4.15).
    - The theorem, the decay of small errors, and that for a periodic target the linearised loop decays exactly when both
      multipliers are inside the circle (both directions), are machine-checked in Lean (research/lean-one-pair-certificate,
      `Twist.lean`), with existence of the solution assumed there.
    - **The speed of the target.** $N(t)$ contains the motion: $\dot b_d/b_d$ is proportional to the target's velocity. So a loop
      that is stable at every frozen target can fail on a moving one, and the reverse. Speed limits, the periodic and
      differential Riccati designs that need none ([MOVING_TARGET_GAIN.md](MOVING_TARGET_GAIN.md)), and the comparison with LTI theory are in
      research/moving-target-stability-2026-12-14/REPORT.md (`MovingTarget.lean`).

    **What `tracking_prediction` computes.**
    - When it applies: as for statement 13, but with `twist`, with `moving_target`, or without a fixed `loop_rate`.
    - $N(t)$, $\delta$ and $\bar\eta$ are measured from the plant and the law themselves by central differences, so feedforward and a
      state-dependent $\rho$ need no formula of their own. The suprema are sampled like those of statement 13.
    - Setting: `certificate_period`, the target's period. It is known without being given for a target made of one sine.
    - A coordinate that folds on the target, even between two sampled times, is refused: $N(t)$ does not exist there.
    - Outputs in `certificate`: `method`, `loop_gain` ($G$), `loop_peak` ($K$), `nonlinearity_maximum` ($\delta$), `nonlinearity_limit`
      ($\tfrac{1}{G}$), `forcing_maximum` ($\bar\eta$), `nu_start`, `nu_start_allowed`, `nu_ultimate` ($B$), `decay_rate`, and
      with a period `target_period` and `floquet_multipliers`.
    - A multiplier outside the circle is reported as the reason why nothing is certified.
    - Not covered: a sampled clock.

    **First-order verdicts.** "predicted to first order" now also requires the slow rate of statement 4 to stay positive
    after `settle` (`slow_rate_positive`). That is the first hypothesis of statement 5.
    - Of the 8 runs whose first order was wrongly optimistic in research/klqr-success-criteria-2026-12-01, 6 had a negative
      slow rate somewhere.
    - The other 2 missed their tolerance by 5% and 1% of it.

The LQR margins (gain 1/2 to infinity, phase 60 degrees) hold for the frozen K-ROM loop, not for a moving target with $B(x)$. Published
Koopman guarantees (Strasser et al. 2025, IEEE Trans. Autom. Control 70:355-370; the survey arXiv:2509.02839) stabilize an equilibrium
with a lifted model whose error vanishes there; `bilinear_certificate` is that kind. State-dependent Riccati regulation has
contraction-based regions (Chang & Chung 2009, Exponential Stability Region Estimates for the State-Dependent Riccati Equation
Controllers). Zhao et al. (arXiv:2109.04453) give tubes about trajectories with a controller designed from the metric; here the metric
only checks a given law.

## Choosing eigenfunctions and weights

1. On the target, keep pairs with $b\ne0$, $K>0$, $w>0$ on average and $D>w$.
2. Take the least $Q/R$ with $\mathrm{rms}(d/K)$ a few times below the tolerance and $D_{\max}T\le 0.5$. Without feedforward $d=-g u_d$;
   with it, statement 3. If the clock forbids that gain, use feedforward, another pair, or a slower target.
   `loop_rate` ([INTEGRAL_AND_PID_CONTROL.md](INTEGRAL_AND_PID_CONTROL.md)) sets $\sqrt\rho$ directly: `[0, 0.5/T]` as a cap for a clock, or
   a number. $D$ exceeds it by about $|\lambda|$ at high gain.
3. Run `tracking_prediction` on the best few with the expected start error and input error, and keep a `certified` one.

$Q$ should be a multiple of the identity on a pair: any other choice depends on the pair's arbitrary phase.

## Limits

The equations are needed ($f$, $g$, $\nabla\psi$ on and near the target). With an estimated plant, bound the input it misses by
`disturbance`. The tube covers one and two states, the bound up to six. Nothing is claimed outside the bound and the tube, after `stop`, or for measurement noise.
