# From a spectrum plot to a controller

In the Viewer a K-ROM can be cut out of a spectrum plot and closed with a controller, without writing a job. Each step runs
an ordinary pipeline job, so anything done here can be repeated from the command line.

## Selecting eigenvalues

In the KROM workspace and in the `spectrum` view every eigenvalue is selectable: fitted ones, exact pairs of a reference
spectrum, and lattice points.

| Click | Effect |
|---|---|
| click | selects that eigenvalue alone |
| Shift + click | adds it |
| Alt + click | takes it out |
| Ctrl + click | toggles it |

Away from an eigenvalue a click pans or zooms the `spectrum` view as before. What each point stands for is in
`Payload::spectralChoices`: a pair of an archive, or the exponents of a product of eigenfunctions.

The spectrum stays on the left and each selected eigenvalue has its eigenfunction
in a panel on the right, so panels and eigenvalues always correspond; closing a panel deselects its eigenvalue. The panels
use the grid that gives the fields the most room, and scroll when there are too many to read. With several domain colourings
one colour key under the spectrum serves them all. Brightness saturates at the 95th percentile of $|\psi|$ over the plane.
Real/Imaginary and Magnitude/Phase also keep the training time histories; Domain coloring shows the maps alone.

## What the buttons of a spectrum plot choose

**Continuous λ / Discrete μ.** The eigenvalues as rates $\lambda$ or as multipliers $\mu = e^{\lambda\Delta t}$. $\Delta t$ starts at
the archive's own sample interval and can be edited. Discrete is disabled when the archive records no interval.

**Pseudospectrum.** Draws the smallest residual beneath the eigenvalues. It is enabled when one is known: computed by the
method that made the K-ROM, or exact for a system's known spectrum. The tooltip says which, or why there is none.

**Lattice order.** Products of eigenfunctions are eigenfunctions, so every $\sum_j n_j\lambda_j$ is an eigenvalue. They are
drawn while $\sum_j n_j$ is at most this number, 4 at first. Click the number to type another; the selection stays. With
many generators the order is lowered so that at most 20000 points are drawn, and the plot's warnings say so.

**Measures.** What each eigenfunction panel shows (`EigenfunctionMeasures.hpp`). A button is disabled when what it needs is
missing, and its tooltip says what that is.

| Button | Quantity | Needs | Why it matters for control |
|---|---|---|---|
| ψ | $\psi$: its angle in a cyclic map with contours of $\lvert\psi\rvert$, or another display | | |
| \|∇ψ\| | $\lvert\nabla\psi\rvert$ | derivative | how fast the coordinate changes with the state |
| \|∇ψ·B\| | $\lvert\nabla\psi\cdot B(x)\rvert$ | and the input matrix | the input's grip on the coordinate; no control where it is 0 |
| Alignment with B | $\|\nabla\psi\cdot B\|/(\|\nabla\psi\|\|B\|)$ | the same | the same without the size of $\nabla\psi$, 0 to 1 |
| Slow rate | $\mathrm{Re}\chi+c\thinspace\mathrm{Im}\chi$ with $c=(\vert\lambda\vert-\mathrm{Re}\lambda)/\mathrm{Im}\lambda$ and $\chi=\psi_{x_1}/\psi_{x_2}$ | a second-order system with one input, a complex pair | the rate left to a KLQR loop at high gain; unstable below 0 ([TRACKING_PREDICTION.md](TRACKING_PREDICTION.md), statement 4) |
| Folding | $2\mathrm{Im}(\bar\psi_{x_1}\psi_{x_2})/\|\nabla\psi\|^2$ | two states, a complex pair | $x \mapsto \psi$ folds where it changes sign |
| Feedforward error | $\|(\nabla\psi\cdot f-\lambda\psi)/(\nabla\psi\cdot B)\|$ | the equations, one input | the input the eigenfunction's own error is worth (statement 3) |

Signed measures are blue below zero and red above, with the zero line drawn. Fields are kept in memory, so adding an
eigenvalue computes only its own.

## Extract KROM

Runs `krom_extract` on the selection and opens the new K-ROM. Pairs go to `selected_modes`; lattice points go to
`lattice_members`:

```json
{"name": "krom_extract", "settings": {"selected_modes": [0], "lattice_members": [[2, 0], [1, 1]]}}
```

A member is $\prod_j \psi_j^{n_j}$ with rate $\sum_j n_j \lambda_j$ (Budišić, Mohr & Mezić 2012, *Chaos* 22:047510), written out in
the parent's polynomial dictionary (`EigenfunctionProducts.hpp`); other dictionaries are refused. Give one power per
generator of the parent's first lattice, or one per pair; `{"lattice": 1, "powers": [2, 0]}` names another lattice. Members add nothing to the readouts, and fitted input maps are
left behind, since they describe other functions; the exact input map follows from the product rule. All selected
eigenvalues must come from one archive.

A K-ROM extracted from another shows the eigenvalues it left behind as faint rings. They cannot be
selected. If the parent archive is gone they are not drawn.

## Build controller

The first window chooses the law, the second configures it.

| Law | Job | Values |
|---|---|---|
| KLQR | `klqr` | `Q`, `R`, loop rate, feedforward, twist, gain for the moving target ([MOVING_TARGET_GAIN.md](MOVING_TARGET_GAIN.md)) |
| KLQR + integral action | `klqr` with `integral_action` | and the tracked component and its penalty |
| KLQR + PID correction | `klqr` with `pid_correction` | and the PID gains on the tracked component |
| KPID | `kpid` | `Kp`, `Ki`, `Kd`, derivative filter, integrator limit ([INTEGRAL_AND_PID_CONTROL.md](INTEGRAL_AND_PID_CONTROL.md)) |
| KMPC | `kmpc` | `Q`, `R`, horizon, input limit |

The target is a fixed state, a sum of sines, one formula in $t$ per state, or a named RPE target. **Compute** (or Enter) runs
`controller_loops` at evenly spaced times along it ([LINEAR_SYSTEMS_TOOLKIT.md](LINEAR_SYSTEMS_TOOLKIT.md)) and keeps
nothing on disk. **Save analysis** archives the same analysis. **Simulate** runs the controlled system and opens the run.

The window, the Solver's Control page and `dynsyslab_cli control-defaults <system> <law> [krom.npz]` start from the same
values, `controlDefaults` in `native/include/dynsyslab/core/ControlDefaults.hpp`: Q = 100, R = 1, feedforward, a clock of
0.002 and a small slow target suited to the system; KPID 10, 5, 0. A K-ROM of one pair with a twist has it removed, and one on measured
histories uses its own clock with Q = 5000, R = 1000.

### What Q weighs

The law works on the real lifted coordinates, $(\mathrm{Re}\thinspace\psi,\mathrm{Im}\thinspace\psi)$ for a conjugate pair. One number `Q` counts once
per stored eigenfunction, so a pair has $2Q{}$ on each of its two coordinates; a list `[q, q]` has $q$ on each. K-ROMs hold
whole pairs: extraction, a controller's or an estimator's `selected_modes`, SINDy and the history stage all add a missing conjugate.
An archive written before this may hold one complex eigenfunction alone. There `Q` weighs each coordinate by $Q$, and a design made on it is
reproduced on the pair by `Q/2` or `[Q, Q]`. `R` and the loop rate do not depend on this.

## Plots along the target

The words above the plots say first whether small errors decay **along the moving target**, and at which rate. The margins that follow belong to loops
frozen at single times. The plots of the slowest pole and of the poles' real part show the moving rate as a line.

The plant and the law are linearised at every target state, so margins, poles and curves are functions of the target
state, and through it of time. `LoopAlongTargetPayload.hpp` draws them for the window and for any archive whose loops
record their times:

| View | Content |
|---|---|
| `loop_margins` | gain, phase and delay margins, $\min_\omega \lvert 1+L \rvert$, the slowest pole, and the target, against time; further pages against each target state |
| `loop_poles` | closed-loop (filled) and open-loop (rings) poles, coloured by time; their real and imaginary parts against time |
| `nyquist`, `loop_bode`, `sensitivity` | the curves of every time in one plane, coloured by time, dashed where the loop is unstable |
| `nyquist_surface`, `loop_bode_surface`, `sensitivity_surface` | the same curves as a surface with time as the third axis |

Times at which the frozen loop is unstable are shaded. A margin that does not exist (no crossover) is named in a note.

These are frozen-time loops: they describe the moving loop when the target moves slowly compared with the loop (Rugh &
Shamma 2000, *Automatica* 36:1401–1425). For a periodic target `controller_floquet` decides stability exactly, and
`tracking_prediction` gives the tracking error. How fast is slow enough, and what replaces the frozen analysis, is in
research/moving-target-stability-2026-12-14/REPORT.md.

The Solver's Stability tab shows the same plots for the controller being set up (`LoopPanel.hpp`). It keeps equal scales in the Nyquist
plane, ends the frequency axis at three times the last crossover, and puts the phase on the branch from which the margin is
read, so that PM = 180° + phase at the gain crossover. Along a moving target all the phases move by the same number of turns, so the
surface has no jump between them. Bode, Nyquist and Sensitivity open as surfaces there; **Surface ▾** at the right changes to curves.

## Code

| File | Role |
|---|---|
| `viewer/native/src/ConjugateChoices.cpp` | a complex eigenvalue is selected with its conjugate |
| `viewer/native/src/LoopPanel.cpp`, `LoopTabs.cpp` | the loop's margins and plots as one child window, used by the Solver's Stability tab |
| `viewer/native/src/PlotKromSelection.cpp` | clicks on eigenvalues |
| `viewer/native/src/SpectrumPanel.cpp` | the workspace as one child window, used by the Solver's Koopman spectrum tab |
| `native/src/EigenfunctionMeasures.cpp` | the measures of $\nabla\psi$ (core) |
| `viewer/native/src/EigenfunctionPanel.cpp`, `PlotToolbarEigenpairs.cpp` | the measure maps and kept fields; the buttons |
| `viewer/native/src/KromParentSpectrum.cpp` | the parent's faint eigenvalues |
| `viewer/native/src/KromActions.cpp` | the two buttons, background jobs, opening the result |
| `viewer/native/src/ControllerJob.cpp` | laws, fields and jobs; no window code, no numerics |
| `viewer/native/src/ControllerWindow.cpp` | the two windows |
| `viewer/native/src/LoopAlongTargetPayload.cpp` | the plots |

Jobs run in the Viewer's process through `dynsyslab_workflow_c_api.dll` (`callWorkflowJob`). Tests:
`dynsyslab_controller_window_tests`, `dynsyslab_loop_tabs_tests`, `dynsyslab_krom_workspace_tests`, `dynsyslab_spectrum_view_tests`,
`dynsyslab_koopman_control_tests` (products), `dynsyslab_principal_postprocess_tests` (KPID, loops along a target).
