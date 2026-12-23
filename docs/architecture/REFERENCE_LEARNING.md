# Learning the reference of a controller

A tracking controller often leaves a repeatable error: the output is late, too small, or distorted. If the run can be repeated, the
error can be learned away without touching the controller. The job kind `reference_learning` repeats a controlled solve and corrects the
waveform the controller is *asked* to follow until the measured output follows the *wanted* one.

```powershell
dynsyslab-cli run resources\examples\duffing-reference-learning.json --archive-root D:\runs
```

In the example a soft PID loop follows two tones with an error of 20 % of the target's spread. The learned reference brings it below
0.01 %, with the same gains, in about ten seconds.

## Method

The reference is an offset and sine tones,

$$
r(t) = c_0 + \sum_j \left( S_j \sin\omega_j t + C_j \cos\omega_j t \right) .
$$

Each iteration

1. repeats the run once per number with a small change of it, which measures how the output answers (side by side, on half the cores);
2. takes a damped least-squares step (Levenberg 1944; Marquardt 1963) and keeps it only if a run with it has a smaller error;
3. after every second iteration adds the tones that the remaining error contains most of, chosen among the
   second- and third-order combinations of the first frequencies ($a \pm b$, $2a \pm b$): those are what a nonlinear loop adds.

This is iterative learning control (Arimoto, Kawamura and Miyazaki 1984; Bristow, Tharayil and Alleyne 2006) in a basis of tones. It uses
no model of the system: only the references asked and the errors that came out. Code: `core/ReferenceLearning.hpp` (the algorithm, for any
experiment that can be repeated) and `workflow/native/src/ReferenceLearningJob.cpp` (the job).

## The job

| Entry | Meaning |
|---|---|
| `solve` | a complete solve job. Its controller's `target` (or the `state_target` behind a Koopman controller's target) is a `waveform`; that waveform is what the first state should do. |
| `learning.iterations`, `extra_tones` | how many steps, and how many tones each addition brings (0: none) |
| `learning.probe` | the small change, as a share of the wanted waveform's root-mean-square amplitude |
| `learning.damping`, `attempts` | Marquardt's number at the start, and how often it may grow within a step |
| `learning.tone_spacing` | least distance between two tones, as a share of the lowest first frequency |
| `learning.discard_time`, `samples` | time left out at the start, and the number of times compared |
| `learning.parallel_runs` | runs side by side (default: half the processor's threads) |

Defaults: `reference-learning-job` in `resources/settings/job-defaults.json`.

It writes the run with the learned reference as an ordinary trajectory archive, `learning.npz` (`rms_error` and `relative_error` per step, the
wanted and the learned output, every reference in the metadata) and `learned-solve.job.json`, a solve job to repeat or change. Trial
runs are deleted. The relative error is the root-mean-square error divided by the standard deviation of the wanted waveform.

## Limits

- The learned reference holds for this waveform, this controller and this start. Another target needs another learning.
- The probe runs need a loop with some margin: a controller at the edge of stability fails on them. A failed probe is skipped, a failed step
  is damped.
- It learns from the first state as measured on training runs. The controller during a run still sees only its own sensors.

## References

- Arimoto, S., Kawamura, S., Miyazaki, F. (1984). Bettering operation of robots by learning. *J. Robot. Syst.* 1, 123-140.
- Bristow, D. A., Tharayil, M., Alleyne, A. G. (2006). A survey of iterative learning control. *IEEE Control Syst. Mag.* 26(3), 96-114.
- Levenberg, K. (1944). A method for the solution of certain non-linear problems in least squares. *Quart. Appl. Math.* 2, 164-168.
- Marquardt, D. W. (1963). An algorithm for least-squares estimation of nonlinear parameters. *J. SIAM* 11, 431-441.
