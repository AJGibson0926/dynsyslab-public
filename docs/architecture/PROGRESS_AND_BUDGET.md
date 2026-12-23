# Progress heartbeat, budget and fail-fast crossed form

Source: `native/include/dynsyslab/core/Progress.hpp`, `native/src/Progress.cpp`,
`workflow/native/src/AnalyticProgress.cpp`, `native/src/CrossedForm.cpp`. Motivation: the efficiency audit of
2026-12-21 (the ATLAS cone run spent 365 minutes on 196,416 enclosures that all threw the same error; nothing was
printed while it ran).

## ProgressSink

One process-wide object, `core::ProgressSink::get()`. A loop head calls

```cpp
if (!ProgressSink::get().poll("crossed_form", done, queued, depth, total)) { /* stop, report unproved */ }
```

- Disabled (the default) the call is one relaxed atomic load.
- With a side file, `poll` appends at most one JSON line per `min_interval_s` (the first poll writes at once, and the
  scope end writes a last line with `"final":true`):
  `{"stage":"crossed_form","done":812,"queued":40,"depth":7,"pieces":812,"elapsed_s":93.0,"eta_s":null}`.
  `eta_s` is a number only when the caller passes `total` (a bounded job: cells of a layer, Newton steps, roots);
  a bisection loop reports `queued` instead. A run is stuck when `done` and `pieces` stop advancing, and slow when they
  advance while `queued` grows.
- A wall-clock budget (`budget_s`) and a budget in polled work units (`budget_pieces`). When one is spent `poll`
  returns false for good; the loop stops at once and reports an unproved partial result. A budget therefore only ever
  turns a run into an earlier failure, never into a proof. Loops that cannot return a partial structure (Newton steps of
  the fixed-point certificate, Koenigs-map roots and modes) call `pollOrThrow`, which throws `core::BudgetExhausted`.
- `ProgressScope` configures the sink for its lifetime unless an outer scope already did.

Wired loop heads: `checkCoverings` (per piece), `certifyCrossedForm` (per piece), Morse-Smale `checkDepth` (per 256
cells), `slicedCover` successor fill (per 256 cells), `certifyFixedPointOf` (per Newton step), `buildKoenigs` (per root
and per mode).

## Query layer

Every analytic query accepts the optional field

```json
"progress": {"file": "run.progress.jsonl", "min_interval_s": 5, "budget_s": 3600, "budget_pieces": 200000}
```

and the result then gains `"progress": {"budget_exhausted", "reason", "stage", "done", "queued", "pieces", "lines",
"elapsed_s"}` and, when a budget ran out, `"budget_exhausted": true`. A queued job or the job runner reads the last
line of the file. Without the field nothing changes.

## Fail-fast crossed form

`certifyCrossedForm` enclosed every piece of every bisection of every source h-set even after every relation of the
source had failed. Now (options `failFast`, `worstFirst`, `stopOnFailure` in `CrossedFormOptions`, and under
`"crossed_form"` in the horseshoe query as `fail_fast`, `worst_first`, `stop_on_failure`):

1. When a piece throws or fails its bounds and can still be split, the finest piece (depth `max_depth`) at its centre
   is enclosed once. If that throws, all relations of the source are abandoned; if a relation fails its bounds there,
   that relation is abandoned.
2. A relation that fails at a leaf is abandoned at once (as before it was marked unproved but its remaining pieces
   were still enclosed). A source whose relations are all abandoned stops. Because a failed relation is already final
   at its first leaf failure, a separate cap of 64 consecutive leaf failures would never trigger, so none is kept.
3. `worstFirst`: one enclosure of the finest centre piece of each source gives a float score (largest of `lip_P`,
   `lip_Q`; a throw ranks first); sources run worst first. `stopOnFailure` ends the run at the first source with a
   failed relation and reports the rest as "not attempted".

Soundness: every rule only gives up earlier on relations that would otherwise fail (the finest centre piece is a
heuristic: a coarse piece that fails could in principle be rescued by bisection even though the finest centre piece
fails, so the rule can turn a run that proves into a failure, never the reverse). A relation that is proved has exactly
the pieces and bounds it had: pieces of an abandoned relation are skipped, those of the others are not. Tests:
`dynsyslab_crossed_form_failfast_tests` (identical numbers on a proving case, identical verdicts on failing and
throwing cases, enclosure counts, worst-first, budget), `dynsyslab_covering_relations_tests` (Henon horseshoe,
identical with and without fail-fast), `dynsyslab_progress_tests`, `dynsyslab_analytic_progress_tests`.
