# Teaching gallery and bifurcation prediction

## Teaching gallery

The gallery is a set of Viewer documents, one per topic, each pairing plots with a text panel. It adds no plot engine:
every page is an ordinary `dynsyslab.viewer.payload/v1` document.

| Part | Where |
|---|---|
| Page specifications (text and plot parameters) | `resources/teaching-gallery/*.json` |
| Figure generators | `native/src/gallery/`, interface `core/TeachingGallery.hpp` |
| Compiled gate | analytic query operation `teaching_entry` |
| Batch builder (thin client) | `tools/gallery/build_gallery.py` |
| Viewer catalog | tree category "Teaching gallery", read from `<archive root>/teaching-gallery/index.json` |

Build into the archive root, then reload the Viewer:

```powershell
py -3.12 tools\gallery\build_gallery.py --cli build\native-suite-fast\bin\dynsyslab-cli.exe --out "<archive root>\teaching-gallery"
```

`--only KEY ...` rebuilds selected pages. When rendering a page with `DynSysLabViewerCli render --source`, pass
`--archives` with an empty folder; otherwise the whole archive is scanned first.

Some pages hold numbers computed outside the generators, stored as `curves` or `table` data in the specification. The
repository cannot regenerate those values; replacing them with generators is open work.

## Bifurcation prediction

`core/BifurcationPrediction.hpp` predicts a bifurcation diagram from two to six computed flips. The theory and its
references are in the header: Feigenbaum universality (Feigenbaum 1978; Collet, Eckmann & Koch 1981), the universal
order of windows (Metropolis, Stein & Stein 1973; Milnor & Thurston 1988) and the critical-orbit curves of Ross, Odell
& Cremer.

The logistic map is the template. The computed flips fit two maps: system parameter against the template's `r`, and
system state against the template's `x` with a linear drift in the parameter. It is an approximation, not a theorem. It
assumes one unimodal family and cannot see a second attractor.

Workflow:

1. `flip_cascade` computes the flips; each row carries its `cycle`.
2. `predict_bifurcation` takes that report and writes `dynsyslab.sweep-curves/v1` of kind `prediction`.
3. Saved as `sweep-prediction.json` beside a sweep, the Viewer overlays it on that sweep's bifurcation diagram. The
   overlay has not yet been tried on a real sweep.

The gallery generator `bifurcation_prediction` draws the predicted diagram, its envelope, and optionally a computed
diagram for comparison (page `rpe-predicted-bifurcation`).

Example measured on a Rayleigh-Plesset bubble (10 micrometre radius, viscosity 0.02 Pa s, drive at twice the natural
frequency), predicted from three flips:

| Feature | Predicted | Computed |
|---|---|---|
| Fourth flip, drive amplitude | 5.210 | 5.228 |
| Period-5 window | 5.955 | 5.76 to 5.80 |

Predicted radius values are off by up to about 0.25.
