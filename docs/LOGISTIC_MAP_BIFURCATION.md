# Compute a logistic-map bifurcation diagram

The logistic map iterates `x_next = r x (1 − x)`. We sweep `r` from 2.8
to 4 and plot the values that remain after discarding the transient.
The native CLI does the computation. You can view the results in Viewer
or export the diagram directly.

From the DynSysLab repository, run these PowerShell commands with the
DynSysLab binaries on your PATH. For an installed copy, use the example
at `resources/examples/logistic-map-bifurcation.json` under the install
folder.

```powershell
$diagram = dynsyslab-cli analytic examples/native/logistic-map-bifurcation.json
[IO.File]::WriteAllLines((Join-Path $PWD 'logistic-diagram.json'), [string[]]$diagram)
DynSysLabViewer --source logistic-diagram.json
```

To export a PNG without opening a window, run

```powershell
DynSysLabViewerCli render --source logistic-diagram.json --view document --output logistic-diagram.png
```

The example computes 241 columns. It starts each at `x = 0.5`, discards
1,000 iterates, and plots the next 128. Look for one branch near
`r = 2.9`, two near `r = 3.2`, four near `r = 3.5`, and a chaotic cloud
near `r = 3.9`. The overlay includes periodic points through period 6
and the first six critical-image curves from `x = 0.5`.

To zoom into the first cascade with more parameter samples, copy the
example JSON and set `first` to 2.9, `last` to 3.6, and `points` to 801.
Recompute with the edited request. Increasing `points` puts columns
closer together. Increasing `orbit_samples` retains more iterates in
each column. Near a bifurcation, increasing `orbit_transient` gives the
orbit more time to settle.

See [Parameter sweeps](PARAMETER_SWEEPS.md) for continuous systems,
scheduler jobs, and live diagrams.
