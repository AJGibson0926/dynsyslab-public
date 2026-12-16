# Display settings of a plot

Every plot of the Viewer, the Solver and the Post-processor is a `PlotCanvas`, so all of them have the same menu and the
same settings. The settings change how a plot looks, never the archived data.

## In the window

Right-click a plot. The menu copies or saves the image, shows all the data again, switches the settings used most (grid,
legend, colour bar, scale, pseudospectrum, the display of complex values) and opens **Plot settings…**, a window with
everything that can be changed in this plot, in sections:

| Section | Settings |
|---|---|
| Text | title, axis labels, colour-bar label, the line under the plot, text size, note box, names beside points |
| Axes | ranges, square plot, grid lines, detail inset, vertical or colour scale; two curves on one vertical axis or one each, in their colours (`y_axes`: `shared`, `split`); curves far apart in one plot or a plot for each region under one title and legend (`regions`: `shared`, `split`) |
| Legend | place, columns |
| Colours | display of complex values, colour map, bands, range, contour lines and their colour, colour bar |
| Spectrum | pseudospectrum, eigenvalues as rates or multipliers, largest sum of powers of the lattice |
| Mouse | what the mouse does (`interaction`): `""` reads values, selects, moves and zooms; `view` only moves and zooms; `none` nothing, for a still plot |
| Curves | per curve: name, colour, opacity, line width, line style, marker and its size |

A section or a setting appears only where the plot has it. A change is drawn at once and stays while the window is open,
also when the plot is computed again. **Undo changes** restores the plot. **Keep for plots of this kind** saves the
settings that make sense elsewhere (not titles, ranges or single curves) for every plot of the same kind, in all three
applications, in `plot-settings.json` beside the applications' preferences. In a sweep diagram a right-drag still cancels
a selection, and in a three-dimensional plot it still pans; only a right-click without movement opens the menu.

## From the command line

```powershell
DynSysLabViewerCli plot-settings --source run.npz --view phase_portrait
DynSysLabViewerCli render --source run.npz --view phase_portrait --set "grid=off;legend=right;curve.x.color=#AA0011" --output plot.png
DynSysLabViewerCli render --source run.npz --view phase_portrait --settings plot-settings.json --output plot.png
```

`plot-settings` lists each panel's settings with their values and choices. `--set` goes to every panel that has the
setting and is an error when none has, or when the value is not valid. `--settings` takes the file a window saved. The
command line uses the user's saved settings only when it is given the file, so a rendered figure does not depend on the
computer. What a plot is built from has its own options: `--complex-display`, `--time-domain`, `--lattice-order` and
`--pseudospectrum`.

## In code

`PlotSettings.hpp` holds the whole interface: `plotSettings(payload, figure)` lists them, `setPlotSetting(payload, figure,
key, value)` sets one, `resetPlotSettings` undoes them. A new display choice becomes available to the menu, the window, the
saved file and the command line by one entry in `PlotSettings.cpp`. `PlotCanvasSettings.cpp` is the menu and the memory of a
window; `PlotSettingsWindow.cpp` the settings window. Test: `dynsyslab_plot_settings_tests`.
