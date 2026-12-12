# Resolvent plot

Drop a `dynsyslab.resolvent-plot/v1` JSON document onto the native Viewer
window or launch Viewer with `--source`. **Resolvent plot** displays an overview and detail side by side.
The same document also offers **Resolvent overview** and **Resolvent detail**.
Both panels use the same spectrum, scalar field and colour scale. Change
`detail_window` to move the zoom without resampling or changing eigenvalues.
The Viewer toolbar's **Settings** button on a resolvent document opens
the mode list, axes, color and camera controls. Edits apply to that
document in the current Viewer session. The source file stays read-only.

```powershell
DynSysLabViewer.exe --source examples/native/normal-resolvent-plot.json
DynSysLabViewerCli.exe render --source examples/native/normal-resolvent-plot.json --view resolvent_plot --output resolvent.png --width 1500 --height 780
```

The [Rayleigh–Plesset example](../../examples/native/rpe-resolvent-plot.json)
includes 63 selected Koopman lattice products, with 11 in the detail window.
The optional publication script uses the native Viewer's sampled mesh and
labels through `inspect --samples` and renders both views with Matplotlib.

```powershell
python tools/plot_resolvent.py examples/native/rpe-resolvent-plot.json resolvent.png
python tools/plot_resolvent.py examples/native/rpe-resolvent-plot.json resolvent-top.png --camera top
```

Store the same settings in the JSON under `display`. Omit `modes` to use
all eigenvalues. Indices count explicit eigenvalues first, then products.
The gain-height scale and color scale are independent.

```json
{
  "display": {
    "modes": [0, 1, 2],
    "equal_cartesian": true,
    "gain_scale": "log",
    "color": {"map": "viridis", "scale": "log", "minimum_gain": 1, "maximum_gain": 25, "show_bar": true},
    "camera": {"preset": "top"}
  }
}
```

The palette names are `jet`, `viridis` and `gray`. The color range can
stay fixed across plots even when their height caps change. The camera presets
are `oblique`, `top` and `custom`. Custom camera angles use
`azimuth_degrees` and `elevation_degrees`. Reset returns to the configured camera.

The input represents a finite discrete-time normal restriction in an
orthonormal eigenbasis. It requires `"operator": "normal"`. Set
`eigenvalues` to objects with `value: [real, imaginary]` and optional
`label`, or set `generators` to values with math labels and `products` to
rows of nonnegative integer exponents. Generator products are computed in
the supplied discrete-time coordinates. An all-zero row contributes the
constant mode at 1.

Set `inner_radius` to 0 for a full disk or a positive value for an annulus.
The overview bounds must contain both the unit circle and all supplied
eigenvalues. The optional `detail_window` bounds are
`[real min, real max, imaginary min, imaginary max]`. By default the detail
fits the supplied eigenvalues. Both panels keep equal real and imaginary
data scales. Red markers are at height 0. The overview draws them over
the surface, and the detail draws them through the translucent surface.
The overview opens without markers. Set `overview_markers` to true to mark
all overview poles, or to `"detail"` to mark the visible detail poles. Set
`overview_labels` to `"none"` to suppress overview labels or `"detail"` to
label the poles in the detail window. The detail places math labels in
side banks with leaders beneath the surface.

To draw horizontal equal-gain sections in the detail, set
`detail_level_labels` to the selected pole labels or `["*"]` for all poles and
`detail_level_heights` to the gain values. A section is drawn only where a
circle of radius `1 / gain` fits entirely inside that pole's nearest-point
region and the displayed window.

At a nonspectral point `z`, for the chosen normal restriction, the
resolvent 2-norm is `1 / min |z - μ|`. Numeric saturation at `height_cap`
is only a display property. The native grid includes pole positions and
samples at multiple distances on both sides of each pole. The exact gain
is infinite there, and each isolated pole has circular equal-gain contours
until another becomes the nearest pole.

For an infinite-dimensional or nonnormal operator, the isolated products
may be a useful selection of modes, but the same formula need not give the
operator's full resolvent. See Trefethen and Embree, *Spectra and
Pseudospectra* (2005), §2.

## Top-down residual and resolvent figures

The comparison standard uses real and imaginary discrete-time multiplier axes,
a top-down view, Viridis level bands, and half-decade red contours anchored to
one color-band boundary. Put the compact legend below the plot. Use the
archive's view window, color bins, and time convention for a matched comparison.

The residual colorbar is labeled “log10 smallest residual (pseudospectrum)”.
For the corresponding resolvent view of a normal restriction, use reciprocal
residual values in the same format. The RPE comparison displays coordinates at
Δτ = 0.01 and evaluates the residual at Δτ = 0.05 to match the archived ResDMD
panel. Its markers are the analytic smooth lattice modes.
