# Native TimeSeries and Fourier contract

## Decision

`dynsyslab::core::TimeSeries` is the native C++ representation of one sampled
trajectory, control history, target history, or scalar observable. Python is
not required. The type owns immutable samples when data comes from an archive
and can expose an immutable zero-copy view when the solver already owns the
buffers.

Fourier analysis is an optional sidecar, not part of solution generation or
archive publication. This preserves fast solves, avoids redundant stored data,
and gives the CLI, Viewer, and future native algorithms one implementation.

## Ownership and layout

A `TimeSeries` contains:

- one increasing time vector of `N` samples;
- a row-major/interleaved `N x M` value matrix, where `M` is the component count;
- uniform-time-grid classification and, when valid, `deltaTime`;
- at most one in-memory Fourier transform, the latest asked for.

Owning construction moves the source vectors into shared immutable storage.
`TimeSeries::view` allocates no sample-sized buffer; its source time/value
buffers must outlive the view. `NativeSolution::trajectorySeries`,
`NativeSolution::controlSeries`, and `TrajectoryBatch::trajectorySeries`
return these views directly over existing solver storage. Concrete matrices and
trajectory samples remain runtime objects and are never baked into a compile.

## The Fourier side-car (`core/Fourier.hpp`)

`series.fourier()` is the one place where a sampled series is Fourier analysed, whole or by windows. Nothing is
computed until it is asked for: construction, integration, catalog discovery, archive loading, and ordinary
time/phase display do not run it.

| Call | Result |
|---|---|
| `fourier().transform(options)` | `FourierTransform`: frames x bins x components |
| `fourier().windows(duration, overlap, window)` | options for windows of a duration (0: eight periods of the dominant frequency) |
| `fourier().slide(options)` | `SlidingWindow`: one window, moved `forward`, `backward`, `moveTo(time)`, `resize` |
| `transform->inverse()` | the series again |

**One transform.** The transform of the whole series is the windowed one with a single window, so there is one
options type and one result. `windowLength` 0 is the whole series (one frame). Otherwise it is the windowed
(short-time) Fourier transform (Gabor 1946; Allen & Rabiner 1977): windows of `windowLength` samples, `hop` apart
(default a quarter of the window), each weighted by `window` (rectangular, Hann, Hamming, Blackman, Gaussian; Harris
1978), with its mean removed if asked and zero-padded to `fftLength`. Windows lie inside the series.

**The result** holds the frequencies, the centre time and first sample of each window and the complex coefficients,
and answers `coefficient`, `amplitude`, `power`, `phase`, power spectral `density` (Welch 1967) and
`dominantFrequency` for any bin, component and frame; `spectrogram(component)` is the amplitudes, frames x bins;
`frameAt(time)` finds a window. Amplitudes are corrected for the window's gain, so a sinusoid keeps its amplitude.

**The trade-off.** A window of duration D resolves frequencies about 1/D apart and times about D apart: longer windows
separate close frequencies, shorter ones show when they change.

**Inverse.** `inverse()` is weighted overlap-add (Griffin & Lim 1984), exact for every window function, overlap and
padding, with removed means put back. It returns the samples the windows determine: a Hann window is zero at its ends,
so the first and last sample of the series are not among them. Windows with gaps between them are refused.

**Cost.** Radix-2 Cooley--Tukey and Bluestein FFTs, O(N log N) per window. A series must be uniformly sampled
(resample it otherwise). A transform above 1 GiB is refused with the advice to use a larger hop. The series keeps only
its latest transform; `clear()` releases it.

**Boundaries.** `DiscreteFourier.hpp` is the bare DFT. `dynsyslab/math` has Fourier series of functions on a circle or
torus. `NumericalDifferentiation.hpp` filters and differentiates. Hankel windows and `WindowHistory` are delay
coordinates, not Fourier analysis.

## Operations (`core/TimeSeriesOperations.hpp`)

Every operation returns a new `TimeSeries`; the series has member shortcuts to each, and the
implementations live in one module.

| Member | Free function | Result |
|---|---|---|
| `crop(first, count)` | `cropSamples` | Samples [first, first + count). Out of range throws. The one windowing primitive. |
| `cropTime(start, stop)` | `cropTime` | Samples with start ≤ t ≤ stop. |
| `resample(times, options)` | `resample` | Values at new times: linear or cubic Hermite with Catmull-Rom slopes (Fritsch and Carlson 1980). Outside the source span: an error (default), the end value held, or NaN. |
| `resampleOnto(reference, options)` | `resampleOnto` | The same, on another series' time grid. |
| `history(window, shift)` | `WindowHistory(window, shift).apply` | The window-history transformation. |

**Window history.** `WindowHistory` is fixed ahead of time by its window length (and shift), then
applied to any series. Output sample k is `crop(k·shift, window)` flattened oldest sample first,
labelled at the window's last time (Takens 1981 delay embedding). A series shorter than the
window has no windows (`windowCount` is 0 and `apply` throws), one exactly the window length gives
one sample, and a longer one gives (n − window)/shift + 1. The output is a `TimeSeries` with
window × components coordinates, so a history of histories is just the transformation applied
again. The frozen Hankel projection (`projectHistory`) is this window history followed by
(Uᵀh)/σ; it keeps its FFT correlation because windows can be thousands of samples long, and a test
checks that it equals the cropped-window definition.

## Archive boundary

`storeTimeSeries` writes only authoritative time and value arrays.
`loadTimeSeries` materializes those arrays as an owning native object. Fourier
frequencies, coefficients, amplitudes, powers, and phases are deliberately
excluded from solution NPZ records because they are reproducible descriptions
of the stored samples.

Native solver archives declare `time_series_format` as
`dynsyslab.TimeSeries/v2`. Existing array names remain readable through the
archive adapter, so legacy data does not require rewriting.

## Viewer and CLI

Viewer's catalog contains compact metadata and archive pointers only. It does
not populate every archived trajectory at startup. Once the user selects a
frequency-domain view, Viewer loads only that record, applies its documented
coordinate transformation, and requests the native Fourier sidecar. Long
spectra are peak-preserving reduced for drawing only after the full FFT.

| Route | Shows |
|---|---|
| `fourier`, `control_fourier` | the amplitude spectrum of every state, or of every input in its own coordinates |
| `spectrogram`, `control_spectrogram` | amplitude over time and frequency, for every state or input, log colours over 80 dB |
| `time_frequency` | one state, a page per window position: the series with the window shaded, the spectrogram with the window marked, and that window's spectrum |

In the windowed views the plot toolbar has *Shorter*, *Longer*, *Overlap -*, *Overlap +*, the window
shape and, in `time_frequency`, *Next state*; its frame controls pan the window back and forth or play it. In the Viewer
CLI and in `viewer_figure` jobs the same settings are `--window-length` (archive time units), `--overlap`, `--window`,
`--component` and `--page`. Above 120 positions `time_frequency` shows every n-th; a `--start`/`--stop` window brings the
others. Without a length, eight periods of the dominant frequency are used.

```powershell
DynSysLabViewerCli render --source RUN.npz --view spectrogram --window-length 4 --overlap 0.9 --window gaussian --output s.png
DynSysLabViewerCli render --source RUN.npz --view time_frequency --window-length 4 --page 12 --output window.png
DynSysLabViewerCli animate --source RUN.npz --view time_frequency --window-length 4 --output pan.html
```

The compiled CLI gives the numbers as `dynsyslab.fourier/v1` JSON (amplitudes per bin; frames x bins with `times` when
windowed; `--at t` moves the window to t and gives that one):

```powershell
dynsyslab-cli fourier trajectory.npz --component 0 --window hann
dynsyslab-cli fourier trajectory.npz --component 1 --keep-mean --two-sided
dynsyslab-cli fourier trajectory.npz --window-length 4 --overlap 0.9
dynsyslab-cli fourier trajectory.npz --window-length 4 --at 12.5
```

The command is read-only and requires no Python interpreter.

## Performance invariants

- No Fourier work occurs in a numerical RHS or solver output callback.
- Solver-to-TimeSeries access is zero-copy.
- Archive output adds no sample copy before NPZ encoding.
- Catalog startup reads no trajectory arrays.
- Explicit Fourier work is O(N log N), not a bounded O(N^2) DFT.
- Display decimation never changes the transform used for spectral analysis.
- Derived Fourier arrays never increase primary archive size.

Focused native tests cover arbitrary-length transforms, amplitude/frequency
accuracy, windowed transforms and their inverses, sliding windows, cache behavior, nonuniform-grid rejection, zero-copy views, archive
round trips, solver publication, Viewer route ordering, and catalog discovery.
