# Drawing large bifurcation diagrams

How the Viewer draws a sweep diagram with hundreds of millions of samples, why the earlier renderer was slow, and how to
measure it. Colour modes and overlays are in [SWEEP_COLOURING.md](SWEEP_COLOURING.md).

The reference diagram is the driven pendulum composite: 418,689,665 samples of about 421,000 orbits in 5,375 archives.

## Audit of the earlier renderer (0.13.0)

Measured with `dynsyslab_sweep_zoom_benchmark` (below) at 1900 x 1050 on an i7-1260U. "Nothing new" is the longest time
without a visible improvement after a view change.

| Weak point | Effect |
|---|---|
| One k-d tree file per chunk, 132 bytes per sample: 54 GB for this diagram, with a 12 GB limit | Trees were evicted and rebuilt in every session. The first zoom into a region decoded archives, sorted points and wrote files on the drawing thread. |
| Every view change cancelled all work, waited 90 ms, then ran passes at 1/3, 2/3 and full resolution, each from the beginning | Blocky pictures; the last and longest pass showed nothing until it ended. |
| One drawing thread for any view but the fitted one | Four to six processor cores idle. |
| A traversal visited every sample in the view before the first picture | 45 to 60 s of nothing new in dense regions. |
| Per sample: an indirect call, three floats for each of five colour modes on four pixels; per node: a file mapping | Most of the time went to memory traffic rather than drawing. |
| Text laid out by GDI+ in every frame, a new 8 MB surface per paint copied twice, scalar blending | 30 ms per paint on an idle computer, 60 ms and more while samples were drawn. |
| Loading built the complete fitted picture before the diagram could be used | Minutes before the first useful zoom after new data. |

## Design

**A picture needs a sample of the samples.** A pixel column of a chaotic region holds 10^4 to 10^6 samples, and the
colour of a pixel depends on their density. A few orbits estimate it. The renderer therefore takes whole orbits in a
low-discrepancy order and shows the estimate at once, as online aggregation does for database queries
(Hellerstein, Haas and Wang, 1997, [Online aggregation](https://doi.org/10.1145/253260.253291)). Periodic orbits are
exact after their first few hundred samples, so curves and windows are sharp in the first frame.

`SweepSamples` keeps a display copy of each chunk in columns.

- The parameter and the number of samples of every orbit come from the chunk's metadata. Opening a diagram reads no
  sample, and a chunk is read when a view first needs it or when the computer is idle.
- A value takes six bytes: 48-bit fixed point over the chunk's range, in a 32-bit and a 16-bit plane. The second plane is
  read only for zooms that need it. Angles use one period as their range, so wrapping is integer overflow.
- Columns live in memory-mapped 256 MB segments in the temporary directory (`viewer_compute_archive/sweep-samples-v1`,
  at most 6 GB, and never leaving less than 4 GB free). Without room they stay in memory. They are a cache: archives are
  never changed, and a checksum written last protects against interrupted writes.

`SweepRefiner` draws a view as a series of frames, always at full resolution.

- The orbits of the view are found by bisection in a list sorted by the parameter and assigned to pixel columns.
- The first pass takes 256 samples of one orbit per column. Later passes bring every column to 1, 2, 4, ... orbits, in
  golden-section order (Niederreiter, 1992, *Random Number Generation and Quasi-Monte Carlo Methods*, SIAM,
  [doi:10.1137/1.9781611970081](https://doi.org/10.1137/1.9781611970081)). Each sample is read once; no pass starts over.
- Each column is a histogram of half-pixel bins per colour, scaled by total over visited samples. Orbits and bins are
  spread over the nearest two pixels, so evenly spaced orbits leave no stripes.
- A new view starts from the pictures at hand: the last one drawn from samples, the one on screen, and the home view.
  They count as samples already seen. A picture that has to be enlarged fades after a few orbits.
- When every sample of a column has been read, nothing estimated or carried over is left in it. The settled picture and
  its point count are those of drawing all samples.

`SweepRasterWorker` schedules the frames.

- The newest view wins at once. The first frame is due after about 5 ms of drawing, then every 16 to 60 ms.
- Drawing uses half the processors, at most six, at a priority below the window's own thread. Work nobody waits for
  (reading further chunks, the saved overview) runs lower still.
- The last settled views are kept, so Reset and Back appear immediately.
- A zoomed view is drawn with a quarter of its size to spare on every side (less above 4.2 million pixels). A drag moves that
  picture; it is drawn again around the view near its edge and when the drag ends. A pan along the parameter moves the drawn
  columns with their samples; along the value axis, the drawn rows stand until their columns are read again
  (`SweepPanBuffer.cpp`, `SweepRefiner::carry`). The number of points in view leaves out the margin.
- The home view is shown from the saved overview until its own picture is complete.

Painting copies cached label images, writes the background and blends samples four pixels at a time, and reuses one
surface per window.

Limits: the raster has at most 4.2 million pixels (2560 x 1600) and is scaled on larger windows. Several pictures of
16 bytes per pixel are kept, about 30 MB each for a full HD window. Address colours vary from sample to sample and take about
three times longer than the other modes.

## Measurements

`dynsyslab_sweep_zoom_benchmark <status.json> [view] [capture folder]` performs wheel bursts, pans, box zooms and Reset
on a real diagram as the window does, compares every painted frame with the settled one, and writes captures. Build the
target explicitly; it is not part of the tests.

Milliseconds after the gesture ended, earlier renderer and this one. The earlier one was stopped after 60 s per view
("> 60,000": not finished).

| Gesture | Samples in view | First improvement, before | now | Settled, before | now |
|---|---:|---:|---:|---:|---:|
| 8 wheel notches in from home | 109 M | > 60,000 | 56 | > 60,000 | 580 |
| 8 more | 6.9 M | > 60,000 | 87 | > 60,000 | 221 |
| pan, dense | 7.0 M | 50,160 | 75 | > 60,000 | 189 |
| 6 notches out | 57 M | > 60,000 | 90 | > 60,000 | 759 |
| box, 1.10 to 1.14 | 50 M | 45,738 | 105 | > 60,000 | 157 |
| pan, chaotic | 52 M | 7,811 | 79 | 28,257 | 79 |
| box, cascade | 16 M | 14,152 | 82 | 29,157 | 132 |
| value axis only | 40 M | 53,828 | 62 | > 60,000 | 488 |

A random walk of 200 gestures over views of 1 to 198 million samples (median 17 million): first new picture after 30 ms
(median) and 84 ms (longest); settled after 39 ms (median), 333 ms (99th percentile) and 577 ms (longest). Twenty settled
pictures were identical to those a new plot drew of the same views. One paint takes 2.6 ms when nothing is being drawn
(30 ms before) and about 21 ms during a gesture, up to 12 ms of which waits for a new picture. Private memory was 636 MB.

In a region no session has read before, the first picture came after 188 ms and the settled one after 2.0 s (48 million
samples). Reading the whole diagram once took 16 s in the background. After opening the diagram, the saved overview stands
in for about 5 s while the orbit list loads; zooming then enlarges that picture.

The first session after installing this version reads the archives once. It starts with the region on screen.

## Colour labels, cache and the Λ strip

The colour modes other than Sweep need the label sidecars (`sweep_labels`) and the ergodic sidecars (`sweep_ergodic`). On the
448-million-sample pendulum sweep reading them and partitioning the orbits took 197 s cold and 128 s warm, and until then the
Viewer held only the startup frame (one mode, no curves). Now:

- the startup frame already carries the curve files (Q, P, K buttons), and the toolbar shows the other colour modes greyed
  ("Colour labels are being read") until they arrive; a mode whose raster is not yet available draws the pixels of the one that
  is, never a blank plot;
- the result of the colour pass is cached in `%LOCALAPPDATA%\DynSysLab\Viewer\sweep-colours-v1\` (`core/SweepColourData.hpp`: `sweepColourSignature`, `readSweepColourCache`, `writeSweepColourCache`; the Viewer only maps the categories to colours), keyed by the
  archive root and a signature of the orbit set and the sidecar modification times; a second load takes seconds;
- the ergodic lookup is a hash map per sidecar instead of a linear scan;
- the Workbench Bifurcations tab loads in two stages (startup frame, then the full payload).

The **Λ button** (after Q, P, K) splits the workspace: two thirds diagram, one third the largest Lyapunov exponent per drive period
of every labelled orbit (envelope, mean and the λ = 0 line) against the same parameter. Both plots read one `view_`, so
zooming or panning either moves the other. For a periodic orbit the exponent is ln|z|/p from its Floquet multiplier z
(Eckmann and Ruelle 1985); chaotic orbits store the Benettin et al. (1980) estimate. Orbits without a label are counted in the
strip; clicking the note submits the existing `sweep_labels` jobs at the lowest priority and the strip fills in through the live
reload as they finish.
