# Drawing a cluster of initial conditions

A cluster can be drawn on the Solver's initial-condition board: a curve in the plane of two states, and a probability law that says
how its points are spread along the curve.

## In the Solver

Two rows of toggles stand above the plots, one choice in each:

| Row | Choices |
|---|---|
| Shape | line, circle, ellipse, star |
| Law along the curve | uniform, Gaussian, exponential, triangular |

**Points** beside them is the number of trajectories the cluster gets. **+ Cluster** stays pressed while one is drawn. Nothing is added
before the last click, and Escape, or **+ Cluster** again, leaves the drawing at any stage.

| Stage | The mouse | A click |
|---|---|---|
| Centre | | puts the centre down |
| Shape | the distance and direction from the centre size and turn the curve; Shift aligns it with the nearest axis; the wheel changes an ellipse's width | fixes the curve |
| Place | the plot tilts, its plane becomes the floor, and the density stands above the curve; the mean, start or peak follows the pointer | fixes it; a uniform law ends here |
| Spread | the distance from there along the curve is the standard deviation, the decay length (with its direction) or the half width | adds the cluster |

Another shape can be chosen at any stage. Another law during the last two starts again at Place.

Delete removes the selected cluster or trajectory, and **Add trajectory** in the right-click menu of a drawn cluster draws one more point from its law. Moving
points by hand afterwards keeps the cluster and its size, and forgets the curve.

## The curve and the law

`native/include/dynsyslab/core/CurveDistribution.hpp` holds both, and the preview and the solve use the same object.

- **Plot units.** Arc length is measured in the units `unit` = (a, b): the state is center + (a u, b v). The board chooses them
  so that a circle looks round in the plot it was drawn in, with a b = 1.
- **Shapes.** `size` is the half length of a line, the radius of a circle or of a star's outer tips, and an ellipse's long half axis;
  `aspect` is the short one over the long one. `angle` turns the curve. The star is the pentagram's outline.
- **Laws.** `mean` is a place along the curve from 0 to 1, starting at the pointer's end and going anticlockwise (a line starts at
  its far end). `spread` is in units of `size`.
  - On a closed curve the laws are wrapped around it (Mardia and Jupp 2000, *Directional Statistics*, section 3.5).
  - On a line they are cut off at its ends and scaled up to make up for it.
  - The density always integrates to 1 over the curve, so a narrower law is a higher one.
- **Samples** are the inverse of the cumulative law at the uniform numbers of a seeded generator (Devroye 1986, *Non-Uniform
  Random Variate Generation*, section II.2), so a seed gives the same points on every machine, and n + 1 points begin with the same n.

## In a job

The mode is `curve`, for the whole block or for one entry of `cluster_specs`:

```json
{"mode": "curve", "shape": "circle", "states": [0, 1], "center": [1, 0], "size": 0.4, "angle": 0,
 "unit": [1, 1], "distribution": "gaussian", "mean": 0.25, "spread": 0.5, "seed": 7}
```

`center` covers every state; those outside the plane are the same for all points. `mean` and `spread` are not used by `uniform`.

Clusters may differ in size: `cluster_sizes` lists one positive whole number per cluster, adding up to `count`. Without it they are as
equal as they can be. Each cluster holds consecutive trajectories.

```powershell
dynsyslab-cli generate-ics job.json
```

writes the states such a job starts from. `workflow/CurveCluster.hpp` reads and writes the block, and adds and removes clusters and
trajectories in it.

A drawn cluster's states are also written out in `values`, with the system's other trajectories, so the job does not depend on
how the others were generated.

## Where it is

| Part | File |
|---|---|
| Curve, law, sampling | `native/src/CurveDistribution.cpp` |
| Job block and its edits | `workflow/native/src/CurveCluster.cpp` |
| Stages of the mouse, previews | `viewer/native/src/ClusterSketch.cpp`, hosted by `PointBoard.cpp` |
| Icons, count, hints | `compute_workbench/native/src/ClusterToolStrip.cpp`, `SolverPanelClusters.cpp` |
