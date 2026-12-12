# Riemann surfaces of inverse maps

`core/RiemannSurface.hpp` builds the surface of f⁻¹ for a holomorphic map f, pulls functions back onto it, lifts paths
and computes monodromy. The job kind `riemann_surface` writes the result as a grid-field archive that Viewer draws.

## The idea

The surface of f⁻¹ is the graph {(z, w) : w = f(z)}. The coordinate z covers it once, so the inverse is single valued
there, and a function g(z, w) is sampled on a grid of z with no branch cuts. The projection (z, w) → w is a covering of
the w-plane away from the critical values f(z), f′(z) = 0 (Forster, *Lectures on Riemann Surfaces*, 1981, §§1, 4, 5).

| To see the surface of | give `map` |
|---|---|
| √w | `z^2` |
| ∛w | `z^3` |
| log w | `exp(z)` |
| arcsin w | `sin(z)` |

`map` uses z and the imaginary unit i. `log` and noninteger powers take the principal branch, so f itself should be
single valued.

## Job

```json
{"schema": "dynsyslab.compute-job/v1", "kind": "riemann_surface", "label": "sqrt",
 "map": "z^2", "function": "z",
 "chart": {"type": "polar", "lower": [0, -3.14159265359], "upper": [1.4, 3.14159265359], "points": [41, 161]},
 "height": "im_z", "loops": [{"centre": [0, 0], "radius": 1}]}
```

- `function`: g(z, w), the pulled-back function; its phase colours the surface (Wegert, *Visual Complex Functions*,
  2012). For h(w), write it in `w`.
- `chart`: the part of the z-plane; `cartesian` bounds are (Re z, Im z), `polar` bounds are (|z|, arg z).
- `height`: `re_z` or `im_z`, the third coordinate over the w-plane. The drawing is in three real dimensions of a
  surface that lives in four, so sheets can cross in the picture without meeting.
- `loops`: each loop is lifted from every preimage of its base point; the permutation of preimages is recorded
  (−1: the lift leaves the chart). Lifting is predictor-corrector continuation (Allgower & Georg, 2003).
- `segments`: lifts of segments of the w-plane.

Run it, then draw it with a `viewer_figure` job (`"view": "domain_field"`, figure 0 the surface, figure 1 the z-plane).
Examples: `examples/native/experiments/riemann-surfaces/`.

## Dessins d'enfants

A Belyi map has no critical values other than 0, 1 and ∞ (Belyi, *Math. USSR Izv.* 14, 1980). The preimage of [0, 1] is
then a graph drawn on the surface, Grothendieck's *dessin d'enfant* (*Esquisse d'un programme*, 1984). Give the segment
`[[0,0],[1,0]]`; `dessin.json` uses f(z) = 3125 z³(1−z)²/108, a tree with five edges. The code does not check that a map
is a Belyi map; the archive lists the critical values so you can.

## Limits

- One complex variable, and surfaces of inverses of single-valued maps only: not general algebraic curves P(z, w) = 0.
- Preimages and critical points are found numerically inside the chart.
- Lifted paths are drawn over the surface, without hidden-line removal.
