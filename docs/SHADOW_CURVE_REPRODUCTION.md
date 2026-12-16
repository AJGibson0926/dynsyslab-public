# Reproducing the Ross–Odell–Cremer shadow curves

An orbit diagram shows late iterates from specified starts. The paper's
periodic-point diagrams include repelling cycles. A Q-curve is an image of a
critical point after a fixed number of iterates, plotted over the parameter.
The negative-sine map has two critical points and two families, Q and K.
[Read the paper](https://abacus.bates.edu/~sross/Shadow%20Curves%2047022900.pdf).

## Generate all 18 panels

Build the native CLI, then run the Python driver with NumPy, SciPy, and
Matplotlib installed.

```powershell
python tools/reproduce_shadow_curves.py --cli build/bin/dynsyslab-cli.exe --output build/shadow-curves
```

Use the actual path to your CLI binary. The output contains a PNG for each
paper figure, the exact native queries, the computed landmarks, and a
reproduction manifest. Limits read from the printed axes are approximate.

| Figures | Computation |
| --- | --- |
| 1–4 | Myrberg critical orbit, periodic points through order 12, and Q-curves |
| 5–10 | Period-five saddle-node, its critical images, and its period doubling |
| 11 | Slopes at a Misiurewicz crossing |
| 12–16 | Negative-sine periodic points, both critical orbits, the pitchfork, and Q/K curves |
| 17–18 | Attracting and repelling periodic points and a close view with Q3 and Q5 |

The native solver partitions an iterate into monotone intervals using
critical preimages. On an increasing interval it also brackets where the
derivative equals one. This separates close roots on either side of a
saddle-node. Candidate roots are checked against proper divisors of the
period. A signed multiplier with absolute value less than one identifies an
attracting cycle. Adjacent parameter columns link where the displacement
agrees with the local branch tangent.

## Numerical checks

| Feature | Parameter | State |
| --- | ---: | ---: |
| Myrberg period-5 saddle-node | −1.6243969892 | −0.5997918285 |
| Myrberg period-5 superstable cycle, Q3 | −1.6254137251 | −0.5920275169 |
| Myrberg period-5 flip | −1.6284357506 | −0.5853081414 |
| Myrberg period-10 superstable cycle, Q3 and Q8 | −1.6294325004 | −0.5775406840, −0.5940877345 |
| Myrberg Misiurewicz crossing, Q4 | −1.8392867552 | −1.5436890127 |
| Negative-sine period-2 pitchfork | −2.2618263341 | ±2.0287578381 |
| Negative-sine separate Q and K tangencies | −2.4433226863 | ±π/2 |

At the Misiurewicz crossing the period-2 branch has slope 0.47906991.
The Q4 and Q6 slopes are −6.90498706 and 25.26843475. Successive slopes in
that Q family follow `D_next = −3.35714702 D + 2.08737803`.
The periodic-branch slope is the fixed point of this affine recurrence.

At `c = −2`, the coordinate `x = 2 cos θ` makes the quadratic map an angle
doubling map. The native solver matched its prime-period point counts
through order 9 and recovered all 12 crossings of `f⁵(x) = x` at the
period-five superstable parameter. The negative-sine Q and K curves agreed
with independent iteration from both critical points.

## Driven pendulum

The pendulum's stroboscopic return is two-dimensional. Its scalar reduction
fits a local projection of one trajectory and holds back the last third
for validation. A tangent propagated through the full pendulum variational
equations locates a turning point in that projection. The Q overlay
integrates the full flow from the reconstructed turning-point state and
stops where held-out samples, nearby seeds, or tighter integration disagree.
[Run the pendulum workflow](PARAMETER_SWEEPS.md#overlay-critical-or-periodic-curves).

The two windows use different scalar projections. Near driving amplitude
1.083, the velocity coefficient is -0.8. Near 1.261, use `--mix 0` to
project onto angle alone. Validate the projection on each window before
following its critical images across the parameter range.

For the archived slice with damping 0.75 and angular drive frequency
1 rad/s, halving the parameter stride and refining the turning points
increased validated coverage from 148 to 292 parameter values across two
chaotic windows. The 95th-percentile change between adjacent plotted
samples fell from 0.0351 to 0.0238 rad in the first window and from
0.0247 to 0.0226 rad in the second. Median held-out angle errors were
0.00264 and 0.01996 rad after refinement. The overlay leaves gaps where
the scalar return or critical itinerary failed validation.
