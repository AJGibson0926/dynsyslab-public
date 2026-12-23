# The period of the undamped bubble grows with its energy

`bubble_twist` proves, with interval arithmetic, that larger free oscillations of an inviscid gas bubble are slower. This is the
twist condition of its period map: orbits next to each other drift apart in phase, so on every energy band the Koopman spectrum is
continuous and no eigenfunction other than a function of the energy extends across the band.

## Statement

In units where the rest radius and the net ambient pressure are 1,

$$
r\ddot r+\tfrac32\dot r^2=(1+c)\,r^{-3\kappa}-1-\frac{c}{r},\qquad c=\frac{2\sigma}{R_0\,(p_\infty-p_v)} .
$$

With $q=\tfrac25 r^{5/2}$ this is a particle in a potential, $\ddot q=-V'(q)$. Write $V(X(u))=u^2/2$. The orbit of energy $h^2/2$ has the
period (Urabe 1961)

$$
T(h)=2\int_{-\pi/2}^{\pi/2}X'(h\sin\varphi)\,d\varphi ,
$$

so $T'(h)>0$ whenever $D(u)=X''(u)-X''(-u)>0$ for all $u>0$.

## Method

| Region | What is checked |
|---|---|
| near rest | $X'''>0$, from a Taylor polynomial of order 12 with an enclosed remainder |
| middle | $D>0$ on boxes of the larger radius, each with an enclosure of its equal-energy partner; undecided boxes are halved |
| beyond `reach` | one inequality between the leading powers of both radii |

Every step uses outward-rounded intervals (Moore, Kearfott & Cloud 2009). `exp` and `log` are widened by four units in the last
place, which assumes that the C library is at least that accurate. A failure means "not decided", never "false".

## Use

```powershell
dynsyslab-cli analytic examples/native/bubble-twist-query.json
```

`kappa` and `c` may be fractions in quotation marks (`"4/3"`), which are enclosed exactly. Instead of `c`, give `surface_tension`,
`radius` and `pressure` (ambient less vapour) in SI units. Optional: `centre`, `reach`, `boxes` (defaults in
`resources/settings/job-defaults.json`) and `threads`. One bubble takes a few seconds. The core API is
`certifyBubbleTwist` in `dynsyslab/core/BubbleTwist.hpp`.

## References

- M. Urabe, "Potential forces which yield periodic motions of a fixed period", J. Math. Mech. 10(4) (1961) 569-578.
- M. S. Plesset and A. Prosperetti, "Bubble dynamics and cavitation", Annu. Rev. Fluid Mech. 9 (1977) 145-185.
- R. E. Moore, R. B. Kearfott and M. J. Cloud, Introduction to Interval Analysis, SIAM (2009).
