$$
x_{n+1} = \operatorname{sign}(x_{n})\,(a\,\lvert x_{n}\rvert^{\nu} - 1)
$$
The state is $x \in [-1, 1]$. The height is $a \in [0, 2]$ and the exponent at the discontinuity is $\nu$.

# Derivation
Lorenz [@lorenz1963] plotted each maximum of $z$ against the one before and found a cusp-shaped map. Guckenheimer and Williams [@guckenheimer1979] reduced the flow near its attractor to a map of this kind: orbits near the stable manifold of the origin leave on one side or the other, so the map jumps at $x = 0$.

# Dynamics
- At $a = 2$ both branches increase and cover $[-1, 1]$.
- $\nu < 1$: the slope is unbounded at the jump. This is the expanding, or geometric, Lorenz attractor.
- $\nu > 1$: the slope vanishes at the jump. This is Rovella's contracting Lorenz attractor, chaotic for a positive-measure set of parameters [@rovella1993].
