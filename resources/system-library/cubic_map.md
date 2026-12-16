$$
x_{n+1} = a\,x_{n}^{3} + (1 - a)\,x_{n}
$$
The state is $x \in [-1, 1]$ and the coefficient is $a \in [0, 4]$.

# Derivation
It is the simplest map that is odd, $f(-x) = -f(x)$, so a symmetric system such as the undriven pendulum or the Duffing oscillator gives return maps of this kind. Skjolding and coauthors [@skjolding1983] described its bifurcations.

# Dynamics
- The critical points are at $x = \pm\sqrt{(a - 1)/(3a)}$.
- The origin loses stability at $a = 2$.
- Symmetric orbits break into pairs of mirror-image attractors before they double. Each member of the pair then cascades with Feigenbaum's constants.
- At $a = 4$ the map is the Chebyshev polynomial $4x^{3} - 3x$. Its density is $1/(\pi\sqrt{1 - x^{2}})$ and its entropy $\ln 3$ [@adler1964].
