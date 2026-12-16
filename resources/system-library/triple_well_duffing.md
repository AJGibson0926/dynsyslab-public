$$
\ddot{x} + \delta\dot{x} + x(x^{2} - a^{2})(x^{2} - 1) = g\,u(t)
V(x) = \frac{x^{6}}{6} - \frac{(1 + a^{2})x^{4}}{4} + \frac{a^{2}x^{2}}{2}
$$

# State space
$$
\dot{x} = v
\dot{v} = -x^{5} + (1 + a^{2})x^{3} - a^{2}x - \delta v + g\,u(t)
$$

# Derivation
A symmetric potential expanded to sixth order has three free coefficients. Scaling length and time removes two and leaves the form above, with the outer wells at $x = \pm 1$ and one parameter, $0 < a < 1$, the position of the saddles. It is the unfolding of a symmetric tricritical point, and a single-mode model of buckled structures and oscillators with a cubic and a quintic restoring force [@chacon1995].

# Dimensionless groups
- $a$: position of the inner saddles relative to the outer wells. It decides which well is deepest: the outer wells lie at $V(\pm 1) = (3a^{2} - 1)/12$, so all three are equally deep at $a = 1/\sqrt{3}$.
- $\delta$: damping over the inverse time scale set by the quintic coefficient.
- amplitude and frequency of the drive in the same units.

# Equilibria and linear rates
- Centre well, $x = 0$: frequency $a$.
- Outer wells, $x = \pm 1$: frequency $\sqrt{2(1 - a^{2})}$.
- Saddles, $x = \pm a$: rates $\pm a\sqrt{2(1 - a^{2})}$ without damping, at the height $V(a) = a^{4}(3 - a^{2})/12$.

# Dynamics
Without damping and drive the phase plane contains a heteroclinic loop between the two saddles around the centre well, and a homoclinic loop around each outer well. Both kinds of connection break under damping and periodic drive, and each gives its own Melnikov threshold [@chacon1995]. There are then up to three competing attractors with interwoven basins. Unforced and damped, each well has its own basin and its own pair of principal Koopman eigenfunctions.
