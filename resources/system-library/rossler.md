$$
\dot{x} = -y - z + u(t)
\dot{y} = x + ay
\dot{z} = b + z(x - c)
$$

# Derivation
Rössler [@rossler1976] built the system geometrically, not from physics. In the plane $z = 0$ the first two equations are an unstable focus with growth rate $a/2$. The third variable is a switch: for $x < c$ it stays near zero, for $x > c$ it grows exponentially and, through $-z$ in the first equation, throws the orbit back towards the centre. Stretching by the spiral and one fold by the switch are enough for chaos in a flow. Only one term, $zx$, is nonlinear.

# Parameters
All quantities are dimensionless; time is measured so that the fast rotation has an angular frequency close to one.
- $a$: twice the growth rate of the spiral per radian.
- $b$: the small drift that keeps $z$ positive.
- $c$: threshold of the switch, and so the size of the attractor.
The original choice is $a = b = 0.2$, $c = 5.7$.

# Equilibria
$$
x_{\pm} = \frac{c \pm \sqrt{c^{2} - 4ab}}{2},\quad y_{\pm} = -\frac{x_{\pm}}{a},\quad z_{\pm} = \frac{x_{\pm}}{a}
$$
They exist for $c^{2} > 4ab$. The inner one, near the origin, is a saddle-focus with a two-dimensional unstable spiral; the outer one lies beyond the attractor.

# Dynamics
For growing $c$ with $a = b = 0.2$ a limit cycle period-doubles into chaos in the Feigenbaum sequence, followed by band merging and periodic windows. At $c = 5.7$ the Lyapunov exponents are about 0.07, 0 and -5.4, so the attractor is nearly two-dimensional and its return map is close to a one-dimensional unimodal map. With larger $a$ the rotation becomes non-monotonic, the *funnel* regime.

# Koopman spectrum
The rotation in the plane is almost uniform (phase-coherent chaos). Power spectra show sharp lines near the rotation frequency on a continuous background, and DMD finds eigenvalues very close to the imaginary axis that can be narrow resonances and not true eigenvalues; check their residuals. Text: [@strogatz2018].
