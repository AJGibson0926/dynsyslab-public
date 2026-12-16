$$
\dot{x} = \mu + \eta x - x^{2} + u(t)
$$

# Derivation
The generic way in which equilibria appear or disappear under the change of one parameter. With one zero eigenvalue and no symmetry, the reduced equation on the centre manifold starts with a constant and a quadratic term [@kuznetsov2004]. The linear term $\eta x$ can be removed by the shift $x \to x + \eta/2$, which replaces $\mu$ by $\mu + \eta^{2}/4$; it is kept because with $\mu = 0$ it gives the transcritical bifurcation.

# Scaling
One combination controls everything:
$$
D = \mu + \frac{\eta^{2}}{4}
$$
With $x$ and $1/t$ in units of $\sqrt{|D|}$ only its sign remains.

# Equilibria
For $D > 0$, $x_{\pm} = \eta/2 \pm \sqrt{D}$ with the rates $-2\sqrt{D}$ (upper, stable) and $+2\sqrt{D}$ (lower, unstable). They meet at $D = 0$. Below, all orbits run to $-\infty$ in finite time.

# Exact solution
With $y = x - \eta/2$, between the equilibria and for $D < 0$ respectively:
$$
y = \sqrt{D}\tanh\left(\sqrt{D}\,t + c\right),\quad D > 0
y = -\sqrt{|D|}\tan\left(\sqrt{|D|}\,t + c\right),\quad D < 0
$$
For $D < 0$ the passage from $+\infty$ to $-\infty$ takes $\pi/\sqrt{|D|}$. Most of it is spent near $y = 0$, the *ghost* of the lost equilibrium. This square-root law gives the period near a saddle-node on a circle and the length of laminar phases in type-I intermittency [@strogatz2018].

# Koopman spectrum
$$
\psi = \frac{y - \sqrt{D}}{y + \sqrt{D}},\quad \lambda = -2\sqrt{D}
$$
It maps the basin of the stable state to a linear decay, and powers $\psi^{k}$ give the rest of the spectrum. The gap closes as $\sqrt{D}$, the critical slowing that is used as an early-warning signal.

# Use
Thresholds in lasers, optical and mechanical bistability, climate models, population collapse; the canonical test for continuation codes and for control near a point where a steady state vanishes.
