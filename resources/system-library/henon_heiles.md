$$
H = \frac{p_{1}^{2} + p_{2}^{2}}{2} + \frac{q_{1}^{2} + q_{2}^{2}}{2} + \lambda\left(q_{1}^{2}q_{2} - \frac{q_{2}^{3}}{3}\right)
$$

# State space
$$
\dot{q}_{1} = p_{1},\quad \dot{q}_{2} = p_{2}
\dot{p}_{1} = -q_{1} - 2\lambda q_{1}q_{2} + u(t)
\dot{p}_{2} = -q_{2} - \lambda\left(q_{1}^{2} - q_{2}^{2}\right)
$$

# Derivation
A star in an axisymmetric galaxy conserves energy and the axial angular momentum, which reduces the motion to two degrees of freedom in the meridian plane. The question was whether a *third integral* exists, as the observed velocity distribution suggested. Hénon and Heiles [@henonheiles1964] replaced the galactic potential by the simplest one that keeps the essentials: an isotropic oscillator with a cubic term of threefold symmetry. It is equally the expansion to third order of a three-particle Toda ring, which is integrable; the higher orders make the difference [@arnold2006].

# Scaling
Replacing $q$ by $q/\lambda$ gives $\lambda = 1$ and the energy $\lambda^{2}E$. This is the only parameter. The potential has saddles at distance $1/\lambda$ from the origin and height
$$
E_{\mathrm{esc}} = \frac{1}{6\lambda^{2}}
$$
Above it three channels open and orbits can escape to infinity.

# Dynamics
Surfaces of section show the transition from order to chaos with growing energy ($\lambda = 1$):
- $E = 1/12$: nearly all orbits lie on smooth curves, as if a third integral existed;
- $E = 1/8$: islands in a chaotic sea that covers about half of the section;
- $E = 1/6$: almost every orbit is chaotic.
KAM theory explains the tori at low energy even though no analytic second integral exists. The two linear frequencies are equal, so the Birkhoff normal form is resonant, 1:1, and its leading corrections come at second order in energy.

# Symmetry and special orbits
The dihedral group of the triangle maps orbits to orbits. On the three symmetry axes the motion is one-dimensional and solvable: along $q_{1} = 0$ it obeys $\ddot{q} = -q + \lambda q^{2}$, with elliptic functions as solutions.

# Koopman spectrum
$H$ has eigenvalue zero. Near the origin the linear modes are $p_{j} \pm iq_{j}$ with $\lambda = \pm i$, exact only without the cubic term. In chaotic regions continuous spectrum is expected; islands contribute bands of frequencies.
