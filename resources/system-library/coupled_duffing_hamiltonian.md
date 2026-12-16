$$
H = \sum_{i=1}^{2}\left(\frac{p_{i}^{2}}{2} + \frac{\omega_{i}^{2}q_{i}^{2}}{2} + \frac{\beta_{i}q_{i}^{4}}{4}\right) + \varepsilon q_{1}^{2}q_{2}^{2}
$$

# State space
$$
\dot{q}_{1} = p_{1},\quad \dot{q}_{2} = p_{2}
\dot{p}_{1} = -\omega_{1}^{2}q_{1} - \beta_{1}q_{1}^{3} - 2\varepsilon q_{1}q_{2}^{2} - d p_{1} + g\,u(t)
\dot{p}_{2} = -\omega_{2}^{2}q_{2} - \beta_{2}q_{2}^{3} - 2\varepsilon q_{1}^{2}q_{2} - d p_{2}
$$

# Derivation
The general potential of two modes that is even in each coordinate, to fourth order. It appears when a nonlinear structure (a plate, a string vibrating in two planes, a pair of micromechanical modes) is projected on two modes: $\beta_{i}$ is the self-stiffening and $\varepsilon$ the mutual one, the dispersive or cross-Kerr coupling.

# Dimensionless groups
With time in $1/\omega_{1}$ and length in $\omega_{1}/\sqrt{\beta_{1}}$:
- $\omega_{2}/\omega_{1}$: frequency ratio. The default $\sqrt{2}$ is far from low-order resonance.
- $\beta_{2}/\beta_{1}$ and $\varepsilon/\beta_{1}$: relative self and mutual stiffness.
- $E\beta_{1}/\omega_{1}^{4}$: energy over the scale at which the quartic term equals the quadratic one.

# Integrable cases
- $\varepsilon = 0$: two separate Duffing oscillators, with Jacobi functions as solutions.
- $\omega_{1} = \omega_{2}$, $\beta_{1} = \beta_{2} = \beta$, $\varepsilon = \beta/2$: rotational symmetry; angular momentum is conserved.
- the same with $\varepsilon = 3\beta/2$: separable in $(q_{1} \pm q_{2})/\sqrt{2}$.

# Dynamics
For small $\varepsilon$ most tori survive with slightly changed frequencies (KAM), since both frequencies vary with amplitude. Near resonances $n_{1}\Omega_{1} = n_{2}\Omega_{2}$ they break into island chains with thin chaotic layers, which overlap as energy or coupling grows [@arnold2006]. In two degrees of freedom the surviving tori still separate the energy surface, so chaotic orbits remain confined between them; there is no Arnold diffusion.

# Koopman spectrum
At $\varepsilon = 0$ the component energies $H_{1}$, $H_{2}$ have eigenvalue zero and the angles give $e^{i(n_{1}\varphi_{1} + n_{2}\varphi_{2})}$ on each torus [@mezic2020]. With coupling only $H$ remains exact; the $H_{i}$ become slow observables that exchange energy.
