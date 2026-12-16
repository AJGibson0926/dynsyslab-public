$$
\dot{x} = \sigma(y - x) + u(t)
\dot{y} = x(\rho - z) - y
\dot{z} = xy - \beta z
$$

# State space
$x$ is the amplitude of the convection roll's stream function, $y$ the temperature difference between rising and sinking fluid, $z$ the deviation of the vertical temperature profile from linear. All are dimensionless. Without input the equations are symmetric under $(x,y,z) \to (-x,-y,z)$.

# Derivation
A fluid layer of height $H$ is heated from below by the temperature difference $\Delta T$. Use the Boussinesq approximation (density varies in the buoyancy term only), two-dimensional rolls, and stress-free isothermal plates. Saltzman [@saltzman1962] expanded stream function and temperature in Fourier modes. Lorenz [@lorenz1963] kept the three that survived in the non-periodic solutions:
$$
\psi \propto x\sin(\pi a\xi)\sin(\pi\zeta)
T' \propto \sqrt{2}\,y\cos(\pi a\xi)\sin(\pi\zeta) - z\sin(2\pi\zeta)
$$
with $\xi$, $\zeta$ the horizontal and vertical coordinates over $H$ and $a$ the aspect ratio of the rolls. Interactions with higher harmonics are dropped. The truncation is faithful near the onset of convection, $\rho$ close to one. At $\rho = 28$ the equations are a dynamical system in their own right and not a model of the fluid.

# Dimensionless groups
- $\sigma = \nu/\kappa_{T}$, the Prandtl number: diffusion of momentum over diffusion of heat. Lorenz took 10; water has about 7.
- $\rho = \mathrm{Ra}/\mathrm{Ra}_{c}$, with the Rayleigh number $\mathrm{Ra} = g\alpha_{T}\Delta T H^{3}/(\nu\kappa_{T})$: buoyancy over the dissipation by viscosity and conduction. The critical value is $\mathrm{Ra}_{c} = \pi^{4}(1 + a^{2})^{3}/a^{2}$, at least $27\pi^{4}/4$, about 657.5.
- $\beta = 4/(1 + a^{2})$: geometry of the rolls, $8/3$ for the most unstable wavelength, $a^{2} = 1/2$.
- time is measured in $H^{2}/[\pi^{2}(1 + a^{2})\kappa_{T}]$, the thermal diffusion time of the roll.

# Structure
Volumes contract at the constant rate $\sigma + 1 + \beta$, 13.67 for the classical values, and all orbits enter a bounded ellipsoid. Equilibria are the origin (conduction) and, for $\rho > 1$, the two steady rolls
$$
C_{\pm} = \left(\pm\sqrt{\beta(\rho - 1)},\ \pm\sqrt{\beta(\rho - 1)},\ \rho - 1\right)
$$
At the origin $\lambda = -\beta$ and
$$
\lambda = -\frac{\sigma + 1}{2} \pm \frac{1}{2}\sqrt{(\sigma - 1)^{2} + 4\sigma\rho}
$$

# Bifurcations
For $\sigma = 10$, $\beta = 8/3$ and growing $\rho$ [@sparrow1982]:
- 1: pitchfork; convection starts. Below it the origin attracts everything.
- 13.926: homoclinic orbit of the origin; a horseshoe and transient chaos are born.
- 24.06: the chaotic set becomes an attractor and coexists with $C_{\pm}$.
- 24.74: $C_{\pm}$ lose stability in a subcritical Hopf bifurcation, $\rho_{H} = \sigma(\sigma + \beta + 3)/(\sigma - \beta - 1)$.
- far above: windows of stable periodic orbits.

# The attractor
At $\rho = 28$ the Lyapunov exponents are about 0.906, 0 and -14.57, and the Lyapunov dimension is 2.06. Tucker [@tucker2002] proved with interval arithmetic that the attractor exists, is singular-hyperbolic and carries an SRB measure. The flow is mixing [@luzzatto2005]: on the attractor the Koopman operator has no square-integrable eigenfunction except constants, and the rest of its spectrum is continuous.

# Exact eigenfunctions
For special parameters polynomials satisfy $\dot{\psi} = \lambda\psi$ [@kus1983], for example $x^{2} - 2\sigma z$ with $\lambda = -2\sigma$ when $\beta = 2\sigma$, and $y^{2} + z^{2}$ with $\lambda = -2$ when $\beta = 1$, $\rho = 0$.
