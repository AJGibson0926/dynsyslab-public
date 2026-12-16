$$
\frac{\partial u}{\partial t} = \kappa\frac{\partial^{2}u}{\partial x^{2}} - c\,u
$$

# State space
The field $u(x,t)$ on an interval of length $L$, with periodic, zero-flux or zero-value ends. The solver uses the second-order difference on a uniform mesh, so the state is the vector of nodal values:
$$
\dot{u}_{j} = \kappa\frac{u_{j+1} - 2u_{j} + u_{j-1}}{\Delta x^{2}} - c\,u_{j}
$$

# Derivation
Conservation of energy in a rod, $\rho c_{p}\,\partial T/\partial t = -\partial q/\partial x$, with Fourier's law for the flux, $q = -k\,\partial T/\partial x$, gives the equation with the diffusivity $\kappa = k/(\rho c_{p})$. Constant material properties, no sources and a uniform cross-section are assumed. The decay term is Newton cooling through the side. Einstein [@einstein1905] obtained the same equation for the density of Brownian particles, with $\kappa = \langle\Delta x^{2}\rangle/(2\Delta t)$.

# Dimensionless groups
- $\mathrm{Fo} = \kappa t/L^{2}$, the Fourier number: elapsed time over diffusion time.
- $c L^{2}/\kappa$: cooling through the side over conduction along the rod, the square of the fin parameter.
- $\kappa\Delta t/\Delta x^{2}$: mesh Fourier number. Explicit Euler needs a value of at most 1/2.

# Solution
$$
u(x,t) = \sum_{k}a_{k}\phi_{k}(x)e^{-(\kappa q_{k}^{2} + c)t}
$$
with $q_{k} = \pi k/L$ and sine modes for zero-value ends, cosine modes for zero flux, and $q_{k} = 2\pi k/L$ for a ring. On the infinite line the solution is the convolution with a Gaussian of variance $2\kappa t$. Short waves decay fastest, so solutions become smooth at once, a maximum principle holds, and the backward problem is ill-posed [@evans2010].

# Koopman spectrum
The flow is linear, so the projections $\psi_{k} = \int u\phi_{k}dx$ are eigenfunctions with $\lambda_{k} = -\kappa q_{k}^{2} - c$, and products of them give all sums. On the mesh the exact eigenvalues are
$$
\lambda_{k} = -\frac{4\kappa}{\Delta x^{2}}\sin^{2}\frac{q_{k}\Delta x}{2} - c
$$
smaller in magnitude than those of the continuum at short waves. DMD should be compared with these.
