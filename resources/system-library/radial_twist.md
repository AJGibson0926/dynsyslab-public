$$
H = \omega I + \frac{\alpha I^{2}}{2},\quad I = \frac{q^{2} + p^{2}}{2}
\dot{q} = \Omega(I)p,\quad \dot{p} = -\Omega(I)q + u(t),\quad \Omega(I) = \omega + \alpha I
$$

# Derivation
It is the Birkhoff normal form, truncated at second order in the action, of a generic one-degree-of-freedom Hamiltonian at an elliptic equilibrium [@arnold1989]. The coefficient $\alpha$, the *twist*, measures how the frequency changes with amplitude. It is the condition $\partial\Omega/\partial I \ne 0$ that the KAM and Poincaré-Birkhoff theorems require [@moser2001]. The same Hamiltonian is the classical limit of a Kerr-nonlinear resonator.

# Solution
$$
I(t) = I_{0},\quad \theta(t) = \theta_{0} + \Omega(I_{0})t,\quad \theta = \operatorname{atan2}(-p,q)
$$

# Scaling
Time in $1/\omega$ and action in $\omega/\alpha$ remove both parameters. The number that remains, $\alpha I_{0}/\omega$, is the relative frequency shift of an orbit.

# Shear and mixing
Neighbouring circles rotate at different rates, so a cloud of initial conditions is wound into a spiral whose arms get thinner as $1/(\alpha t)$. Averages of smooth observables converge although no trajectory does: *phase mixing*, without dissipation or chaos.

# Koopman spectrum
For every integer $n$ the operator on functions $f(I)e^{in\theta}$ is multiplication by $in\Omega(I)$. Its spectrum is therefore continuous for $n \ne 0$, with the generalized eigenfunctions $e^{in\theta}\delta(I - I_{0})$, and the eigenvalue zero belongs to all functions of $I$ [@mezic2020]. It is the simplest system in which DMD eigenvalues cannot converge to isolated points: they fill the band $n[\omega,\omega + \alpha I_{\mathrm{max}}]$ of the sampled region.
