$$
\ddot{x} - \mu\left(1 - x^{2}\right)\dot{x} + x = u(t)
$$

# State space
$$
\dot{x} = v
\dot{v} = \mu(1 - x^{2})v - x + u(t)
$$

# Derivation
Van der Pol modelled a resonant circuit with a triode that feeds energy back [@vanderpol1926]. In a parallel $LC$ circuit with an active element of characteristic $i = -a V + b V^{3}$, Kirchhoff's current law gives
$$
C\ddot{V} - \left(a - 3bV^{2}\right)\dot{V} + \frac{V}{L} = 0
$$
With time in $\sqrt{LC}$ and $x = V\sqrt{3b/a}$ this becomes the equation above. The cubic is the lowest-order symmetric characteristic with negative slope at the origin, which is what sustains the oscillation.

# Dimensionless group
$$
\mu = a\sqrt{\frac{L}{C}}
$$
the negative conductance in units of the circuit's admittance: the rate of energy supply per radian. It is also the inverse quality factor of the growing oscillation and, when large, the ratio of the slow to the fast time scale.

# Limit cycle
Liénard's theorem gives exactly one limit cycle for every $\mu > 0$, and it attracts every orbit except the origin.
- *Small* $\mu$: nearly a circle of radius 2 with period $2\pi(1 + \mu^{2}/16)$. Averaging gives $\dot{r} = \frac{\mu r}{2}(1 - r^{2}/4)$.
- *Large* $\mu$: relaxation oscillation. In the Liénard variable $y = x - x^{3}/3 - \dot{x}/\mu$ the flow follows the branches of the cubic slowly and jumps at its folds $x = \pm 1$. The period is
$$
T \approx (3 - 2\ln 2)\mu + 7.014\,\mu^{-1/3}
$$

# Linear rates and Koopman spectrum
At the origin $\lambda = \mu/2 \pm \sqrt{\mu^{2}/4 - 1}$, a repelling focus below $\mu = 2$ and a node above. The cycle has the Floquet exponent $\lambda_{1} \approx -\mu$ for small $\mu$, so the spectrum on its basin is the lattice $i n\omega + k\lambda_{1}$, with $\omega$ the cycle's frequency. The eigenfunction with eigenvalue $i\omega$ is the asymptotic phase, whose level sets are the isochrons; the one with $\lambda_{1}$ gives the isostables [@mauroy2013].

# Forcing
A periodic input locks the oscillator in tongues around rational frequency ratios. Cartwright and Littlewood [@cartwright1945] found, for large $\mu$, two stable subharmonics of different order and between them a set of orbits so complicated that it became the model for Smale's horseshoe.
