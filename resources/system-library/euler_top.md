$$
\dot{M} = M\times\Omega - d M + (0,0,g\,u(t))
\Omega_{i} = \frac{M_{i}}{I_{i}},\quad I_{1} < I_{2} < I_{3}
$$

# State space
Angular momentum in the body frame:
$$
\dot{M}_{1} = \left(\frac{1}{I_{3}} - \frac{1}{I_{2}}\right)M_{2}M_{3}
\dot{M}_{2} = \left(\frac{1}{I_{1}} - \frac{1}{I_{3}}\right)M_{3}M_{1}
\dot{M}_{3} = \left(\frac{1}{I_{2}} - \frac{1}{I_{1}}\right)M_{1}M_{2}
$$

# Derivation
Without torque the angular momentum is constant in space. Seen from axes fixed in the body, which rotate with $\Omega$, a constant vector changes at the rate $-\Omega\times M$: this is the equation. The axes are the principal axes of inertia. It is also the Lie-Poisson equation on the dual of so(3) and the reduced geodesic flow of a left-invariant metric on SO(3) [@arnold1989]. Attitude is not part of the state and follows by a further integration.

# Invariants
$$
2H = \frac{M_{1}^{2}}{I_{1}} + \frac{M_{2}^{2}}{I_{2}} + \frac{M_{3}^{2}}{I_{3}},\quad C = |M|^{2}
$$
Orbits are intersections of the energy ellipsoid with the sphere $C$. The second, $C$, is a Casimir function: it is conserved for every Hamiltonian.

# Dimensionless groups
Scale $M$ by $|M|$ and time by $I_{2}/|M|$. What remains is the shape, $I_{1}/I_{2}$ and $I_{3}/I_{2}$, and the energy $2HI_{2}/|M|^{2}$, which equals one on the separatrix. Real bodies satisfy $I_{3} \le I_{1} + I_{2}$.

# Solution and stability
The components are Jacobi elliptic functions cn, sn, dn of time. Rotation about the axes of least and greatest inertia is stable. About the middle axis it is a saddle with rates
$$
\lambda = \pm|M|\sqrt{\left(\frac{1}{I_{1}} - \frac{1}{I_{2}}\right)\left(\frac{1}{I_{2}} - \frac{1}{I_{3}}\right)}
$$
so a book thrown spinning about its middle axis flips periodically. During each flip it also makes close to half a turn about another axis, the twisting tennis racket [@ashbaugh1991]. With internal dissipation at fixed $|M|$, not included here, the energy falls to its minimum and the body ends up rotating about axis 3.
