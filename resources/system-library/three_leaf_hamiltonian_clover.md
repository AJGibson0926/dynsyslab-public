$$
H = \left(q^{2} + p^{2}\right)^{2} - q^{3} + 3qp^{2} = r^{4} - r^{3}\cos 3\theta
$$

# State space
$$
\dot{q} = 4q^{2}p + 4p^{3} + 6qp
\dot{p} = 3q^{2} - 4q^{3} - 3p^{2} - 4qp^{2} + g\,u(t)
$$

# Derivation
The model is the gradient of the simplest polynomial with threefold symmetry and a confining quartic term, rotated by 90 degrees to give a Hamiltonian flow [@kirichuka2012]. It is also the averaged Hamiltonian of a 1:3 resonance exactly at resonance, where the quadratic term vanishes [@arnold2006]. All coefficients can be removed by scaling $(q,p)$ and time, so there is no parameter.

# Phase portrait
- The origin is a degenerate equilibrium, a *monkey saddle* with six separatrix branches. Its linearization is zero, so nearby motion is algebraic in time and not exponential.
- Three centres lie at $r = 3/4$, $\theta = 0$ and $\pm 120$ degrees, with energy $-27/256$ and frequency $\frac{9}{4}\sqrt{3}$, about 3.90.
- The level $H = 0$ is the three-leaved rose $r = \cos 3\theta$, the separatrix.
Inside a leaf ($H < 0$) the motion is a libration around its centre. Outside ($H > 0$) orbits surround all three leaves.

# Dynamics
The period diverges at the separatrix as a power of the distance in energy, $|H|^{-1/3}$, and not logarithmically as at an ordinary saddle: near the origin $H$ scales as $r^{3}$ and the speed as $r^{2}$. Periodic forcing therefore produces a thick chaotic layer and transport between the leaves. The threefold rotation maps orbits to orbits, so eigenfunctions of the Koopman operator can be chosen with a definite symmetry type.
