$$
\ddot{x} + \delta\dot{x} - \alpha x + \beta x^{3} = F(t)
$$

# State space
$$
\dot{x} = v
\dot{v} = -\delta v + \alpha x - \beta x^{3} + g\,u(t)
$$
The sign of $\alpha$ follows the double-well convention: $\alpha > 0$ gives two wells at $x = \pm\sqrt{\alpha/\beta}$, $\alpha < 0$ a single hardening well. Many texts write the linear term with the opposite sign.

# Derivation
The cubic term is the first symmetric correction to a linear spring, from a potential $V = -\frac{1}{2}\alpha x^{2} + \frac{1}{4}\beta x^{4}$. It appears from first principles when a beam with fixed ends is projected on its first bending mode: the ends cannot approach each other, so deflection stretches the beam and adds a tension proportional to $x^{2}$. An axial load beyond the Euler buckling load reverses the linear stiffness and gives the double well. Moon and Holmes [@moon1979] derived it for a magnetoelastic beam between two magnets, and Holmes [@holmes1979] analysed the resulting strange attractor. Duffing's monograph dates from 1918; its history and engineering uses are collected in [@kovacic2011].

# Dimensionless groups
For $\alpha > 0$ scale $x$ by the well position $\sqrt{\alpha/\beta}$ and time by $1/\sqrt{\alpha}$:
$$
\ddot{y} + d\dot{y} - y + y^{3} = f\cos(w\tau)
$$
- $d = \delta/\sqrt{\alpha}$: damping over the inverse time scale of the saddle.
- $f = F_{0}\sqrt{\beta}/\alpha^{3/2}$: drive over the largest restoring force scale.
- $w = \Omega/\sqrt{\alpha}$: drive frequency.
Three numbers therefore fix the dynamics. The barrier is $\alpha^{2}/(4\beta)$, or 1/4 in these units.

# Free motion
Small oscillations in a well have frequency $\sqrt{2\alpha}$ and soften with amplitude; orbits outside the separatrix harden. Undamped orbits are Jacobi elliptic functions, dn inside a well and cn outside. The homoclinic orbits are
$$
y(\tau) = \pm\sqrt{2}\operatorname{sech}\tau
$$
With damping each well has principal eigenvalues $-\delta/2 \pm i\sqrt{2\alpha - \delta^{2}/4}$, and the saddle $-\delta/2 \pm \sqrt{\alpha + \delta^{2}/4}$. The stable manifold of the saddle is the basin boundary; the two principal eigenfunctions, one per well, live on separate basins.

# Driven motion
In the single-well case the resonance curve bends and folds, so two stable amplitudes coexist and the response jumps on a slow frequency sweep. In the double well, small $d$ and $f$ give a homoclinic tangle above Melnikov's threshold [@guckenheimer1983]:
$$
\frac{f}{d} > \frac{4\cosh(\pi w/2)}{3\sqrt{2}\,\pi w}
$$
The tangle first makes the basin boundary fractal; a chaotic attractor with irregular jumps between the wells appears at larger drive.
