$$
H = \frac{|p|^{2}}{2} - \frac{\mu}{|q|}
\dot{q} = p,\quad \dot{p} = -\frac{\mu q}{|q|^{3}} - d p + (g\,u(t),0)
$$

# Derivation
For two point masses with Newtonian attraction the centre of mass moves uniformly, and the relative position obeys the equation above per unit reduced mass with $\mu = G(m_{1} + m_{2})$. Angular momentum fixes the plane of motion, which leaves the four variables $(q_{1},q_{2},p_{1},p_{2})$. Point masses, spherical symmetry, and neglect of other bodies and of relativity are assumed; the first relativistic correction makes the ellipse precess.

# Invariants
$$
E = \frac{|p|^{2}}{2} - \frac{\mu}{|q|}
L = q_{1}p_{2} - q_{2}p_{1}
e = \frac{1}{\mu}\left(p_{2}L,\,-p_{1}L\right) - \frac{q}{|q|}
$$
The eccentricity vector $e$ points to the pericentre and satisfies $|e|^{2} = 1 + 2EL^{2}/\mu^{2}$. Three independent invariants in a four-dimensional phase space make every bound orbit closed: the problem is *superintegrable*, with hidden symmetry SO(4) in space and SO(3) in the plane [@moser1970].

# Orbits
$$
r(f) = \frac{L^{2}/\mu}{1 + |e|\cos f}
$$
Bound orbits, $E < 0$, are ellipses with semi-major axis $a = -\mu/(2E)$ and mean motion $n = \sqrt{\mu/a^{3}}$, Kepler's third law. The position in time follows from Kepler's equation $n t = \xi - |e|\sin\xi$ for the eccentric anomaly $\xi$.

# Scaling
Length $a$ and time $\sqrt{a^{3}/\mu}$ remove $\mu$ and the energy. The shape depends on $|e|$ alone: circle 0, ellipse below 1, parabola 1, hyperbola above 1.

# Koopman spectrum
$E$, $L$ and $e$ have eigenvalue zero. On each energy level $e^{i\xi}$ combined with Kepler's equation gives the eigenfunction $e^{int}$ with frequency $n(E)$; over a range of energies the spectrum is continuous.

# Numerical remarks
The collision $q = 0$ is a singularity. At high eccentricity the passage of the pericentre is fast, of duration about $(1 - |e|)^{3/2}/n$, and needs an adaptive step or a regularization such as Moser's, which maps the flow at fixed energy to geodesics on a sphere [@moser1970]. Non-symplectic integrators drift in $E$ and precess. Text: [@arnold1989].
