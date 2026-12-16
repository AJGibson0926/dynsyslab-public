$$
H = \frac{p^{2}}{2} + \frac{\omega^{2}q^{2}}{2} + \frac{g}{2q^{2}},\quad q > 0
\dot{q} = p,\quad \dot{p} = -\omega^{2}q + \frac{g}{q^{3}} - d p + u(t)
$$

# Derivation
Reduce the two-dimensional harmonic oscillator by its rotational symmetry. In polar coordinates the angular momentum $L$ is conserved and contributes the centrifugal potential $L^{2}/(2q^{2})$, so $g = L^{2}$. The inverse-square term is also the pair interaction of the Calogero model, whose three-body and N-body problems in a harmonic trap are exactly solvable [@calogero1969], [@calogero1971].

# Scaling
With time in $1/\omega$ and length in $(g/\omega^{2})^{1/4}$ all parameters disappear. The equilibrium is $q_{*} = (g/\omega^{2})^{1/4}$ with energy $\omega\sqrt{g}$. The only number that labels a motion is $E/(\omega\sqrt{g}) \ge 1$.

# Isochronous motion
The square of the position obeys a linear equation:
$$
\frac{d^{2}}{dt^{2}}q^{2} = -4\omega^{2}q^{2} + 4E
q^{2}(t) = \frac{1}{\omega^{2}}\left[E + \sqrt{E^{2} - \omega^{2}g}\cos(2\omega t + \phi)\right]
$$
Every orbit has the same period $\pi/\omega$, whatever its energy, although the potential is not harmonic.

# Koopman spectrum
The functions $H$, $q^{2}$ and $qp$ span an invariant subspace, a representation of $sl(2)$. The eigenvalues are $0$ and $\mp 2i\omega$, with
$$
\psi = \omega^{2}q^{2} - H \pm i\omega q p
$$
and their products give a pure point spectrum $2i n\omega$ on the whole phase space. This makes it a rare nonlinear conservative system that EDMD with quadratic observables should represent exactly. The quantum levels are equally spaced for the same reason [@weissman1979].
