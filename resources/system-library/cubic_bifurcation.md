$$
\dot{x} = \varepsilon + \mu x + a_{2}x^{2} + a_{3}x^{3} + u(t)
$$

# Derivation
Let an equilibrium of a larger system have one real eigenvalue that passes through zero. The centre-manifold theorem reduces the dynamics near it to one variable. Expanded in that variable, the first terms are those above; higher ones do not change the picture if $a_{3} \ne 0$. A reflection symmetry $x \to -x$ forbids $\varepsilon$ and $a_{2}$ and leaves the pitchfork. With $\varepsilon$ and $\mu$ free it is the universal unfolding of the cusp: every small perturbation of the cubic is equivalent to a member of the family [@kuznetsov2004]. A shift of $x$ removes $a_{2}$ at the cost of changing $\varepsilon$ and $\mu$.

# Scaling
With $a_{2} = 0$, $a_{3} = -1$ a further rescaling by $|\mu|$ leaves one group,
$$
h = \frac{\varepsilon}{|\mu|^{3/2}}
$$
the bias measured against the restoring force. It is the mean-field equation of state of a magnet, with $\varepsilon$ the field and $\mu$ the distance to the critical temperature.

# Branches
For $a_{2} = 0$, $a_{3} = -1$:
- *Symmetric*, $\varepsilon = 0$: $x = 0$ is stable for $\mu < 0$; for $\mu > 0$ the states $x = \pm\sqrt{\mu}$ are stable. For $a_{3} > 0$ the pitchfork is subcritical.
- *With bias*: three equilibria inside the cusp $4\mu^{3} > 27\varepsilon^{2}$ and one outside. Crossing its edges in either direction gives jumps at different points: hysteresis.

# Rates and slowing down
The linear rate is $\mu$ at $x = 0$ and $-2\mu$ at $x = \pm\sqrt{\mu}$. At $\mu = 0$ the decay is algebraic, $x \approx (2t)^{-1/2}$. The flow is a gradient flow with the potential
$$
V = -\varepsilon x - \frac{\mu x^{2}}{2} - \frac{a_{2}x^{3}}{3} - \frac{a_{3}x^{4}}{4}
$$

# Koopman spectrum
In one dimension every eigenfunction is $\psi = \exp\left(\lambda\int dx/f(x)\right)$. For the symmetric case and $\mu > 0$
$$
\psi = \frac{x^{2} - \mu}{x^{2}},\quad \lambda = -2\mu
$$
smooth on each half line, with a pole at the unstable state. On each basin the eigenvalues are $-2\mu k$, $k = 0,1,2,\ldots$; at the bifurcation they all collapse to zero.
