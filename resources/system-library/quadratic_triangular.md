$$
\dot{x} = ax + g_{1}u(t)
\dot{y} = by + cx^{2} + g_{2}u(t)
$$

# Derivation
The system is designed, not derived: a minimal nonlinear system whose Koopman operator has a finite-dimensional invariant subspace that contains the state [@brunton2016]. In the original notation $a = \mu$, $b = \lambda$, $c = -\lambda$, so that $y = x^{2}$ is a slow manifold when $\lambda$ is much more negative than $\mu$.

# Exact linear form
$$
\frac{d}{dt}(x,\ y,\ x^{2}) = (ax,\ by + cx^{2},\ 2ax^{2})
$$
for $u = 0$: linear in three observables. EDMD with the dictionary $\{x,y,x^{2}\}$ must reproduce it to rounding error.

# Koopman eigenfunctions
$$
\psi_{1} = x,\quad \lambda_{1} = a
\psi_{2} = y + \frac{c}{b - 2a}x^{2},\quad \lambda_{2} = b
$$
and $x^{2}$ with $2a$. The zero set of $\psi_{2}$ is the invariant parabola, the slow manifold for $b < a < 0$. At the resonance $b = 2a$ no such function exists: the observables $y$ and $x^{2}$ form a Jordan block, and solutions contain $t e^{2at}$.

# Parameters as groups
Time scales with $1/|a|$ and $y$ with $c$, so one number matters, $b/a$: the ratio of fast to slow decay and the distance from the resonance at 2.

# Control
The input enters $x^{2}$ as $2g_{1}xu$, so the lifted system is bilinear. If only $y$ is actuated ($g_{1} = 0$) it is linear, and a quadratic regulator in the lifted coordinates is the exact nonlinear optimum for a cost that is quadratic in them [@brunton2016], [@kaiser2021].
