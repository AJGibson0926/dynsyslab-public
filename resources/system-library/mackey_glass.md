$$
\dot{x}(t) = \frac{\beta x(t - \tau)}{1 + x(t - \tau)^{n}} - \gamma x(t)
$$

# State space
The state is not the number $x(t)$ but the function $x$ on $[t - \tau,t]$, so the phase space is infinite-dimensional. The solver starts from a constant history.

# Derivation
$x$ is the concentration of circulating blood cells, which are lost at the rate $\gamma$. A falling count releases a hormone that stimulates the bone marrow, and the new cells reach the blood after the maturation time $\tau$. The production is modelled by a Hill function with a hump: it rises with $x$ for small counts and falls for large ones, with steepness $n$ [@mackey1977]. The count is in units of the Hill constant. Mackey and Glass proposed that a longer delay, or a changed feedback, turns a steady count into the oscillations seen in some leukaemias.

# Dimensionless groups
With time in $1/\gamma$:
- $\beta/\gamma$: production over loss at small counts. A positive steady state needs a value above one.
- $\gamma\tau$: delay over lifetime. It decides stability.
- $n$: steepness of the feedback.
The classical set is $\beta = 0.2$, $\gamma = 0.1$, $n = 10$.

# Steady state and linear stability
$$
x_{*} = \left(\frac{\beta}{\gamma} - 1\right)^{1/n}
\lambda + \gamma = f'(x_{*})e^{-\lambda\tau}
$$
where $f$ is the production term. The characteristic equation is transcendental and has infinitely many roots, of which finitely many lie in any right half plane. For the classical set $x_{*} = 1$ and $f'(x_{*}) = -0.4$. A Hopf bifurcation follows at $\tau = 4.71$, with angular frequency 0.387.

# Dynamics
Beyond it the cycle period-doubles and becomes chaotic near $\tau = 17$. The dimension of the attractor grows about in proportion to the delay, from a value near 2 at the onset, and the number of positive exponents grows with it [@farmer1982]. A scalar equation thus gives adjustable high-dimensional chaos, which made it a standard benchmark for time-series prediction and reservoir computing.

# Remarks
The slope of the solution jumps at $t = 0$, and the jump moves to higher derivatives at each multiple of $\tau$. Delay embedding is natural here: Koopman observables need the history, not the current value.
