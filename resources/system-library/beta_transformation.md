$$
x_{n+1} = \beta\,x_{n} \bmod 1
$$
The state is $x \in [0, 1)$ and the base is any real $\beta > 1$.

# Derivation
The integer parts of $\beta x_{n}$ are the digits of $x$ in the non-integer base $\beta$. Rényi [@renyi1957] showed that it has a unique absolutely continuous invariant measure; Parry [@parry1960] found its density.

# Parry's density
$$
\rho(x) \propto \sum_{n \ge 0} \beta^{-n}\,[x < T^{n}(1)]
$$
Each orbit point of 1 adds a step. For the golden mean $\beta = (1 + \sqrt{5})/2$ the sum ends after one term: $\rho = (5 + 3\sqrt{5})/10$ below $1/\beta$ and $(5 + \sqrt{5})/10$ above. The entropy and the Lyapunov exponent both equal $\ln\beta$.
