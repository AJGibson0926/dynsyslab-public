$$
x_{n+1} = \frac{1}{x_{n}} \bmod 1
$$
The state is $x \in (0, 1)$. There are no parameters.

# Derivation
If $x = [0; a_{1}, a_{2}, \ldots]$ is a continued fraction, one step removes $a_{1}$. The map is therefore the shift on continued-fraction digits, and its ergodic theory gives the statistics of those digits [@khinchin1964].

# Ergodic properties
Gauss found its invariant density:
$$
\rho(x) = \frac{1}{(1 + x)\ln 2}
$$
- The Lyapunov exponent and the entropy both equal $\pi^{2}/(6\ln 2) \approx 2.3731$.
- Lévy: the denominators grow as $q_{n}^{1/n} \to e^{\pi^{2}/(12\ln 2)} \approx 3.2758$.
- Khinchin: the geometric mean of the digits tends to 2.685452 for almost every $x$.
- Densities converge to $\rho$ at the rate of Wirsing's second eigenvalue, $-0.3036630$ [@lasota1994].
