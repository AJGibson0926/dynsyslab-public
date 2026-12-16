$$
x_{n+1} = b\,x_{n} \bmod 1
$$
The state is $x \in [0, 1)$ and the multiplier $b \ge 2$ is an integer.

# Derivation
Write $x$ in base $b$: one step deletes the first digit. The map is therefore the one-sided Bernoulli shift on $b$ symbols, the model of a fair die [@lasota1994].

# Ergodic properties
- Lebesgue measure is invariant and the map is exact, hence mixing and ergodic.
- The entropy and the Lyapunov exponent both equal $\ln b$.
- There are $b^{n} - 1$ points of period $n$.
- The correlations of $x$ decay as $\operatorname{cov}(x_{0}, x_{k}) = b^{-k}/12$.

# Arithmetic
A binary computer holds $x$ to 53 bits, so with $b = 2$ every computed orbit reaches 0 within about 53 steps. The solver carries a jitter of $2^{-50}$ that shadows a true orbit instead.
