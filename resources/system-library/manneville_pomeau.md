$$
x_{n+1} = x_{n} + x_{n}^{1 + \alpha} \bmod 1
$$
The state is $x \in [0, 1)$ and the order of tangency at 0 is $\alpha > 0$.

# Derivation
Pomeau and Manneville [@pomeau1980] built it as a model of intermittency. Near the neutral fixed point 0 the orbit creeps away slowly, a laminar phase; elsewhere it expands, a chaotic burst. The order $\alpha$ sets how long the laminar phases last.

# Ergodic properties
- $\alpha < 1$: there is an absolutely continuous invariant probability. Its density grows like $x^{-\alpha}$ near 0, and correlations decay like $n^{1 - 1/\alpha}$, a power of $n$ rather than a rate [@liverani1999].
- $\alpha \ge 1$: the invariant measure is infinite. Almost every orbit spends a fraction of its time near 0 that tends to 1, and its Lyapunov exponent tends to 0.
