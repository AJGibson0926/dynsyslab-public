$$
x_{n+1} = T_{n}(x_{n})
T_{n}(\cos\theta) = \cos(n\theta)
$$
The state is $x \in [-1, 1]$ and the degree $n \ge 2$ is an integer.

# Derivation
The substitution $x = \cos\theta$ turns it into $\theta \mapsto n\theta$, a map with $n$ full branches. Adler and Rivlin [@adler1964] showed that every Chebyshev polynomial is mixing. $T_{2} = 2x^{2} - 1$ is the logistic map at $r = 4$, and $T_{3}$ the cubic map at $a = 4$.

# Ergodic properties
$$
\rho(x) = \frac{1}{\pi\sqrt{1 - x^{2}}}
$$
The entropy and the Lyapunov exponent both equal $\ln n$, and the map is exact [@lasota1994].
