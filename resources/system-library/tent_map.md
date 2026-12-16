$$
x_{n+1} = s\,\min(x_{n},\,1 - x_{n})
$$
The state is $x \in [0, 1]$ and the slope is $s \in [0, 2]$.

# Derivation
It is the piecewise-linear unimodal map: two straight branches meet at the maximum $s/2$. Because $\lvert f^{\prime}\rvert = s$ everywhere, its ergodic quantities have closed forms. It is the standard example of Collet and Eckmann [@collet1980] and of Lasota and Mackey [@lasota1994].

# Ergodic properties
- $s < 1$: every orbit goes to 0.
- $1 < s \le 2$: the Lyapunov exponent and the topological entropy both equal $\ln s$.
- $1 < s < \sqrt{2}$: the attractor is two bands. They merge at $s = \sqrt{2}$ into one interval from $s(1 - s/2)$ to $s/2$.
- $s = 2$: Lebesgue measure is invariant and the map is exact. Its binary itinerary is a fair coin, so it is conjugate to the doubling map.
