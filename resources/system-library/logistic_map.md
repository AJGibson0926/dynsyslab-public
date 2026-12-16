$$
x_{n+1} = r\,x_{n}(1 - x_{n})
$$
The state is $x \in [0, 1]$ and the growth rate is $r \in [0, 4]$.

# Derivation
May [@may1976] wrote it for a population with separate generations: the next generation grows by $r$ but is cut down in proportion to the present crowding, $1 - x$. It is the simplest map with one quadratic maximum. By Feigenbaum's universality [@feigenbaum1978] its bifurcations measure every smooth unimodal map, including return maps of driven oscillators such as the pendulum.

# Route to chaos
- $1 < r < 3$: the fixed point $x = 1 - 1/r$ attracts.
- $r = 3$ and $r = 1 + \sqrt{6} \approx 3.449$: the first two period doublings. They accumulate at $r_{\infty} \approx 3.569946$.
- The gaps between doublings shrink by $\delta = 4.669202$ and the orbit's scale by $\alpha = 2.502908$ [@feigenbaum1978].
- Beyond $r_{\infty}$ chaotic bands alternate with periodic windows. The period-3 window opens at $r = 1 + \sqrt{8} \approx 3.828$.

# The full map
At $r = 4$ the substitution $x = \sin^{2}(\pi y/2)$ turns the map into the tent map with slope 2. Its invariant density is therefore
$$
\rho(x) = \frac{1}{\pi\sqrt{x(1 - x)}}
$$
and both its Lyapunov exponent and its entropy are $\ln 2$. Collet and Eckmann [@collet1980] give the general theory; Strogatz [@strogatz2018] introduces it.
