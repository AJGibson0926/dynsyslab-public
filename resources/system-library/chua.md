$$
\dot{x} = \alpha\left[y - x - h(x)\right] + u(t)
\dot{y} = x - y + z
\dot{z} = -\beta y
h(x) = m_{1}x + \frac{1}{2}(m_{0} - m_{1})\left(|x + 1| - |x - 1|\right)
$$

# Derivation
Two capacitors, an inductor, a resistor and one nonlinear resistor (Chua's diode) with a piecewise-linear characteristic $g$. Kirchhoff's laws give
$$
C_{1}\dot{v}_{1} = \frac{v_{2} - v_{1}}{R} - g(v_{1})
C_{2}\dot{v}_{2} = \frac{v_{1} - v_{2}}{R} + i_{L}
L\dot{i}_{L} = -v_{2}
$$
The design goal was a simple autonomous circuit with several unstable equilibria, the ingredient known from the Lorenz system. Three energy stores are necessary for chaos, and the diode must be locally active, with negative slopes. Matsumoto found the attractor numerically [@matsumoto1984]; chaos in the sense of Shilnikov was proved in [@chua1986].

# Dimensionless groups
With voltages in units of the breakpoint $B$ of the diode, $x = v_{1}/B$, $y = v_{2}/B$, $z = R i_{L}/B$, and time in $R C_{2}$:
- $\alpha = C_{2}/C_{1}$: ratio of the capacitances; how fast the diode's node reacts.
- $\beta = R^{2}C_{2}/L$: ratio of the times $RC_{2}$ and $L/R$.
- $m_{0} = R G_{a}$, $m_{1} = R G_{b}$: inner and outer slope of the diode against the load $1/R$. The outer equilibria need $m_{0} < -1 < m_{1}$.
Defaults: $\alpha = 15.6$, $\beta = 28$, $m_{0} = -1.143$, $m_{1} = -0.714$.

# Structure
The flow is linear in each of three slabs, $x < -1$, $|x| < 1$, $x > 1$, and continuous across them. Equilibria are the origin and
$$
P_{\pm} = \pm\left(k,\,0,\,-k\right),\quad k = \frac{m_{1} - m_{0}}{1 + m_{1}}
$$
In each slab, with the local slope $m$, the eigenvalues solve
$$
\lambda^{3} + \left[1 + \alpha(1 + m)\right]\lambda^{2} + (\beta + \alpha m)\lambda + \alpha\beta(1 + m) = 0
$$
At the default values the origin has one positive real eigenvalue and a stable focus pair, the outer points a negative real eigenvalue and an unstable focus pair.

# Dynamics
For growing $\alpha$ the outer equilibria undergo Hopf bifurcations, each cycle period-doubles to a one-sided spiral attractor, and the two merge into the double scroll. The trajectory in each slab is known in closed form, so return maps reduce to finding crossing times.

# Koopman spectrum
Inside a slab the left eigenvectors of the local matrix give exact local eigenfunctions. They are not eigenfunctions beyond the switching planes, where the matrix is another one.
