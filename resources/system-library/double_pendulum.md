$$
M(\theta)\,\ddot{\theta} + C(\theta,\dot{\theta}) + G(\theta) = Q
$$

# State space
Angles from the downward vertical and their rates, $(\theta_{1},\omega_{1},\theta_{2},\omega_{2})$, in SI units. With $\Delta = \theta_{1} - \theta_{2}$:
$$
(m_{1} + m_{2})l_{1}^{2}\ddot{\theta}_{1} + m_{2}l_{1}l_{2}\left(\ddot{\theta}_{2}\cos\Delta + \omega_{2}^{2}\sin\Delta\right) = -(m_{1} + m_{2})g l_{1}\sin\theta_{1}
m_{2}l_{2}^{2}\ddot{\theta}_{2} + m_{2}l_{1}l_{2}\left(\ddot{\theta}_{1}\cos\Delta - \omega_{1}^{2}\sin\Delta\right) = -m_{2}g l_{2}\sin\theta_{2}
$$
The solver inverts the mass matrix and adds to each angular acceleration a damping term $-c_{i}\omega_{i}/(m_{i}l_{i}^{2})$. The input is a torque on the first link, added as $\Gamma/(m_{1}l_{1}^{2})$.

# Derivation
Two point masses on massless rigid rods in a plane, the second hinged at the first. The Lagrangian is
$$
L = \frac{1}{2}(m_{1} + m_{2})l_{1}^{2}\dot{\theta}_{1}^{2} + \frac{1}{2}m_{2}l_{2}^{2}\dot{\theta}_{2}^{2} + m_{2}l_{1}l_{2}\dot{\theta}_{1}\dot{\theta}_{2}\cos\Delta + (m_{1} + m_{2})g l_{1}\cos\theta_{1} + m_{2}g l_{2}\cos\theta_{2}
$$
The quadratic velocity terms are the centrifugal reaction of one link on the other. Damping and input act as diagonal corrections and leave out their coupling through the mass matrix, which is an approximation for strong damping.

# Dimensionless groups
With time in $\sqrt{l_{1}/g}$:
- $m_{2}/m_{1}$ and $l_{2}/l_{1}$: the geometry.
- $E/(m_{1}g l_{1})$: energy. It decides which turnovers are possible.
- $c_{i}/(m_{i}l_{i}^{2})\sqrt{l_{1}/g}$: damping.

# Equilibria and small motion
Four equilibria: hanging (stable), two with one link up, and both up. For equal masses and lengths the normal modes of the hanging state have
$$
\omega^{2} = \frac{g}{l}\left(2 \pm \sqrt{2}\right)
$$
with the links in phase in the slow mode and opposed in the fast one.

# Dynamics
Regular at low energy and at very high energy; between these the motion is chaotic, with sensitive dependence measured in experiments [@shinbrot1992], [@levien1993]. Without gravity the total angular momentum is a second invariant and the system is integrable, with solutions on a genus-two curve [@enolskii2003]. Energy is the only general invariant with gravity.

# Use
Benchmark for variational integrators, nonlinear and energy-based control (swing-up with one actuator), and data-driven models of chaotic mechanics.
