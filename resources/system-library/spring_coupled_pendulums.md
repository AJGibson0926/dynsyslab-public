$$
m_{i}l_{i}^{2}\ddot{\theta}_{i} = -m_{i}g l_{i}\sin\theta_{i} - \frac{\partial V_{s}}{\partial\theta_{i}} - c_{i}\dot{\theta}_{i} + Q_{i}
V_{s} = \frac{1}{2}k\left(D(\theta_{1},\theta_{2}) - D_{0}\right)^{2}
$$

# State space
$(\theta_{1},\omega_{1},\theta_{2},\omega_{2})$ in SI units. $D$ is the true distance between the bobs, with the pivots a distance $s$ apart:
$$
D^{2} = \left(s + l_{2}\sin\theta_{2} - l_{1}\sin\theta_{1}\right)^{2} + \left(l_{1}\cos\theta_{1} - l_{2}\cos\theta_{2}\right)^{2}
$$
The geometry is exact; the usual textbook form with $\theta_{1} - \theta_{2}$ is its small-angle limit.

# Derivation
Lagrange's equations for two point masses on rigid rods, with the elastic energy of a massless linear spring between them and viscous torque at the pivots. The input is a torque on the first pendulum.

# Dimensionless groups
With time in $\sqrt{l_{1}/g}$:
- $K = k l_{1}/(m_{1}g)$: spring over gravity stiffness, the coupling strength.
- $l_{2}/l_{1}$, $m_{2}/m_{1}$: detuning and mass ratio.
- $s/l_{1}$ and $D_{0}/s$: geometry and prestress of the spring. $D_{0} \ne s$ shifts the equilibrium from the vertical when the pendulums differ.
- $c_{i}/(m_{i}l_{i}^{2})\sqrt{l_{1}/g}$: damping.

# Normal modes
For equal pendulums and an unstressed spring
$$
\omega_{s}^{2} = \frac{g}{l},\quad \omega_{a}^{2} = \frac{g}{l} + \frac{2k}{m}
$$
In the symmetric mode the spring keeps its length; in the antisymmetric one it works. Started with one pendulum displaced, the energy passes back and forth at the angular frequency $\omega_{a} - \omega_{s}$. The transfer is complete only if the pendulums are identical; detuning larger than the mode splitting localizes the motion.

# Nonlinear motion
The synchronous motion $\theta_{1} = \theta_{2}$ is an exact invariant set for equal pendulums with $D_{0} = s$, where each follows the plane pendulum. Elsewhere the frequency falls with amplitude, which detunes the two pendulums and can trap the energy in one of them. At energies that allow turnover the conservative system has large chaotic regions. Energy is the only general invariant [@arnold1989].

# Koopman spectrum
Near the hanging state the principal eigenvalues are those of the normal modes, damped at the rates given by $c_{i}$. The slow beat is the difference of two eigenvalues and is an eigenvalue of the product eigenfunction.
