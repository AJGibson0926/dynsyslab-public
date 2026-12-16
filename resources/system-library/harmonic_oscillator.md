$$
m\ddot{x} + c\dot{x} + kx = F(t)
$$

# State space
$$
\dot{x} = v
\dot{v} = \frac{1}{m}\left(F(t) - c v - k x\right)
$$

# Derivation
The second-order expansion of any smooth potential at a minimum: $k$ is the curvature of the potential, and $c$ the linear response of the dissipative force. Normal modes of linear structures, small-amplitude acoustic and electrical resonators (with $L$, $R$, $1/C$ in place of $m$, $c$, $k$) and field modes all reduce to it. The approximation holds while the next term of the potential is small.

# Dimensionless groups
In time units of $1/\omega_{0} = \sqrt{m/k}$:
$$
\ddot{y} + 2\zeta\dot{y} + y = f\cos(w\tau)
$$
- $\zeta = c/(2\sqrt{mk}) = 1/(2Q)$: damping ratio, critical at one. $Q$ is $2\pi$ times the stored energy over the loss per cycle at weak damping.
- $w = \Omega/\omega_{0}$: drive over natural frequency.
The amplitude scales out, because the equation is linear.

# Solution and spectrum
$$
\lambda_{1,2} = -\frac{c}{2m} \pm \sqrt{\frac{c^{2}}{4m^{2}} - \frac{k}{m}}
$$
The steady response to a drive at frequency $\Omega$ has amplitude $F_{0}/\sqrt{(k - m\Omega^{2})^{2} + c^{2}\Omega^{2}}$ and peaks at $\omega_{0}\sqrt{1 - 2\zeta^{2}}$.
The linear observables $\psi_{1} = v - \lambda_{2}x$ and $\psi_{2} = v - \lambda_{1}x$ are Koopman eigenfunctions with eigenvalues $\lambda_{1}$ and $\lambda_{2}$. Products give the whole lattice $n_{1}\lambda_{1} + n_{2}\lambda_{2}$, so a correct spectral method must find exactly these values. Without damping $|\psi_{1}|^{2}$ is proportional to the energy.

# Use
The reference case for integrators (frequency and amplitude error), DMD and EDMD (exact with two linear observables), and linear-quadratic control [@teschl2012].
