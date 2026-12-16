$$
H = \frac{p^{2}}{2} + 2A\cosh q
\dot{q} = p,\quad \dot{p} = -2A\sinh q - d p + g\,u(t)
$$

# Derivation
Two unit masses on a ring, coupled by two exponential springs, form the two-site periodic Toda chain with $H = \frac{1}{2}(p_{1}^{2} + p_{2}^{2}) + \alpha^{2}(e^{q_{1} - q_{2}} + e^{q_{2} - q_{1}})$ [@toda1967]. The centre of mass moves freely. The relative coordinate $q = q_{1} - q_{2}$ obeys $\ddot{q} = -4\alpha^{2}\sinh q$, which is the model with $A = 2\alpha^{2}$. The same equation gives space-charge layers: it is the Poisson-Boltzmann equation of a symmetric electrolyte in the planar case, with the sign of the force reversed.

# Scaling
Time in units of $1/\sqrt{2A}$ removes the only parameter. The amplitude, or $E/(2A)$, alone decides how nonlinear the motion is. The default damping $d$ is zero.

# Exact solution
With $s = \sinh(q/2)$ the energy equation becomes quartic in $s$, so that
$$
\sinh\frac{q(t)}{2} = s_{0}\operatorname{cn}(\Omega t, k)
\Omega = \sqrt{2A(1 + s_{0}^{2})},\quad k^{2} = \frac{s_{0}^{2}}{1 + s_{0}^{2}}
$$
where $s_{0}^{2} = (E - 2A)/(4A)$. The period is $4K(k)/\Omega$. It starts at $2\pi/\sqrt{2A}$ and decreases with amplitude, since the potential stiffens exponentially.

# Koopman spectrum
The energy has eigenvalue zero. On each energy curve the angle $\varphi$ gives $e^{i\varphi}$ with frequency $\omega(E)$. The frequency varies with energy, so globally the spectrum is continuous, with the bands $|n|\,[\sqrt{2A},\infty)$ [@mezic2020].

# Use
An integrable test case with a closed-form solution and a steep wall, hard for explicit integrators at large amplitude.
