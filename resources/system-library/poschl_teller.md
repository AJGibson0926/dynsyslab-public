$$
H = \frac{p^{2}}{2} - A\operatorname{sech}^{2}(bq)
\dot{q} = p,\quad \dot{p} = -2Ab\operatorname{sech}^{2}(bq)\tanh(bq) - d p + u(t)
$$

# Derivation
Pöschl and Teller [@poschl1933] looked for potentials with exactly solvable quantum spectra. The hyperbolic form with negative sign is a smooth well of depth $A$ and width $1/b$. It also arises when a soliton profile is linearized, for the Korteweg-de Vries and nonlinear Schrödinger equations, and as the refractive-index profile of a graded planar waveguide.

# Scaling
Length $1/b$ and time $1/(b\sqrt{A})$ remove both parameters. The motion depends on $E/A$ only: bound for $-1 < E/A < 0$.

# Exact solution
The variable $\sinh(bq)$ moves harmonically on every bound orbit, with a frequency that depends on the energy:
$$
\sinh(bq) = \sqrt{\frac{A + E}{-E}}\sin(\omega t + \phi)
\omega(E) = b\sqrt{-2E}
$$
At the bottom $\omega_{0} = b\sqrt{2A}$. At $E = 0$ the separatrix $\sinh(bq) = b\sqrt{2A}\,t$ escapes to infinity with vanishing speed. For $E > 0$ the particle crosses the well and gains time on a free one.

# Koopman spectrum
The function $\psi = \sqrt{-2E}\sinh(bq) + i p\cosh(bq)$ satisfies $\dot{\psi} = -i\omega(E)\psi$ exactly, so on each energy curve it is an eigenfunction. Multiplying by any function of the energy gives another. The spectrum over the bound region is continuous and reaches zero frequency.

# Use
A test of frequency softening and slow passage near a separatrix that lies at infinity, with a closed form to compare to.
