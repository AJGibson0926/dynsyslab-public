$$
H = \sum_{j}\frac{p_{j}^{2}}{2} + \alpha^{2}\sum_{j}e^{q_{j} - q_{j+1}}
$$

# State space
$$
\dot{q}_{j} = p_{j}
\dot{p}_{j} = \alpha^{2}\left(e^{q_{j-1} - q_{j}} - e^{q_{j} - q_{j+1}}\right) - d p_{j}
$$
with 2 to 32 unit masses; the input acts on the first. The *periodic* preset closes the chain with $q_{N+1} = q_{1}$, the *open* one drops the end bonds.

# Derivation
Toda [@toda1967] asked for an interaction with exact periodic and solitary waves in a chain of nearest neighbours, and found $V(s) = \frac{a}{b}e^{-bs} + as$. The linear term cancels in a periodic chain and is a constant pressure at the ends otherwise. Scaling displacement by $1/b$ leaves the form above. A small relative displacement expands to a harmonic spring with cubic and quartic corrections, so the chain is an integrable neighbour of the Fermi-Pasta-Ulam-Tsingou chain.

# Scaling
Time in $1/\alpha$ removes the coupling. What remains is the number of sites, the boundary condition and the energy per site in units of $\alpha^{2}$.

# Integrability
In Flaschka's variables [@flaschka1974]
$$
a_{j} = \frac{\alpha}{2}e^{(q_{j} - q_{j+1})/2},\quad b_{j} = -\frac{p_{j}}{2}
$$
the flow is a Lax equation $\dot{L} = [B,L]$ for the symmetric Jacobi matrix with diagonal $b_{j}$ and off-diagonal $a_{j}$. The eigenvalues of $L$ are therefore constant and give $N$ invariants in involution; Hénon found them independently [@henon1974].
- *Open chain.* The particles separate, $a_{j} \to 0$, and $L$ becomes diagonal with its eigenvalues in order. The flow computes eigenvalues, like the QR algorithm.
- *Periodic chain.* Motion is quasi-periodic on tori, with global Birkhoff coordinates [@henrici2008].

# Solitary waves
In the infinite chain a compression pulse with width parameter $\kappa$ travels at
$$
c = \alpha\,\frac{\sinh\kappa}{\kappa}
$$
always faster than sound ($\alpha$). Pulses pass through each other with a shift of position and no radiation.

# Koopman spectrum
The invariants have eigenvalue zero. For the periodic chain the $N - 1$ angles give eigenfunctions $e^{i\varphi_{k}}$ on each torus, with frequencies that depend on the invariants, so the global spectrum is continuous. At small amplitude the frequencies approach $2\alpha\sin(\pi k/N)$. With friction $d$ the integrability is lost.
