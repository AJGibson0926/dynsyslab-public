$$
H = \frac{p^{2}}{2m} + D\left(1 - e^{-aq}\right)^{2}
\dot{q} = \frac{p}{m},\quad \dot{p} = -2aD e^{-aq}\left(1 - e^{-aq}\right) - d p + u(t)
$$

# Derivation
An empirical curve for the electronic energy of a diatomic molecule as a function of bond stretch $q$, chosen by Morse [@morse1929] because the Schrödinger equation is solvable with it. $D$ is the dissociation energy from the minimum, $1/a$ the range, $m$ the reduced mass. It is repulsive for compression, approaches $D$ exponentially for stretching, and lacks the $q^{-6}$ van der Waals tail of real bonds.

# Scaling
With length $1/a$, energy $D$ and time $\sqrt{m/(a^{2}D)}$ no parameter remains. The classical motion depends only on $E/D$. Quantum mechanics adds one group, $\sqrt{2mD}/(a\hbar)$, whose integer part is close to the number of bound levels.

# Exact solution
Bound orbits exist for $0 < E < D$ and have the frequency
$$
\omega(E) = a\sqrt{\frac{2(D - E)}{m}} = \omega_{0}\sqrt{1 - \frac{E}{D}}
$$
In the variable $e^{aq}$ the motion is sinusoidal [@demarcus1978]:
$$
e^{aq(t)} = \frac{1 + \sqrt{E/D}\cos(\omega t + \phi)}{1 - E/D}
$$
At $E = D$ the orbit is parabolic and escapes; above, the particle scatters once off the wall.

# Action and levels
The action is $J = \frac{\sqrt{2mD}}{a}\left(1 - \sqrt{1 - E/D}\right)$. Setting $J = \hbar(n + 1/2)$ gives the exact quantum levels
$$
E_{n} = \hbar\omega_{0}\left(n + \frac{1}{2}\right) - \frac{\hbar^{2}\omega_{0}^{2}}{4D}\left(n + \frac{1}{2}\right)^{2}
$$

# Dynamics
The potential softens: frequency falls to zero at the separatrix $E = D$. Periodic forcing makes resonances overlap near it, the classical picture of multiphoton dissociation. The Koopman spectrum of bound motion is the continuous band $n\,(0,\omega_{0})$ for each $n$.
