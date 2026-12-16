$$
\ddot{q}_{j} = F(q_{j+1} - q_{j}) - F(q_{j} - q_{j-1})
F(s) = s + \alpha s^{2} + \beta s^{3}
$$

# State space
Positions and momenta of $N$ unit masses with fixed ends, $q_{0} = q_{N+1} = 0$; the input is a force on the first mass.
$$
\dot{q}_{j} = p_{j},\quad \dot{p}_{j} = F(q_{j+1} - q_{j}) - F(q_{j} - q_{j-1}),\quad j = 1,\ldots,N
$$

# Derivation
A one-dimensional crystal with nearest-neighbour forces expanded beyond Hooke's law. The quadratic force ($\alpha$ model) is the generic correction of an asymmetric pair potential; the cubic force ($\beta$ model) is the first one for a symmetric potential. Lattice spacing, mass and linear stiffness are scaled to one. Fermi, Pasta, Ulam and Tsingou [@fput1955] expected energy placed in the lowest mode to spread over all modes; on the role of Tsingou see [@dauxois2008].

# Normal modes
$$
\omega_{k} = 2\sin\frac{\pi k}{2(N + 1)},\quad E_{k} = \frac{1}{2}\left(\dot{Q}_{k}^{2} + \omega_{k}^{2}Q_{k}^{2}\right)
$$
The nonlinearity couples the mode amplitudes $Q_{k}$ in triples ($\alpha$) or quadruples ($\beta$).

# Dimensionless groups
With energy per particle $\epsilon = E/N$:
- $\alpha\sqrt{\epsilon}$: quadratic over linear force at the typical strain $\sqrt{\epsilon}$.
- $\beta\epsilon$: cubic over linear force.
- $N$: the ratio of the longest to the shortest wavelength.
The first two decide how far the system is from integrable.

# Dynamics
In the original experiment the energy visited a few low modes and returned almost completely to the first: *recurrence*. Two explanations complement each other:
- In the long-wave limit the $\alpha$ chain reduces to the Korteweg-de Vries equation. An initial sine breaks into solitons that pass through each other and refocus [@zabusky1965].
- The $\alpha$ chain agrees with the integrable Toda chain to third order in the potential, so on intermediate times it moves close to Toda tori.
On much longer times energy equipartition is reached above a small energy that decreases with $N$. A review is [@ford1992].

# Koopman spectrum
With $\alpha = \beta = 0$ the eigenvalues are $\pm i\omega_{k}$ and their integer combinations. The nonlinear chain keeps only the energy as an exact eigenfunction; slow spreading appears as a broadening of the linear lines.
