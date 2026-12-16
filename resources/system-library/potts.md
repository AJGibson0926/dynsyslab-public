$$
E = -J\sum_{\langle i,j\rangle}\delta(s_{i},s_{j}) - h\sum_{i}\delta(s_{i},0),\quad s_{i} \in \{0,\ldots,q - 1\}
$$

# State and dynamics
A periodic square lattice with $q$ states per site. A sweep makes $L^{2}$ attempts to give a spin a randomly drawn state, with Metropolis acceptance [@metropolis1953]. An order parameter and the energy per site are recorded; the field favours state 0.

# Derivation
Potts [@potts1952], following a suggestion of Domb, replaced the two spin states by $q$ equivalent ones, so the symmetry is the permutation group $S_{q}$. With $q = 2$ the model is Ising's, since $\delta(s,s') = (1 + ss')/2$ in spins of value $\pm 1$; the couplings are related by $J_{\mathrm{Potts}} = 2J_{\mathrm{Ising}}$. The limit $q \to 1$ gives bond percolation. Physical realizations are adsorbed monolayers ($q = 3$, 4), and, for large $q$, grain growth and cellular patterns.

# Dimensionless groups
$J/T$, $h/T$, the number of states $q$, and $L/\xi$. Unlike the others, $q$ changes the nature of the transition.

# Exact results
On the square lattice without field, self-duality gives
$$
\frac{T_{c}}{J} = \frac{1}{\ln(1 + \sqrt{q})}
$$
which is 1.1346 for $q = 2$, 0.9950 for $q = 3$ and 0.7012 for $q = 10$. Baxter [@baxter1973] showed that the transition is *first order* for $q > 4$, with a latent heat; for $q \le 4$ it is *continuous*. At $q = 5$ the latent heat is so small that moderate lattices look critical. Exponents: $\nu = 5/6$, $\beta = 1/9$ for $q = 3$; $\nu = 2/3$, $\beta = 1/12$ for $q = 4$. Review: [@wu1982].

# Simulation remarks
At a first-order transition phases coexist, the energy histogram has two peaks, and the time to tunnel between them grows exponentially with $L$; runs show hysteresis. In the ordered phase any of the $q$ states may dominate. After a quench, domains of many states meet in triple junctions and coarsen.

# Scope
As for the Ising model, the recorded averages belong to a Markov chain and are not a deterministic system.
