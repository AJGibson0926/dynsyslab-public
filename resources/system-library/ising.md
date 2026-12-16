$$
E = -J\sum_{\langle i,j\rangle}s_{i}s_{j} - h\sum_{i}s_{i},\quad s_{i} = \pm 1
$$

# State and dynamics
An $L\times L$ square lattice with periodic boundaries. The recorded quantities are the magnetization and the energy per spin. A sweep is $L^{2}$ attempts to flip a spin, accepted with the Metropolis probability [@metropolis1953]
$$
P = \min\left(1,\,e^{-\Delta E/T}\right),\quad \Delta E = 2s_{i}\left(J\sum_{j}s_{j} + h\right)
$$
This is a Markov chain with the Boltzmann distribution as its stationary state. The energy function has no dynamics of its own: the sequence of states is a property of the algorithm, close to Glauber's kinetic model [@glauber1963].

# Derivation
The strongly anisotropic limit of exchange-coupled magnetic moments that can only point up or down. $J$ is an electrostatic exchange energy and not a magnetic dipole interaction. Lenz proposed the model in 1920; Ising [@ising1925] solved the chain and found no transition. The model equally describes a lattice gas and a binary alloy [@brush1967].

# Dimensionless groups
With Boltzmann's constant set to one:
- $J/T$: coupling over thermal energy.
- $h/T$: field over thermal energy.
- $L/\xi$: system size over correlation length. Finite-size scaling is the dependence on this ratio.

# Exact results at zero field
$$
\frac{T_{c}}{J} = \frac{2}{\ln(1 + \sqrt{2})} \approx 2.2692
m = \left[1 - \sinh^{-4}\left(\frac{2J}{T}\right)\right]^{1/8},\quad T < T_{c}
$$
from Onsager [@onsager1944] and Yang [@yang1952]. The critical exponents are $\nu = 1$, $\beta = 1/8$, $\gamma = 7/4$, and $\alpha = 0$ with a logarithmic divergence of the specific heat.

# Simulation remarks
At $T_{c}$ the correlation time grows as $L^{z}$ with $z$ near 2.17 for single-spin flips [@nightingale1996], so averages need many sweeps. Below $T_{c}$ a finite system reverses its magnetization at random; use $|m|$. A quench from high temperature coarsens, with domains that grow as $t^{1/2}$.

# Koopman and transfer operators
The chain has a stochastic transition matrix. Its second eigenvalue gives the slowest relaxation time, and at low temperature the matching eigenfunction is close to the sign of the magnetization. Recorded averages are projections of this linear evolution and are not a closed deterministic system.
