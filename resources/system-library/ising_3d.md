$$
E = -J\sum_{\langle i,j\rangle}s_{i}s_{j} - h\sum_{i}s_{i},\quad s_{i} = \pm 1
$$

# State and dynamics
A periodic $L\times L\times L$ cubic lattice, six neighbours per spin. A sweep is $L^{3}$ Metropolis attempts [@metropolis1953]; magnetization and energy per spin are recorded.

# Derivation
As in two dimensions: exchange-coupled moments with a strong easy axis. By universality the critical behaviour is shared by uniaxial magnets, the liquid-vapour critical point of simple fluids and the demixing of binary liquids, since only dimension and the symmetry of the order parameter matter [@pelissetto2002].

# Dimensionless groups
$J/T$, $h/T$ and $L/\xi$, with the same meaning as on the square lattice: coupling and field over thermal energy, size over correlation length.

# Critical point
No exact solution is known. Precise simulations give [@ferrenberg2018]
$$
\frac{J}{T_{c}} = 0.221654626,\quad \frac{T_{c}}{J} \approx 4.5115
$$
The exponents follow from the conformal bootstrap [@kos2016]:
$$
\nu = 0.62997,\quad \eta = 0.03630,\quad \beta = \frac{\nu(1 + \eta)}{2} \approx 0.3264
$$
Mean-field theory would give $T_{c} = 6J$, $\nu = 1/2$, $\beta = 1/2$; its exponents hold above four dimensions.

# Scaling laws
Near the transition, with $t = (T - T_{c})/T_{c}$:
$$
\xi \propto |t|^{-\nu},\quad m \propto (-t)^{\beta}
m(T,L) = L^{-\beta/\nu}M\left(t L^{1/\nu}\right)
$$
Plotting $m L^{\beta/\nu}$ against $tL^{1/\nu}$ for several sizes should give one curve. Corrections decay slowly, about as $L^{-0.83}$.

# Simulation remarks
Single-spin dynamics slows down as $L^{z}$ with $z$ close to 2. The recorded averages are observables of a Markov chain, not a closed deterministic system. History of the model: [@brush1967].
