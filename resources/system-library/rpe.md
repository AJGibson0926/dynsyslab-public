$$
R\ddot{R} + \frac{3}{2}\dot{R}^{2} = \frac{1}{\rho}\left[p_{g0}\left(\frac{R_{0}}{R}\right)^{3\kappa} + p_{v} - p_{0} - p_{c}(t) - \frac{2\sigma}{R} - \frac{4\mu\dot{R}}{R}\right]
$$

# State space
The state is the radius and its rate, scaled by the equilibrium radius $R_{0}$ and the period $t_{s}$ of small free oscillations: $r = R/R_{0}$, $\tau = t/t_{s}$.
$$
\dot{r} = v
\dot{v} = \frac{1}{r}\left[G r^{-3\kappa} + P_{v} - P_{a} - \frac{S}{r} - \frac{M v}{r} - \frac{3}{2}v^{2} - P_{a}u(\tau)\right]
$$
The input $u = p_{c}/p_{0}$ is the applied pressure, positive in compression with the default sign. The model is valid for $r > 0$ only; the solver stops a trajectory at $r = 0.01$.

# Derivation
Take one spherical bubble at rest in an unbounded, incompressible liquid. Mass conservation with the interface moving at $\dot{R}$ fixes the whole velocity field, $u(r,t) = R^{2}\dot{R}/r^{2}$, which is irrotational with potential $\phi = -R^{2}\dot{R}/r$. The viscous term of the Navier-Stokes equation vanishes identically for this field, so the unsteady Bernoulli equation holds between the wall and infinity even in a viscous liquid:
$$
\frac{p(R,t) - p_{\infty}(t)}{\rho} = R\ddot{R} + \frac{3}{2}\dot{R}^{2}
$$
Viscosity enters through the boundary only. The normal stress balance at the interface, with viscous stress $2\mu\,\partial u/\partial r = -4\mu\dot{R}/R$, gives
$$
p(R,t) = p_{B}(t) - \frac{2\sigma}{R} - \frac{4\mu\dot{R}}{R}
$$
The content is a polytropic gas with vapour at constant pressure, $p_{B} = p_{g0}(R_{0}/R)^{3\kappa} + p_{v}$, and equilibrium sets $p_{g0} = p_{0} - p_{v} + 2\sigma/R_{0}$. Rayleigh [@rayleigh1917] treated the empty cavity in an inviscid liquid; Plesset [@plesset1949] added surface tension and a variable driving pressure, and the viscous wall stress followed soon after. Reviews: [@plesset1977], [@lauterborn2010].

# Assumptions and their limits
- *Spherical symmetry.* Fails when shape modes are parametrically unstable or near a wall; see the Reddy-Szeri and Liu models.
- *Incompressible liquid.* Requires a small wall Mach number $|\dot{R}|/c$. Radiation damping is absent; strong collapses need a Keller-Miksis type equation [@keller1980].
- *Uniform polytropic gas.* One exponent $\kappa$, from 1 (isothermal) to $\gamma$ (adiabatic), replaces heat conduction, so thermal damping is absent too.
- *Constant vapour pressure and gas mass.* No evaporation kinetics, diffusion or rectified growth.

# Dimensionless groups
Pressures are scaled by the inertial pressure $P = \rho R_{0}^{2}/t_{s}^{2}$.
- $G = p_{g0}/P$: gas stiffness against liquid inertia.
- $P_{a} = p_{0}/P$: an Euler number, ambient pressure over inertial pressure; $P_{v} = p_{v}/P$ is the same for the vapour.
- $S = 2\sigma/(R_{0}P)$: an inverse Weber number, capillary over inertial pressure. It matters below about $R_{0} = 2\sigma/p_{0}$, which is 1.5 μm in water.
- $M = 4\mu t_{s}/(\rho R_{0}^{2})$: an inverse Reynolds number, the period over the viscous diffusion time. Small oscillations decay at the rate $M/2$.
Equilibrium at $r = 1$ requires $G + P_{v} = P_{a} + S$, and because $t_{s}$ is the natural period, $3\kappa G - S = 4\pi^{2}$. Three of the five groups and $\kappa$ are therefore independent.

# Linear oscillation and spectrum
The natural frequency is
$$
f_{0} = \frac{1}{2\pi R_{0}}\sqrt{\frac{1}{\rho}\left(3\kappa p_{g0} - \frac{2\sigma}{R_{0}}\right)}
$$
Without surface tension and vapour this is Minnaert's result [@minnaert1933]; for air in water $f_{0}R_{0}$ is about 3 m/s. In model time the eigenvalues at equilibrium are $\lambda = -M/2 \pm i\sqrt{4\pi^{2} - M^{2}/4}$. They are also the principal Koopman eigenvalues on the basin of the equilibrium. Large bubbles soften: the resonance bends to lower frequency as the amplitude grows, with harmonic and subharmonic resonances [@lauterborn2010].

# Energy
Without viscosity and input, multiplying by $r^{2}v$ integrates the equation:
$$
E = \frac{1}{2}r^{3}v^{2} + \frac{G r^{3(1-\kappa)}}{3(\kappa - 1)} + \frac{P_{a} - P_{v}}{3}r^{3} + \frac{S}{2}r^{2}
$$
For $\kappa = 1$ the gas term becomes $-G\ln r$. Viscosity dissipates at the rate $M r v^{2}$. An empty cavity collapses from rest in the Rayleigh time $0.915\,R_{0}\sqrt{\rho/(p_{0} - p_{v})}$ [@rayleigh1917]; closed forms for gas-filled cases use Weierstrass functions [@kudryashov2014]; they are given under Koopman spectrum.

# Koopman spectrum
The answer depends on viscosity. Without viscosity every orbit is periodic and the spectrum is continuous; with any viscosity every orbit spirals into $r = 1$ and the spectrum is a discrete lattice. Both descriptions are complete in the sense stated below.

*Damped case, $M > 0$.* Let $\lambda = -M/2 + i\sqrt{4\pi^{2} - M^{2}/4}$ and let $\ell$ be the left eigenvector coordinate of the linearization at $r = 1$. The principal eigenfunction is the Laplace average
$$
\psi(x) = \lim_{t\to\infty} e^{-\lambda t}\,\ell(\varphi_{t}x)
\psi(\varphi_{t}x) = e^{\lambda t}\psi(x)
$$
and its products $\psi^{m}\bar{\psi}^{n}$ ($m, n \ge 0$) are eigenfunctions with eigenvalues $m\lambda + n\bar{\lambda}$ [@mezic2020].

*Why nothing is missing.* Without a regularity requirement there are too many eigenfunctions: if $\tau(x)$ and $\sigma(x)$ are the time and point at which the orbit of $x$ crosses a small circle around $r = 1$, then $e^{-\mu\tau(x)}g(\sigma(x))$ is an eigenfunction for every $\mu$ and every function $g$ on the circle. Regularity at the equilibrium removes them. Continuous eigenfunctions allow the half plane $\mathrm{Re}\,\mu < 0$, $C^{k}$ ones allow $\mathrm{Re}\,\mu < k\,\mathrm{Re}\,\lambda$ plus the lattice, and $C^{\infty}$ ones allow the lattice only. The last statement is the completeness theorem of Kvalheim and Revzen [@kvalheim2021]: for a $C^{\infty}$ field whose linearization is diagonalizable and non-resonant, every $C^{\infty}$ eigenfunction on the basin is a polynomial in the principal eigenfunctions and their conjugates. The RPE field is analytic for $r > 0$, the two eigenvalues are distinct, and a planar focus is never resonant (a sum of two or more of the rates has a larger real part). The basin is the whole phase space: viscosity makes $E$ decrease at the rate $M r v^{2}$, its sublevel sets are compact in $r > 0$ for $\kappa \ge 1$, and the only invariant set with $v = 0$ is the equilibrium, so LaSalle's principle [@lasalle1960] sends every orbit to $r = 1$. Hence on all of $r > 0$ the smooth Koopman eigenvalues are exactly $m\lambda + n\bar{\lambda}$, and eigenvalue 0 has only the constants as eigenfunctions. Two cautions: the expansion of an observable in powers of $\psi$ and $\bar{\psi}$ is guaranteed to converge only near the equilibrium, and on $L^{2}$ the operator is not normal and its spectrum is a half plane, so a small ResDMD residual supports the lattice without certifying it.

*Undamped case, $M = 0$: the elliptic solution.* The energy $E$ above is conserved. For $\kappa = 4/3$ put $q = 1/r$ and introduce the Sundman time $s$ with $dt = r^{2}\,ds$. The energy becomes a quartic, so $q(s)$ is an elliptic function:
$$
\left(\frac{dq}{ds}\right)^{2} = Q(q) = -2Gq^{4} + 2Eq^{3} - Sq - \tfrac{2}{3}(P_{a} - P_{v})
$$
If $q_{0}$ is a root of $Q$ (a turning point), then, with $\wp$ the Weierstrass function of the two invariants of $Q$,
$$
q = q_{0} + \frac{Q'(q_{0})}{4\wp(s - s_{0}) - Q''(q_{0})/6}
$$
For $\kappa = 3/2$ and $S = 0$, the choice $q = r^{-3/2}$ and $dt = r^{5/2}\,ds$ gives a cubic, solved directly:
$$
\left(\frac{dq}{ds}\right)^{2} = -3Gq^{3} + \tfrac{9}{2}Eq^{2} - \tfrac{3}{2}(P_{a} - P_{v})
q = \frac{E}{2G} - \frac{4}{3G}\,\wp\left(s - s_{0};\ \tfrac{27E^{2}}{16},\ \tfrac{27G^{2}(P_{a} - P_{v})}{32} - \tfrac{27E^{3}}{64}\right)
$$
Physical time is the clock $t = \int r^{2}\,ds$ (or $\int r^{5/2}\,ds$), so the period is an elliptic integral; for $\kappa = 4/3$ it is $T(E) = 2\int dq/(q^{2}\sqrt{Q(q)})$ between the two positive roots of $Q$ [@kudryashov2014] [@mancas2016]. DynSysLab evaluates this solution as the analytic family *rpe-inviscid-elliptic*, inverting the clock numerically.

*Undamped case: the spectrum.* Let $(I, \theta)$ be action and angle on the annulus of periodic orbits and $\Omega(I) = 2\pi/T$ the frequency, equal to $2\pi$ at the centre and falling toward 0 at large amplitude. An eigenfunction must satisfy $e^{\mu T} = 1$ on each orbit where it is nonzero, so $\mu = in\Omega(I)$ there. Because $\Omega$ is analytic and not constant, each level set of $n\Omega$ with $n \ne 0$ is a discrete set of orbits, and a function living on isolated orbits is neither continuous nor nonzero in $L^{2}$. So the only continuous or $L^{2}$ eigenfunctions are the invariants $F(E)$ with eigenvalue 0. That eigenspace is infinite dimensional: every function of the energy belongs to it, not only the constants. The same holds for the sampled map with eigenvalue 1, since the levels where the step is a rational rotation are countable and an irrational rotation is ergodic. The rest of the spectrum is continuous. In action and angle the Koopman group is multiplication, $a(I)e^{in\theta} \mapsto e^{in\Omega(I)t}a(I)e^{in\theta}$, so by the spectral theorem its spectrum is the atom at 0 together with the bands $in(0, 2\pi]$, with generalized eigenfunctions $\delta(I - I_{0})e^{in\theta}$ [@mezic2020]. An observable with Fourier coefficients $c_{n}(I)$ along each orbit has spectral density
$$
\rho(\omega) = \sum_{n} \frac{2\pi\lvert c_{n}(I)\rvert^{2}}{\lvert n\Omega'(I)\rvert}\text{ at } n\Omega(I) = \omega
$$
Each frequency $\omega$ is reached by every band with $n \ge \omega/2\pi$, so the continuous spectrum has infinite multiplicity.

*Monotone twist.* The density formula needs $\Omega'(I) \ne 0$; in fact the period increases strictly with energy, so $\Omega$ falls monotonically. In the unit-mass coordinate $x = \tfrac{2}{5}r^{5/2}$ the energy is $\tfrac12\dot{x}^{2} + V(x)$; write $V(X(u)) = u^{2}/2$ with $u$ taking the sign of $r - 1$. Then $T(h) = 2\int_{-\pi/2}^{\pi/2} X'(h\sin\phi)\,d\phi$ with $h = \sqrt{2E}$, so
$$
T'(h) = 2\int_{0}^{\pi/2} D(h\sin\phi)\sin\phi\,d\phi
D(u) = X''(u) - X''(-u)
$$
and $D > 0$ implies $dT/dE > 0$, hence $d\Omega/dI = -4\pi^{2}T'(E)/T^{3} < 0$. The simpler sufficient conditions fail here (Chicone's convexity of $V/V'^{2}$ [@chicone1987], and convexity of $X'$, both break from $r \approx 1.49$), but $D > 0$ itself holds. A computer-assisted interval proof establishes $D > 0$ for every orbit, and hence the monotone twist, for all eleven gas presets in the catalogue (polytropic exponent from 1.095 to 4/3). It combines an order-12 Taylor model near the equilibrium, about 2,200 interval boxes for $1.02 \le r_{+} \le 50$, and an asymptotic bound for larger orbits.

*Vanishing viscosity.* As $M \to 0$ the smooth eigenvalues $-(M/2)(m + n) + i(m - n)\,\mathrm{Im}\,\lambda$ pile up on the horizontal rays through the band edges $2\pi i k$, spaced $M$ apart; they do not move onto the bands, and no smooth eigenvalue comes near a band point $ik\Omega(I)$ unless $k\Omega(I)$ is a multiple of $2\pi$. Every point $i\omega$ of the imaginary axis is nevertheless approximate spectrum, with residual of exact order $M$: on a fixed band of orbits there are smooth functions that evolve like $e^{i\omega t}$ with error of order $t\,M$, and no better order is possible. The rest of the axis comes from eigenfunctions that are singular at the equilibrium, such as $\psi^{n}\lvert\psi\rvert^{s}$; as $M \to 0$ they concentrate on the orbit where $n\Omega(I) = \omega$. Under the monotone twist the damped resolvent pairings $\int_0^\infty e^{-i\omega t}\langle g \circ \varphi_t, \eta\rangle\,dt$ converge to the undamped spectral density: dissipation acts as limiting absorption. The lattice eigenfunctions themselves tend weakly to zero, because the phase of $\psi$ winds across the orbits at a rate of order $M^{-1}$. This winding is the twist that the controller's twist-removal option takes out.

# Blake threshold
For an isothermal gas the static balance has a fold at the radius $R_{c}$, beyond which no equilibrium exists and the bubble grows without bound:
$$
R_{c} = \sqrt{\frac{3R_{0}^{3}p_{g0}}{2\sigma}}
p_{B} = p_{0} - p_{v} + \frac{4\sigma}{3R_{c}}
$$
Here $p_{B}$ is the tension amplitude needed quasi-statically. Close to it the forced equation reduces to a driven escape problem, where Melnikov's method gives the dynamic threshold [@harkin1999].

# Acoustic emission
The far-field pressure radiated at distance $d$ is $p_{\mathrm{rad}} = \rho(R^{2}\ddot{R} + 2R\dot{R}^{2})/d$, the second derivative of the volume. DynSysLab offers it, multiplied by the distance, as the observable *far-field acoustic echo*.
