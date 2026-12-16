$$
r(\theta,t) = R(t) + \sum_{n=2}^{5}a_{n}(t)P_{n}(\cos\theta),\quad z(t)\text{: position of the centre}
$$

# State space
Twelve variables: the radius, the axial position, the amplitudes of the Legendre modes 2 to 5, and their rates. Lengths are scaled by $R_{0}$ and time by the natural period $t_{s}$.
$$
\left(r,\dot{r},x,\dot{x},a_{2},\dot{a}_{2},a_{3},\dot{a}_{3},a_{4},\dot{a}_{4},a_{5},\dot{a}_{5}\right)
$$
The radius obeys a Rayleigh-Plesset equation with first-order compressibility. The translation obeys
$$
\ddot{x} = -\left(\frac{3\dot{r}}{r} + \frac{18\nu}{r^{2}}\right)W + A(t)
$$
with $W$ the bubble's velocity relative to the liquid, $A$ the acoustic forcing, three times the acceleration of the liquid because the bubble has only its added mass, and $\nu$ the kinematic viscosity in units of $R_{0}^{2}/t_{s}$. The shape modes obey linear equations with coefficients that depend on time,
$$
\ddot{a}_{n} + \frac{3\dot{r}}{r}\dot{a}_{n} + K_{n}(t)a_{n} = \text{coupling to } a_{n\pm 1},\,a_{n\pm 2}
K_{n} = \frac{(n-1)(n+1)(n+2)\sigma}{\rho r^{3}} - \frac{(n-1)\ddot{r}}{r} - \frac{9n(n+1)^{2}}{2(2n-1)(2n+3)}\frac{W^{2}}{r^{2}}
$$
and translation drives mode 2 directly with the term $-9W^{2}/(4r)$.

# Derivation
The liquid motion is a potential flow outside a slightly deformed sphere that translates along the axis of the sound field. Expand the potential and the interface in Legendre polynomials, impose the kinematic condition and the normal stress balance, and keep terms linear in the $a_{n}$ but quadratic in the translation [@reddy2002shape]. Three effects follow:
- A translating bubble carries an added mass of half the displaced liquid, $\frac{2}{3}\pi\rho R^{3}$. Its momentum is conserved while the radius shrinks, so the velocity grows as $R^{-3}$ in collapse: the term $3\dot{r}/r$.
- Drag is Levich's potential-flow value $12\pi\mu R W$, which gives $18\nu/r^{2}$ after division by the added mass.
- The dynamic pressure of the relative flow is lowest at the equator. It flattens the bubble (mode 2) and couples neighbouring modes.

# Assumptions
Small deformation, axial symmetry, a wavelength long against the radius, and irrotational flow. The shape equations contain *no viscous damping*, so free shape oscillations of a resting bubble do not decay. For viscous shape modes see the Liu model and Prosperetti's theory [@prosperetti1977]. The gas law switches from polytropic ($r < 1$) to isothermal ($r > 1$).

# Dimensionless groups
- $\mathrm{Eu} = p_{0}t_{s}^{2}/(\rho R_{0}^{2})$: ambient pressure over liquid inertia.
- $2\sigma/(p_{0}R_{0})$: capillary over ambient pressure. Multiplied by $\mathrm{Eu}$ it sets the shape frequencies.
- $4\mu/(p_{0}t_{s})$: viscous over ambient pressure.
- $\mathrm{Ma} = R_{0}/(c\,t_{s})$ for the liquid and the gas: compressibility.
- $\omega t_{s}$ and $kR_{0}$: driving frequency over natural frequency, and bubble size over wavelength. The model needs $kR_{0}$ small.

# Shape instability
At rest the modes have Lamb's frequencies
$$
\omega_{n}^{2} = \frac{(n-1)(n+1)(n+2)\sigma}{\rho R_{0}^{3}}
$$
Under a periodic pulsation each mode obeys a Hill equation, so it is parametrically unstable near $\omega_{n} = m\omega/2$, $m = 1,2,\ldots$. During a violent collapse $\ddot{r}$ is large and positive at minimum radius, $K_{n}$ turns negative and the Rayleigh-Taylor mechanism amplifies every mode; Plesset [@plesset1954] gave this result without translation. Translation lowers the threshold further, and collapse with translation feeds energy from the radial motion into the jet-like motion of the centre [@reddy2002coupled], [@doinikov2004].
