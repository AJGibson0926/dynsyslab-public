$$
r(\theta,t) = R(t) + \sum_{k=2}^{4}a_{k}(t)P_{k}(\cos\theta)
\rho\left(R\ddot{R} + \frac{3}{2}\dot{R}^{2}\right) = p_{g0}\left(\frac{R_{0}}{R}\right)^{3\kappa} + p_{v} - p_{0} - p_{c} - \frac{2\sigma}{R} - \frac{4\mu\dot{R}}{R} - \frac{2G_{s}(R^{6} - R_{0}^{6})}{R^{7}} - \frac{4\mu_{s}\dot{R}}{R^{2}}
$$

# State space
Fourteen variables: radius and rate, and for each shape mode $k = 2,3,4$ a *normal* amplitude $a_{k}$ and a *tangential* amplitude $b_{k}$ of the coating, with their rates.
$$
\left(r,\dot{r},\,a_{2},\dot{a}_{2},b_{2},\dot{b}_{2},\,a_{3},\dot{a}_{3},b_{3},\dot{b}_{3},\,a_{4},\dot{a}_{4},b_{4},\dot{b}_{4}\right)
$$
Lengths are scaled by $R_{0}$ and time by the natural period of the uncoated bubble. The shape equations are linear in $a_{k}$, $b_{k}$ with coefficients that depend on $R$, $\dot{R}$ and $\ddot{R}$.

# Derivation
The coating is a thin neo-Hookean membrane with shear modulus $G_{s}$, surface viscosity $\mu_{s}$ and Love bending modulus $G_{b}$ [@liu2012], [@liu2016]. The liquid is viscous and the flow around the deformed bubble is split into a potential part and a vortical boundary layer, as in Prosperetti's theory of viscous shape modes [@prosperetti1977]. Three conditions hold at the interface for every mode:
- normal stress: gas pressure, surface tension, membrane tension and bending against liquid pressure and viscous stress;
- tangential stress: shear of the liquid against membrane shear;
- no slip: the liquid moves with the coating. This is what makes $b_{k}$ a dynamic variable; a free bubble has no such condition.
The vorticity obeys a diffusion equation, so the exact problem has memory. DynSysLab closes it with the linear response of the boundary layer at the mode's own frequency, which gives
$$
T(R) = R\left(c_{1}V + c_{2}\dot{V}\right)
c_{1} = \sqrt{\frac{\omega_{k}}{2\nu}} + \frac{k}{R},\quad c_{2} = \frac{1}{\sqrt{2\nu\omega_{k}}}
$$
where $V$ is the slip that the potential flow alone would leave. The first term is a layer of thickness $\sqrt{2\nu/\omega_{k}}$, the second an added mass on the tangential motion. The balances used here also keep two prestress terms, of order $\tau_{0}a_{k}/R^{2}$ with $\tau_{0} = G_{s}(1 - R_{0}^{6}/R^{6}) + 2\mu_{s}\dot{R}/R$, which vanish at rest and are absent from the published equations.

# Dimensionless groups
- $G_{s}/(p_{0}R_{0})$: membrane elasticity over ambient pressure; an elastocapillary number in which $G_{s}$ replaces surface tension.
- $G_{b}/(G_{s}R_{0}^{2})$: bending over shear, about $2 \times 10^{-3}$ for the defaults. Bending matters more for short waves, as $k^{2}$.
- $\mu_{s}/(\mu R_{0})$: Boussinesq number, surface over bulk viscous stress.
- $\delta_{k}/R_{0} = \sqrt{2\nu/\omega_{k}}/R_{0}$: boundary-layer thickness. The closure needs it small.

# Frequencies
The radial mode is stiffened by the membrane:
$$
\omega_{0}^{2} = \frac{1}{\rho R_{0}^{2}}\left(3\kappa p_{g0} - \frac{2\sigma}{R_{0}} + \frac{12G_{s}}{R_{0}}\right)
$$
and damped at the rate $2\mu/(\rho R_{0}^{2}) + 2\mu_{s}/(\rho R_{0}^{3})$. In the limit without viscosity the shape modes follow Lamb's law with an effective tension,
$$
\omega_{k}^{2} = \frac{(k-1)(k+1)(k+2)}{\rho R_{0}^{3}}\left(\sigma + \sigma_{k}\right)
$$
where $\sigma_{k}$ collects membrane shear and bending. Each mode has two pairs of eigenvalues: a weakly damped shape oscillation and a fast, strongly damped tangential one.

# Shape instability
A radial pulsation modulates the shape frequencies, so a mode grows when $2\omega_{k}$ is near a multiple of the driving frequency and the modulation exceeds the viscous threshold. A membrane shifts the unstable bands to higher frequency and damps them [@liu2012], [@liu2016]. Translation, left out here, couples neighbouring modes [@liu2018].

# Scope
Linear in the shape amplitudes: it predicts onset and growth rates, not saturated shapes or break-up. The coating is stress-free at $R_{0}$ and never buckles.
