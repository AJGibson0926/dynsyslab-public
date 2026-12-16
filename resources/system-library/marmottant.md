$$
\rho\left(R\ddot{R} + \frac{3}{2}\dot{R}^{2}\right) = p_{g0}\left(\frac{R}{R_{0}}\right)^{-3\kappa}\left(1 - \frac{3\kappa\dot{R}}{c}\right) - p_{0} - p_{c}(t) - \frac{2\sigma(R)}{R} - \frac{4\mu\dot{R}}{R} - \frac{4\kappa_{s}\dot{R}}{R^{2}}
$$

# State space
With $r = R/R_{0}$ and time in units of $t_{s}$:
$$
\dot{r} = v
\dot{v} = \frac{1}{r}\left[\mathrm{Eu}\,\Pi_{g}r^{-3\kappa}(1 - 3\kappa \mathrm{Ma}\,v) - \mathrm{Eu}\left(1 + u + \frac{2\sigma(r)}{p_{0}R_{0}r} + \frac{\Pi_{\mu}v}{r} + \frac{\Pi_{s}v}{r^{2}}\right) - \frac{3}{2}v^{2}\right]
$$
With the linear shell law the rupture state is a third, discrete variable: once broken, the shell carries the tension of a free interface until the radius falls below the rupture radius.

# Derivation
The liquid is the one of the Rayleigh-Plesset equation. The coating enters the normal stress balance in two ways [@marmottant2005]:
- an effective surface tension $\sigma(R)$ that depends on the area per lipid molecule;
- a surface dilatational viscosity $\kappa_{s}$. The area of the shell changes at the relative rate $2\dot{R}/R$, which adds the stress $4\kappa_{s}\dot{R}/R^{2}$.
The factor $1 - 3\kappa\dot{R}/c$ is the first-order effect of liquid compressibility on the gas pressure and provides radiation damping.

# Shell law
$$
\sigma(R) = 0,\quad R \le R_{b}
\sigma(R) = \chi\left(\frac{R^{2}}{R_{b}^{2}} - 1\right),\quad R_{b} \le R \le R_{\mathrm{break}}
\sigma(R) = \sigma_{w},\quad \text{ruptured}
$$
A lipid monolayer compressed below its buckling area folds out of plane and carries no tension. Stretched, it is elastic with compression modulus $\chi$. Beyond a critical tension $\sigma_{c}$ it breaks, at $R_{\mathrm{break}} = R_{b}\sqrt{1 + \sigma_{c}/\chi}$, and exposes the gas to water. The broken interface returns to the elastic law below $R_{r} = R_{b}\sqrt{1 + \sigma_{w}/\chi}$. Two smoothed laws, a cubic sigmoid and a Gompertz curve, are available for work that needs derivatives.

# Dimensionless groups
- $\mathrm{Eu} = p_{0}t_{s}^{2}/(\rho R_{0}^{2})$: Euler number, ambient pressure over liquid inertia.
- $\Pi_{g} = p_{g0}/p_{0}$: gas pressure at rest; one when the shell is stress-free at rest.
- $\Pi_{\mu} = 4\mu/(p_{0}t_{s})$ and $\Pi_{s} = 4\kappa_{s}/(p_{0}R_{0}t_{s})$: viscous stress in the liquid and in the shell over ambient pressure. Their ratio $\kappa_{s}/(\mu R_{0})$, a Boussinesq number, is about 15 for $\kappa_{s} = 15$ nN s/m and a 1 μm bubble, so the shell dominates the damping.
- $\mathrm{Ma} = R_{0}/(c\,t_{s})$: acoustic Mach number.
- $R_{b}/R_{0}$, $R_{r}/R_{0}$, $R_{\mathrm{break}}/R_{0}$: the buckling, rupture and breaking radii.
The time $t_{s}$ is twice the natural period of the uncoated bubble of the same size.

# Dynamics
In the elastic range the natural frequency is raised by the shell:
$$
f_{0} = \frac{1}{2\pi R_{0}}\sqrt{\frac{1}{\rho}\left(3\kappa p_{0} + \frac{2(3\kappa - 1)\sigma(R_{0})}{R_{0}} + \frac{4\chi R_{0}}{R_{b}^{2}}\right)}
$$
When $R_{b} = R_{0}$ the equilibrium sits on the kink of the shell law. Expansion then meets a stiff elastic film and compression a slack one, which produces *compression-only* behaviour, a strong second harmonic and a subharmonic at very low pressure. The field is only continuous there, so linear theory and smooth Koopman eigenfunctions exist on each side separately and not across the kink.

# Scope
The model is spherical; shell parameters depend on bubble size and history in experiments. Earlier coated-bubble models with a permanently elastic shell are those of de Jong [@dejong1994] and Church [@church1995]. It is used for phospholipid-coated ultrasound contrast agents with radii of 1 to 5 μm.
