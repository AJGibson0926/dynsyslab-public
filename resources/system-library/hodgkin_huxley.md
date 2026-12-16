$$
C\dot{V} = I - g_{\mathrm{Na}}m^{3}h(V - E_{\mathrm{Na}}) - g_{K}n^{4}(V - E_{K}) - g_{L}(V - E_{L})
\dot{y} = \alpha_{y}(V)(1 - y) - \beta_{y}(V)y,\quad y \in \{m,h,n\}
$$

# State space
$(V,m,h,n)$ with $V$ in mV, currents in μA/cm² and conductances in mS/cm². The rates are per millisecond, as published, and the solver's time is in *seconds*, so every equation carries a factor of 1000. The input is added to $I$.

# Derivation
The membrane is a capacitor in parallel with ionic conductances. Each ion flows down its electrochemical gradient, with a driving force measured from its Nernst potential. Hodgkin and Huxley [@hodgkin1952] clamped the voltage of the squid giant axon, separated sodium and potassium currents by replacing sodium in the bath, and fitted conductances that rise and fall by independent two-state gates. Three activating gates and one inactivating gate control sodium, four activating gates potassium. The space clamp makes the voltage uniform; without it a diffusion term gives the propagating action potential.

# Gating rates
With $V$ in mV, rest near $-65$:
$$
\alpha_{m} = \frac{0.1(V + 40)}{1 - e^{-(V + 40)/10}},\quad \beta_{m} = 4e^{-(V + 65)/18}
\alpha_{h} = 0.07e^{-(V + 65)/20},\quad \beta_{h} = \frac{1}{1 + e^{-(V + 35)/10}}
\alpha_{n} = \frac{0.01(V + 55)}{1 - e^{-(V + 55)/10}},\quad \beta_{n} = 0.125e^{-(V + 65)/80}
$$
Defaults: $C = 1$, $g_{\mathrm{Na}} = 120$, $g_{K} = 36$, $g_{L} = 0.3$, $E_{\mathrm{Na}} = 50$, $E_{K} = -77$, $E_{L} = -54.387$. The rates belong to 6.3 °C; at other temperatures they scale by about a factor of 3 per 10 degrees.

# Time scales and groups
- $C/g$: membrane time, from about 1.5 ms at rest to below 0.1 ms at the peak of the sodium conductance.
- $\tau_{y} = 1/(\alpha_{y} + \beta_{y})$: below about 0.5 ms for $m$, 1 to 9 ms for $h$ and $n$. Their ratio to $C/g$ is the small parameter: $V$ and $m$ are fast, $h$ and $n$ slow.
- $g_{\mathrm{Na}}/g_{L}$, $g_{K}/g_{L}$ and $I/(g_{L}|E_{L} - E_{K}|)$: excitability and drive.
Two reductions follow: $m$ at its equilibrium value, and $h + n$ roughly constant. Together they give a planar excitable system.

# Dynamics
The resting state is excitable: a short pulse above threshold triggers a full spike, followed by a refractory period while $h$ recovers and $n$ decays. With constant current, repetitive firing starts at finite frequency. The responsible Hopf bifurcation is subcritical and lies near 9.8 μA/cm², while stable firing already exists from about 6.3, so rest and firing coexist between them [@rinzel1980]. Firing ends in a supercritical Hopf bifurcation near 154.

# Koopman spectrum
Closed forms exist in the passive limit $g_{\mathrm{Na}} = g_{K} = 0$ only, where $V$ relaxes to its rest value at the rate $g_{L}/C$. In general the linearization at rest gives the principal eigenvalues, and in the firing regime the cycle gives the phase.
