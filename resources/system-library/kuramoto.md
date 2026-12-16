$$
\dot{\theta}_{i} = \omega_{i} + \frac{K}{N}\sum_{j=1}^{N}\sin\left(\theta_{j} - \theta_{i}\right)
$$

# State space
$N$ unwrapped phases. The natural frequencies are evenly spaced over $[-\Delta,\Delta]$; the input adds the same rate to every phase.

# Derivation
Each unit is a self-sustained oscillator whose orbit stays near its limit cycle. If coupling is weak against the attraction of the cycle, the amplitudes can be eliminated and only phases remain. Averaging over the fast rotation keeps interactions that depend on phase *differences*; Kuramoto [@kuramoto1975] retained the first harmonic and all-to-all coupling of strength $K/N$, so that the limit of many oscillators exists. The model assumes weak coupling, nearly equal frequencies, no delay and no noise.

# Order parameter
$$
R e^{i\Psi} = \frac{1}{N}\sum_{j}e^{i\theta_{j}},\quad \dot{\theta}_{i} = \omega_{i} + K R\sin(\Psi - \theta_{i})
$$
Each oscillator sees only the mean field. In a steady state those with $|\omega_{i}| \le K R$ lock to it and the others drift.

# Dimensionless group
$K/\Delta$, coupling strength over frequency spread. Time scales with $1/\Delta$, and the mean frequency drops out in a rotating frame.

# Transition
For a symmetric unimodal frequency density $g$ and many oscillators, coherence appears at
$$
K_{c} = \frac{2}{\pi g(0)}
$$
For a Lorentzian density $R = \sqrt{1 - K_{c}/K}$. For the *uniform* density used here $K_{c} = 4\Delta/\pi$ and the transition is discontinuous: all oscillators lock at once, with $R = \pi/4$ [@pazo2005]. Finite arrays show a slightly shifted transition.

# Exact facts
- The sum of the phases drifts at the rate $\sum\omega_{i}$ because the couplings cancel in pairs.
- A common rotation of all phases is a symmetry, so a locked state always has one zero eigenvalue.
- Two oscillators obey Adler's equation [@adler1946], $\dot{\phi} = \delta - K\sin\phi$ with $\delta = \omega_{2} - \omega_{1}$. They lock for $|\delta| \le K$; otherwise the phase slips with the period $2\pi/\sqrt{\delta^{2} - K^{2}}$.
- With identical frequencies the model is a gradient flow and $R$ never decreases.
Reviews: [@strogatz2000], [@acebron2005], and for inertia and noise [@gupta2014].
