$$
\theta_{n+1} = \theta_{n} + \Omega - \frac{K}{2\pi}\sin(2\pi\theta_{n}) \bmod 1
$$
The angle is $\theta \in [0, 1)$, the bare winding number is $\Omega$ and the nonlinearity is $K$.

# Derivation
It is the stroboscopic map of a periodically driven oscillator, or of two coupled oscillators, after the amplitude has relaxed. Arnold [@arnold1961] used it to study how a drive locks an oscillator.

# Mode locking
The rotation number $\rho$ is the mean advance per step.
- $K < 1$: the map is a diffeomorphism. $\rho$ stays at each rational $p/q$ over an Arnold tongue, and between the tongues it is irrational on a set of positive measure. As a function of $\Omega$ it is a devil's staircase.
- $K = 1$: the locked steps fill all of $\Omega$ except a Cantor set of dimension about 0.87 [@jensen1983].
- $K > 1$: the map is no longer invertible; tongues overlap and chaos appears.
The default $\Omega = 0.6066610634702$ with $K = 1$ gives the golden-mean rotation number. Its scaling exponents are Shenker's [@shenker1982].
