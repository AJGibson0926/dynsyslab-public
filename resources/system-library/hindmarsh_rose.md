$$
\dot{x} = y - ax^{3} + bx^{2} - z + I
\dot{y} = c - dx^{2} - y
\dot{z} = r\left[s(x - x_{R}) - z\right]
$$

# State space
$x$ is the membrane potential, $y$ a fast recovery variable, $z$ a slow adaptation current. All variables are dimensionless; the input adds to the current $I$. Common values: $a = 1$, $b = 3$, $c = 1$, $d = 5$, $s = 4$, $x_{R} = -1.6$, $r$ between 0.001 and 0.01.

# Derivation
The model is phenomenological. Hindmarsh and Rose first fitted a two-variable system to voltage-clamp data [@hindmarsh1982]: a cubic current for the potential and a *quadratic* recovery, in place of FitzHugh's linear one. The parabola bends away from the cubic and leaves a narrow channel between the nullclines, so that the interval between spikes is long against their width, as in real cells. It also creates two further equilibria, a saddle and a node, hence bistability between rest and firing. The slow variable $z$ was added to switch between them and produce bursts [@hindmarsh1984].

# Parameters as groups
- $r$: ratio of the fast to the slow time scale. Small values give many spikes per burst.
- $s$: strength of adaptation per unit of depolarization.
- $I$: drive. $x_{R}$ is the resting potential of the adaptation.
- $a$, $b$, $c$, $d$: shape of the nullclines.

# Fast-slow structure
Freeze $z$ and study the planar fast system. Its equilibria satisfy
$$
z = I + c - ax^{3} + (b - d)x^{2}
$$
an S-shaped curve. The lower branch is silent; on the upper part a limit cycle represents spiking and ends in a homoclinic orbit at the saddle. During spiking $z$ rises slowly until the cycle disappears; in silence $z$ falls until the lower branch ends in a fold. This is *square-wave* or fold-homoclinic bursting.

# Dynamics
As $I$ grows the model passes from rest through periodic bursting and chaotic bursting to tonic spiking. Chaos appears where the number of spikes per burst changes and is organized by homoclinic orbits. The equilibrium of the full system is unique for the standard parameters.
