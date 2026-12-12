# Covering relations and topological horseshoes

`core/CoveringRelations.hpp` proves topological horseshoes of planar maps with interval enclosures, by covering relations
of h-sets (Zgliczyński and Gidea 2004, *J. Differential Equations* 202:32). `core/HorseshoeSearch.hpp` finds candidate
h-sets numerically. The compiled gate is the analytic query operation `horseshoe`. Both live in `dynsyslab_numerics`.

## h-sets and the covering test

An h-set here is a parallelogram N = c + M[−1,1]², with u(N) = s(N) = 1:
- column 0 of the frame M is the exit (unstable) direction u, column 1 the entry (stable) direction s;
- the exit set N⁻ is the left and right edges L = {u = −1} and R = {u = +1};
- the entry set N⁺ is the bottom and top edges {s = ∓1}.

Let f be continuous and injective on N₁ (a period map of an ODE or a Hénon map is a homeomorphism of the plane). In the
coordinates of N₂ write f_c = M₂⁻¹(f(c₁ + M₁·) − c₂). `checkCoverings` verifies, with interval enclosures:
1. f_c(L) ⊂ {u < −1} and f_c(R) ⊂ {u > 1} (degree +1), or the reverse (degree −1);
2. f_c(∂N₁) misses the caps C = {|u| ≤ 1, |s| ≥ 1}.

**Why this is a covering relation N₁ ⇒ N₂.** f(N₁) is the closed region bounded by the Jordan curve f(∂N₁) (invariance of
domain). Each of the two components of C is connected and unbounded and misses that curve, so it lies in the unbounded
component of its complement and misses f(N₁). So condition 2 holds on all of N₁. Then the homotopy
- h_t = (f_u, (1−t) f_s), followed by
- (u, s) ↦ (f_u(u, (1−t)s), 0), followed by
- (u, s) ↦ ((1−t) f_u(u, 0) + t·2·deg·u, 0)

never meets N₂⁺ and keeps N₁⁻ outside N₂, and ends at the linear map u ↦ 2·deg·u. That is Zgliczyński and Gidea's
definition of a covering relation of degree deg.

Only the four edges are enclosed. Each edge is cut into pieces. Each piece is a thin Lohner set, centred on the piece, whose
radius encloses the exact piece of the edge. The validated map encloses its image, which is then read in the target's
coordinates. A piece that is undecided for some target is bisected, down to `minPieceFraction`. Each piece is mapped once
for all targets of the same source.

## What a graph of covering relations proves

Let N₁, …, N_m be pairwise disjoint h-sets with a graph of covering relations under f, and A its transition matrix
(entries count edges, so relations to translates of one h-set by different windings count separately).
- **Orbits.** Every admissible sequence is realized by an orbit, and every periodic admissible sequence by a periodic orbit
  (Zgliczyński and Gidea 2004, the covering-relation theorems).
- **Entropy.** A direct argument for this planar case: a "horizontal" path in N_i (from L to R) has, for each relation
  i ⇒ j, a sub-path whose image is horizontal in N_j (condition 1 puts the ends of the image on opposite sides; condition 2
  keeps the part between the last exit through one side and the first entry through the other inside N_j). Nested compact
  sub-paths then realize every one-sided admissible sequence. The set Λ⁺ of points whose forward orbit stays in the h-sets
  is compact and forward invariant, and since the h-sets are disjoint the coding Λ⁺ → Σ_A⁺ is continuous, commutes with the
  shift, and is onto. A factor has no more entropy than its extension (Walters 1982, Theorem 7.2), so
  h_top(f) ≥ h_top(σ_A) = log ρ(A).
- **Iterates.** For f = Pᵏ, h_top(P) = h_top(Pᵏ)/k ≥ log ρ(A)/k.

`spectralRadiusBounds` encloses ρ(A) by the Collatz–Wielandt bounds min_i (Av)_i/v_i ≤ ρ ≤ max_i (Av)_i/v_i over each
strongly connected component, with v a numerical Perron vector and outward rounding (the lower bound is valid for any
v ≥ 0, v ≠ 0). `hsetsDisjoint` checks disjointness by a separating-axis test in intervals, also modulo 2π in an angle, and
that each h-set is narrower than 2π there (so it embeds in the cylinder).

## Validated maps

| Map | Function | Notes |
|---|---|---|
| Hénon H(x, y) = (1 + y − a x², b x) | `henonSetMap(a, b, k)` | a, b intervals; mean-value form with a Lohner QR step per iterate |
| Driven pendulum period map P | `oscillatorSetMap(osc, k)` | `ValidatedOscillator.hpp`; amplitude and damping β intervals; the angle is not reduced |

`DrivenSineOscillator::beta` is an interval, so one enclosure covers a box of (γ, β).

## Finding h-sets

`searchHorseshoe(f, start, saddleIsGiven, anglePeriod, options)` works in double precision on a strongly dissipative map:
1. a saddle fixed point z of f (Newton from the attractor's closest return, or from a given saddle);
2. its unstable manifold, grown by iterating a fundamental domain with point insertion (Hobson 1993; Krauskopf and
   Osinga 1998), cut at the first fold of each branch: the spine;
3. a one-dimensional model: fᵏ of spine points projected back to the spine;
4. the best full m-shift of the model: m laps of fᵏ, each with a sub-arc inside a target arc J whose image covers J plus a
   margin, maximizing log(m)/k;
5. parallelograms on the sub-arcs' chords, with the entry direction the most contracted direction of Dfᵏ and a width that
   holds the arc and every image arc crossing it; then a sampled edge test (`precheckCoverings`).

The search is a heuristic; only `certifyHorseshoe` proves anything.

## Query gate

```json
{"schema":"dynsyslab.analytic-query/v1","operation":"horseshoe",
 "map":{"kind":"pendulum","a":2.25,"kappa":2.25,"omega":1,"gamma":[1.09,1.0901],"beta":[0.75,0.7501],"period":1},
 "start":[-0.5,0.5],
 "search":{"max_iterate":6},
 "covering":{"max_pieces":20000},
 "tiling":{"gamma":[1.088,1.096,8],"beta":[0.749,0.751,2],"max_depth":2,"threads":2}}
```

The pendulum is θ″ + βθ′ + a sin θ = κγ cos(ωt + φ) with base map f = P^period. Without `tiling` the box is `gamma` × `beta`.
With it, each cell is searched at its centre and proved over the whole cell; a cell that fails is split in four, down to
`max_depth`, trying the parent's h-sets before a new search. With `h_sets` (each `{"center","u","s"}`), `iterate` and
optional `relations` (`[from, to, winding]`), the given h-sets are checked with no search. `"kind":"henon"` takes intervals
`a` and `b`. The result, `dynsyslab.horseshoe/v1`, lists per cell the search summary, the h-sets, the proved edges with
degrees and windings, the transition matrix, the enclosure of its spectral radius and the entropy lower bound per
application of P.

**Assumption.** As for the other interval proofs: the C library's sin, cos, exp and log are accurate to 4 ulps
(`numerics/Interval.hpp`).

Tests: `native/tests/covering_relations_tests.cpp` (spectral bounds, disjointness, a linear saddle, and the Hénon map at
a = 1.4, b = 0.3, at a point and on a parameter box).

## References
- Zgliczyński, P., Gidea, M. Covering relations for multidimensional dynamical systems. *J. Differential Equations* 202 (2004) 32–58.
- Galias, Z., Zgliczyński, P. Abundance of homoclinic and heteroclinic orbits and rigorous bounds for the topological entropy for the Hénon map. *Nonlinearity* 14 (2001) 909–932.
- Zgliczyński, P. Computer assisted proof of chaos in the Rössler equations and in the Hénon map. *Nonlinearity* 10 (1997) 243–252.
- Hénon, M. A two-dimensional mapping with a strange attractor. *Comm. Math. Phys.* 50 (1976) 69–77.
- Hobson, D. An efficient method for computing invariant manifolds of planar maps. *J. Comput. Phys.* 104 (1993) 14–22.
- Krauskopf, B., Osinga, H. Growing 1D and quasi-2D unstable manifolds of maps. *J. Comput. Phys.* 146 (1998) 404–419.
- Lohner, R. Enclosing the solutions of ordinary initial and boundary value problems. In *Computer Arithmetic* (Teubner, 1987).
- Walters, P. *An Introduction to Ergodic Theory*. Springer GTM 79 (1982).
