# Renormalization profiles of a period map

Two analytic query operations measure how close the renormalizations of a strongly dissipative planar period map come to
the period-doubling fixed point. They are numerical evidence (double precision), not enclosures. Companion of
`FORCED_PERIODIC_ORBITS.md` (`flip_cascade`, `certify_flips`).

## The fixed point: `feigenbaum_fixed_point`

`core/FeigenbaumFixedPoint.hpp` (library `dynsyslab_numerics`) solves the Feigenbaum–Cvitanović equation for the operator
T g(x) = g(g(λx))/λ, λ = g(1), with g(0) = 1 (Feigenbaum 1979, *J. Stat. Phys.* 21:669; Lanford 1982, *Bull. AMS* 6:427):
- g is an even Chebyshev series in t = 2x² − 1; T is applied by collocation at Chebyshev nodes; Newton's method finds g*
  (Briggs 1991, *Math. Comp.* 57:435; Breden, Gonzalez and Mireles James 2024, arXiv 2409.20457, for the same equation).
- DT(g*) is the finite-difference Jacobian. On even maps with g(0) = 1 its eigenvalues are δ = 4.669201610 (exact
  4.669201609…), then α⁻² = 0.1596 (an odd coordinate change), −0.1237, −0.0572, … On maps without symmetry the
  coordinate changes x ↦ x + εx^k add (−1/α)^{k−1}: −α, −1/α = −0.3995, α⁻², … (Varin 2012, arXiv 1202.4672, finds the
  three-dimensional unstable space this implies). Without the normalization the scale of g(0) adds α².
- It returns g*, α, δ, both spectra, the left and right δ-eigenvectors, x* = 0.549305 and g*′(x*) = −1.601191328.

```json
{"schema":"dynsyslab.analytic-query/v1","operation":"feigenbaum_fixed_point","order":24,"order_without_symmetry":40}
```

## The profile: `renormalization_profile`

`core/ForcedRenormalization.hpp` takes a saddle x₀ of period p = 2^m of the period map P of a planar driven system and
builds the one-dimensional part of the m-th renormalization:
1. **Unstable manifold.** Seeds x₀ + t v_u over one fundamental domain of P^{2p}, iterated by P^p, give the bands of
   W^u(x₀) on both sides, cut at the first fold on each side.
2. **1D map.** s = l_u·(z − x₀) (projection along the stable eigendirection); the map s ↦ l_u·(P^p z(s) − x₀) comes free,
   since P^p of a band is the next band.
3. **Affine normalization** h(x) with critical point 0 and critical value 1, on the arc [h(1), 1].
4. **Aligned even form** E(h) = w h w⁻¹ with w = u*⁻¹∘u_h, u_h(x) = sign(x)√((1 − h(x))/(1 − h(1))). E(h) is even, is
   analytically conjugate to h, and E(g*) = g*; it is what the even-map theory (Lanford) can be applied to.
5. **Critical box.** The cycle point whose box contains the critical point is the one where a single application of P
   first folds the arc; the routine moves there.

Outputs: the multipliers (their product is the Liouville determinant), the arc and the 1D map, h and E(h) on grids, their
sup distances from g*, E(h)'s Chebyshev coefficients and its first-order coordinate along δ (left eigenvector), the
largest transverse gap of the folded strand relative to the box (the two-dimensional thickness, of order b^{2^m} for
Hénon-like maps: de Carvalho, Lyubich and Martens 2005, *J. Stat. Phys.* 121:611), and the cost in periods integrated.

```json
{"schema":"dynsyslab.analytic-query/v1","operation":"renormalization_profile",
 "system":{"name":"nonlinear_pendulum","parameters":{"length_m":1,"mass_kg":1,"gravity_m_s2":2.25,"damping_n_m_s":0.75},
           "driver":{"amplitude":2.43639060885,"frequency_hz":0.15915494309189535}},
 "orbit_guess":[-0.11107076312920418,2.857056735765573],"period":4,"guess_amplitude":2.43468986466,
 "continuation_steps":20,"angle_components":[0],"steps_per_period":256,"seeds":120,"seed_offset":1.6e-7}
```

Tests: `native/tests/renormalization_tests.cpp` (α and δ to 1e-10 and 1e-7, the coordinate-change eigenvalues, and the
pendulum's period-4 saddle at the accumulation: Liouville determinant, multiplier within 0.05 of g*′(x*), E(h) within
0.05 of g*).

**Scope.** Not an enclosure; the projection is along the stable eigendirection, not the stable foliation (an error of
order the folded strand's gap); the amplitude must be close to the accumulation point, since deviations along δ grow
like δ^m.
