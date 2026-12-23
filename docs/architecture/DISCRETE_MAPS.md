# Planar and higher-dimensional maps, and FitzHugh-Nagumo, as library systems

Every system the research programme studies is an entry of the system library, studied through the standard pipeline
(system id, preset, parameters) with no study-specific route. This page lists the entries added for the Henon-like and
planar studies; the one-dimensional maps are in [INTERVAL_MAPS.md](INTERVAL_MAPS.md).

## Maps of R^d (family `map`, `core/DiscreteMaps.hpp`)

| id | map | presets |
|---|---|---|
| `henon_map` | $(x,y)\mapsto(1-ax^2+y,; bx+\epsilon x^2)$, $\det Df=-(b+2\epsilon x)$ | `classical` (a=1.4, b=0.3), `area_preserving` (b=-1), `orientation_preserving` (b=-0.3), `variable_jacobian` (epsilon=0.2), `quadratic_limit` (b=0) |
| `standard_dissipative_map` | $y'=by+a\sin x,; x'=x+y' \pmod{2\pi}$, $\det Df=b$ | `weakly_dissipative`, `area_preserving` (b=1) |
| `henon_like_3d_map` | $(1-ax^2+b_1y+cz+qxz,; x,; kz+dy+sx^2)$ | `toy`, `coupled`, `complex`, `nearconf` |

The constant-Jacobian, area-preserving, orientation-preserving and variable-Jacobian Henon maps are presets or parameters of
one entry. The dissipative standard map and the 3-D family are separate entries because their equations (a sine kick on the
circle) and state dimension differ.

* Solves: a job with `"system":{"name":"henon_map","preset":"classical"}` iterates the map; archives hold `values` with one
  column per state (workflow `MapSolve.cpp`). `initial_conditions` take d-vectors for `explicit` starts.
* Cascades: `map_cascade` accepts `"system":{"name":"henon_map","parameters":{"b":0.3}}` in place of `"family"`; the family and
  fixed parameters are read from the library entry and the cascade runs in `a` (`r` for `logistic_map`). `epsilon != 0` selects
  the variable-Jacobian family. The 3-D family has no cascade code yet (the cascade engine is limited to two states).
* Sources: Henon 1976, Commun. Math. Phys. 50:69; Henon 1969, Q. Appl. Math. 27:291; Greene, MacKay, Vivaldi & Feigenbaum
  1981, Physica D 3:468; Derrida, Gervois & Pomeau 1979, J. Phys. A 12:269; Collet, Eckmann & Koch 1981, J. Stat. Phys. 25:1;
  Chirikov 1979, Phys. Rep. 52:263; Zaslavsky 1978, Phys. Lett. A 69:145; Zisook 1981, Phys. Rev. A 24:1640.

## FitzHugh-Nagumo (`fitzhugh_nagumo`, flow)

$$\dot x=x-\tfrac{x^3}{3}-y-g\,w+I+u,\qquad \dot y=c\,(x+a-b\,y),\qquad \dot w=\gamma\,(x-w)\ \ (\texttt{variables}=3).$$

One entry. `variables` (2 or 3) selects the optional linear third variable (g = 0 decouples it). The forcing is the standard input
$u$ (B = e_x): periodic forcing is the system driver (`A cos(2 pi f t)`), a controller enters the same way, so KLQR, Poincare and
period maps, `flip_cascade`, `cycle_fields` and `certify` work unchanged. Presets: `oscillatory_free` (FitzHugh 1961),
`excitable_rest`, `forced_period_doubling` (Rajasekar & Lakshmanan 1988; drive amplitude 0.7181, omega = 1),
`three_variable_g03_gam05`, `three_variable_g005_gam2` (FitzHugh-Rinzel class, Rinzel 1987). Test:
`dynsyslab_fitzhugh_nagumo_tests` reproduces the first two flips of the study script (A = 0.609040615546, 0.697972822509).

## Survey presets of existing systems

The period-doubling surveys of `research/koopman-renormalization/survey-forced` are presets, not new systems:
`duffing` `survey_holmes_double_well`, `survey_ueda_k02`, `survey_ueda_k01`; `nonlinear_pendulum` `survey_rotating_w08_d02`,
`survey_strong_damping_w05` (natural units g = L = m = 1); `van_der_pol` `survey_forced_mu5`.

## Pictures

`SystemLibraryIcons.cpp` draws a procedural icon for the new systems (map orbit scatter, neuronal trace).
