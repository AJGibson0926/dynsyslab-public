// Scalar, planar and dimensional-bubble systems: the catalogue's known Koopman spectra (native/catalog/systems/<id>.json) checked against the configured
// equations. Derivations, references and the independent eigenvalue checks: research/koopman-catalog-2026-12-03 (local).
#include "CatalogSpectraSupport.hpp"

namespace {
using namespace catalog_check;

void quadratic_saddle_node() {
// Proposed additions to native/tests/system_eigenfunction_library_tests.cpp (inside main's try block),
// using its make(...) and check(...) helpers. Every entry here is EXACT: the identity
// grad(psi).f = lambda psi holds to rounding at every state in the entry's domain, so the default
// tolerance 1e-8 (relative to max |psi|) applies.
//
// Expected eigenvalues (computed independently: check/check_scalar_and_planar.m and
// check/check_catalog_json.py):
//   mu = 1, eta = 0.5:  D = sqrt(4.25) = 2.06155281280883, x_s = 1.28077640640442, x_u = -0.780776406404415
//                       principal_stable -2.06155281280883, principal_unstable +2.06155281280883, basin_indicator 0
//   mu = -0.25, eta = 1 (fold at x_0 = 0.5) and the default mu = eta = 0 (fold at 0): fold_clock -1
{
    const auto saddle = make("quadratic_saddle_node", {{"mu", 1.0}, {"eta", 0.5}});
    // principal_stable: any x != x_u (states on both sides of x_s and left of x_u).
    check(*saddle, {"principal_stable"}, {{-0.5}, {0.3}, {1.0}, {1.6}, {4.0}, {-2.0}});
    // principal_unstable: any x != x_s.
    check(*saddle, {"principal_unstable"}, {{-3.0}, {-1.0}, {-0.5}, {0.3}, {1.0}, {2.5}});
    // basin_indicator: eigenvalue 0, zero gradient away from x_u.
    check(*saddle, {"basin_indicator"}, {{-2.0}, {0.0}, {3.0}});
    const auto principal = c::libraryEigenfunctions(*saddle, {"principal_stable", "principal_unstable"});
    require(std::abs(principal[0].eigenvalue().continuous - Complex(-std::sqrt(4.25), 0)) < 1e-14
                && std::abs(principal[1].eigenvalue().continuous - Complex(std::sqrt(4.25), 0)) < 1e-14,
            "saddle-node rates -+sqrt(eta^2 + 4 mu)");
    // principal_stable * principal_unstable = 1 away from both equilibria.
    const double x[]{0.2};
    require(std::abs(principal[0].evaluate(x).front() * principal[1].evaluate(x).front() - 1.0) < 1e-14,
            "the two principal eigenfunctions are reciprocal");

    const auto fold = make("quadratic_saddle_node", {{"mu", -0.25}, {"eta", 1.0}});
    check(*fold, {"fold_clock"}, {{0.7}, {1.0}, {2.0}, {5.0}});
    check(*make("quadratic_saddle_node", {}), {"fold_clock"}, {{0.3}, {1.0}, {2.0}});
    bool off = false;   // the fold entry does not apply off the fold, nor the hyperbolic ones on it
    try { (void)c::libraryEigenfunctions(*saddle, {"fold_clock"}); } catch (const std::invalid_argument&) { off = true; }
    require(off, "fold_clock applies only at eta^2 + 4 mu = 0");

    // Regions: Re lambda < D/2 in L2, the C0 half-plane; the lattice -n D.
    const auto bank = c::libraryEigenfunctionBank(*saddle, {"principal_stable"});
    const auto& s = bank.spectrum;
    require(s.regions().size() == 2 && s.lattices().size() == 1, "saddle-node: stable_c0, stable_l2 and the lattice");
    const double half = std::sqrt(4.25) / 2;
    require(s.regions()[1].contains({0.99 * half, 5.0}) && !s.regions()[1].contains({1.01 * half, 0.0})
                && s.regions()[0].contains({-1e-9, 1.0}) && !s.regions()[0].contains({1e-9, 0.0}) && s.regions()[0].contains({0, 0}),
            "saddle-node regions");
}

}

void cubic_bifurcation() {
// Proposed additions to native/tests/system_eigenfunction_library_tests.cpp (inside main's try block),
// using its make(...) and check(...) helpers. Every entry here is EXACT (closed-form exp(lambda T)),
// so the default tolerance 1e-8 applies at any state of the entry's domain (states must avoid the
// other equilibria, where the |x - r_j|^(l_i/l_j) factors are singular or not differentiable).
//
// Expected values (computed independently: check/check_scalar_and_planar.m, MATLAB roots(); and
// check/check_catalog_json.py on the JSON text):
//   epsilon = 0.1, mu = 1, quadratic = 0, cubic = -1 (Delta = 3.73 > 0):
//     r = 1.0466805318046, -0.101031257881011, -0.945649273923592
//     principal_upper -2.28662040697629, principal_middle 0.969378054792942, principal_lower -1.68275764781665
//   epsilon = 0.5, mu = 0.2, quadratic = 0.3, cubic = -1 (Delta = -7.3084 < 0):
//     r = 1, B = 0.7, C = 0.5, w = 0.614410286372226, principal_single -2.2
//   epsilon = 0, mu = -1, quadratic = 0, cubic = -1 (pitchfork, one root): principal_single -1, psi = x/sqrt(x^2 + 1)
//   default (x' = -x^3): degenerate_flat -1
{
    const auto three = make("cubic_bifurcation", {{"epsilon", 0.1}, {"mu", 1.0}, {"quadratic", 0.0}, {"cubic", -1.0}});
    check(*three, {"principal_upper", "principal_middle", "principal_lower"},
          {{-1.5}, {-0.8}, {-0.3}, {0.2}, {0.9}, {1.2}, {2.0}});
    const auto modes = c::libraryEigenfunctions(*three, {"principal_upper", "principal_middle", "principal_lower"});
    const double expected[]{-2.28662040697629, 0.969378054792942, -1.68275764781665};
    for (int k = 0; k < 3; ++k)
        require(std::abs(modes[k].eigenvalue().continuous.real() - expected[k]) < 1e-12, "cubic: p'(r_k)");

    const auto one = make("cubic_bifurcation", {{"epsilon", 0.5}, {"mu", 0.2}, {"quadratic", 0.3}, {"cubic", -1.0}});
    check(*one, {"principal_single"}, {{-3.0}, {-1.0}, {0.0}, {0.5}, {1.5}, {3.0}});
    require(std::abs(c::libraryEigenfunctions(*one, {"principal_single"})[0].eigenvalue().continuous.real() + 2.2) < 1e-12,
            "cubic: single root rate");
    const auto pitchfork = make("cubic_bifurcation", {{"epsilon", 0.0}, {"mu", -1.0}, {"quadratic", 0.0}, {"cubic", -1.0}});
    check(*pitchfork, {"principal_single"}, {{-2.0}, {-0.3}, {0.4}, {2.0}});
    const double at[]{0.75};
    require(std::abs(c::libraryEigenfunctions(*pitchfork, {"principal_single"})[0].evaluate(at).front().real() - 0.6) < 1e-14,
            "pitchfork: psi = x/sqrt(x^2 + 1)");   // 0.75/1.25

    const auto flat = make("cubic_bifurcation", {});   // x' = -x^3
    check(*flat, {"degenerate_flat"}, {{-1.2}, {-0.4}, {0.5}, {1.5}});
    bool refused = false;   // no hyperbolic entry applies at the degenerate default
    try { (void)c::libraryEigenfunctions(*flat, {"principal_single"}); } catch (const std::invalid_argument&) { refused = true; }
    require(refused, "principal_single needs Delta < 0");

    // Regions and lattices: attractor_c0, upper_l2 (Re lambda < 1.14331020348815), lower_l2 (Re lambda < 0.841378823908325).
    const auto bank = c::libraryEigenfunctionBank(*three, {"principal_upper", "principal_lower"});
    const auto& s = bank.spectrum;
    require(s.regions().size() == 3 && s.lattices().size() == 2, "cubic: three regions, two lattices");
    require(s.regions()[1].contains({1.143, 0.0}) && !s.regions()[1].contains({1.144, 0.0})
                && s.regions()[2].contains({0.841, 2.0}) && !s.regions()[2].contains({0.842, 0.0}), "cubic L2 bounds -p'(r)/2");
}

}

void radial_limit_cycle() {
// Proposed additions to native/tests/system_eigenfunction_library_tests.cpp (inside main's try block),
// using its make(...) and check(...) helpers. Every entry here is EXACT; tolerance 1e-8 at any state
// of the entry's domain: the plane without the origin for isostable and phase; for principal, the
// side of the cycle containing the origin (r^2 < mu/alpha = 0.25 at the first parameters; the whole
// plane at mu < 0).
//
// Expected eigenvalues (check/check_scalar_and_planar.m, check/check_catalog_json.py):
//   mu = 0.5, alpha = 2, omega = 1.3: cycle radius 0.5; isostable -1 (= -2 mu, the Floquet exponent);
//     phase +1.3i, phase_conjugate -1.3i; principal 0.5 + 1.3i, principal_conjugate 0.5 - 1.3i
//   mu = -0.4, alpha = 2, omega = 1.3: principal -0.4 +- 1.3i (global), isostable 0.8
//   default (mu = alpha = omega = 1): isostable -2, phase +-1i, principal 1 +- 1i
{
    const auto cycle = make("radial_limit_cycle", {{"mu", 0.5}, {"alpha", 2.0}, {"omega", 1.3}});
    check(*cycle, {"isostable", "phase", "phase_conjugate"}, {{0.3, 0.1}, {-0.2, 0.4}, {0.7, -0.6}, {1.5, 0.2}, {-2.0, -1.0}});
    check(*cycle, {"principal", "principal_conjugate"}, {{0.3, 0.1}, {-0.2, 0.4}, {0.1, -0.35}});
    const auto iso = c::libraryEigenfunctions(*cycle, {"isostable"}).front();
    const double on[]{0.3, 0.4};   // r = 0.5: the cycle
    require(std::abs(iso.evaluate(on).front()) < 1e-14 && std::abs(iso.eigenvalue().continuous - Complex(-1.0, 0)) < 1e-15,
            "the isostable vanishes on the cycle; Floquet exponent -2 mu");
    const auto attracting = make("radial_limit_cycle", {{"mu", -0.4}, {"alpha", 2.0}, {"omega", 1.3}});
    check(*attracting, {"principal", "principal_conjugate", "isostable"}, {{0.3, 0.1}, {-0.2, 0.4}, {0.7, -0.6}, {1.5, 0.2}});
    check(*make("radial_limit_cycle", {}), {"isostable", "phase", "principal"}, {{0.3, 0.2}, {-0.5, 0.1}});

    // Sets at mu = 0.5, alpha = 2: cycle_c0, interior_c0, interior_l2 (Re lambda > -0.5); the cycle's lattice
    // -2 m mu + i n omega and the focus lattice (m + n) mu + i (m - n) omega.
    const auto bank = c::libraryEigenfunctionBank(*cycle, {"isostable", "phase", "phase_conjugate", "principal", "principal_conjugate"});
    const auto& s = bank.spectrum;
    require(s.regions().size() == 3 && s.lattices().size() == 2, "radial: three regions, two lattices");
    require(s.regions()[0].contains({-1e-9, 7.0}) && !s.regions()[0].contains({0.0, 1.3})
                && s.regions()[2].contains({-0.49, 0.0}) && !s.regions()[2].contains({-0.51, 0.0}), "radial regions");
    require(std::abs(s.latticeRate(s.lattices()[0], {1, 2, 0}) - Complex(-1.0, 2.6)) < 1e-12, "cycle lattice: kappa + 2 i omega");
}

}

void rayleigh_plesset_dimensional_baseline() {
// Proposed additions to native/tests/system_eigenfunction_library_tests.cpp (inside main's try block).
//
// PREREQUISITE (a wiring change, not made here): DimensionalSystem::dynamicalKnowledge()
// (native/src/DimensionalSystem.cpp) returns model_->dynamicalKnowledge(), i.e. the dimensionless rpe's
// catalogue (rpe.json, expressions in R/R0 and dR/dtau). For the published baseline it must instead load
// the catalogue of its own id with its own descriptor and configuration, e.g. by calling
// detail::builtInDynamicalKnowledge(descriptor_, configuration_) when a published descriptor was given.
// Until then libraryEigenfunctions(baseline, ...) finds rpe.json's entries and evaluates them on SI
// states, which is wrong (e.g. rpe "principal" = viscosity/2*(radius - 1) + radial_velocity at radius ~1e-5 m).
//
// Units: the library residual max|grad psi.f - lambda psi| / max|psi| is in 1/s; lambda ~ 2.1e6 1/s here,
// so the checks below divide by |lambda|.
//   principal, principal_conjugate: LINEARIZATION ONLY (no series: the dimensional wrapper has no
//     driftExpressions()). Residual relative to |lambda| is O(|x - x*|/scale): measured 3.2e-5 at the
//     states below (relative offsets 1e-5 in R/R0 and ~1e-5 in R'/(omega_0 R0)); tolerance 1e-4.
//   energy: EXACT, eigenvalue 0; relative to the size of the two terms of grad(E).f (they cancel):
//     measured 1e-10 or below; tolerance 1e-8.
//
// Expected values, air-water 20 C defaults (rho 998, mu 1e-3, sigma 0.0725, p_v 2330, kappa 4/3, R0 10 um,
// p_inf 101325 Pa), check/check_scalar_and_planar.m:
//   p_g0 = 113495 Pa, omega_0 = 2098477.35618683 rad/s (f_0 = 333983.044203545 Hz),
//   damp = 2 mu/(rho R0^2) = 20040.0801603206 1/s, omega_d = 2098381.66443 rad/s
//   principal: -20040.0801603206 + 2098381.66443i 1/s (conjugate: - i)
//   = the rpe's -viscosity/2 +- i sqrt(3 kappa G - S - viscosity^2/4) divided by characteristic_time_s.
//   Overdamped check (rho 1261, mu 1.49, sigma 0.0634, p_v 0.01, kappa 1.4: glycerol): principal_slow
//   -78341.4230599515, principal_fast -47185734.7069955 1/s.
{
    const auto baseline = make("rayleigh-plesset-dimensional-baseline", {});
    const double R0 = 10e-6;
    const auto pair = c::libraryEigenfunctions(*baseline, {"principal", "principal_conjugate"});
    const Complex lambda = pair[0].eigenvalue().continuous;
    require(std::abs(lambda - Complex(-20040.0801603206, 2098381.66443)) < 1e-6 * std::abs(lambda), "baseline principal rate");
    // Cross-check with the dimensionless rpe: lambda = lambda_rpe / characteristic_time_s.
    const auto rpe = make("rpe", {{"ambient_pressure_pa", 101325.0}, {"pressure_input_sign", 1.0}});
    const auto scaled = c::libraryEigenfunctions(*rpe, {"principal"})[0].eigenvalue().continuous
                        / rpe->configuration().dimensionlessGroups.at("characteristic_time_s");
    require(std::abs(scaled - lambda) < 1e-9 * std::abs(lambda), "the baseline rate is the rpe rate over its time scale");
    const std::vector<double> near{R0 * (1 + 1e-5), 0.0, R0, 2e-4, R0 * (1 - 1e-5), -1e-4};
    const auto r = c::eigenfunctionGeneratorResidual(*baseline, pair, near);
    require(r[0] / std::abs(lambda) < 1e-4 && r[1] / std::abs(lambda) < 1e-4, "baseline principal pair near R0 (linear part)");

    const auto inviscid = make("rayleigh-plesset-dimensional-baseline", {{"mu_pa_s", 0.0}});
    const auto energy = c::libraryEigenfunctions(*inviscid, {"energy"}).front();
    for (const auto& x : std::vector<std::array<double, 2>>{{1.2e-5, 0.5}, {0.8e-5, -2.0}, {2e-5, 3.0}}) {
        std::array<double, 2> f{};
        inviscid->rhs(0.0, x.data(), f.data());
        const auto g = energy.jacobian(x.data());
        const double lie = std::abs(g[0] * f[0] + g[1] * f[1]), size = std::abs(g[0] * f[0]) + std::abs(g[1] * f[1]);
        require(lie < 1e-8 * size, "baseline energy is conserved");
    }

    // Regions (viscous): l2_eigenvalues Re lambda < 20040.08, the boundary line, the C0 half-plane; the lattice.
    const auto bank = c::libraryEigenfunctionBank(*baseline, {"principal", "principal_conjugate"});
    require(bank.spectrum.regions().size() == 3 && bank.spectrum.lattices().size() == 1
                && bank.spectrum.regions()[0].contains({20000.0, 1e6}) && !bank.spectrum.regions()[0].contains({20100.0, 0.0}),
            "baseline regions");
}

}

}  // namespace

int main() {
    try {
        quadratic_saddle_node();
        cubic_bifurcation();
        radial_limit_cycle();
        rayleigh_plesset_dimensional_baseline();
    } catch (const std::exception& error) {
        std::cerr << "catalog_spectra_planar_tests: " << error.what() << '\n';
        return 1;
    }
    std::cout << "catalog_spectra_planar_tests passed\n";
    return 0;
}
