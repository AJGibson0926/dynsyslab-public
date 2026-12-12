// Mechanical chains and oscillators: the catalogue's known Koopman spectra (native/catalog/systems/<id>.json) checked against the configured
// equations. Derivations, references and the independent eigenvalue checks: research/koopman-catalog-2026-12-03 (local).
#include "CatalogSpectraSupport.hpp"

namespace {
using namespace catalog_check;

void double_pendulum() {
// Proposed block for native/tests/system_eigenfunction_library_tests.cpp (inside main's try, after the existing systems).
// Needs the double_pendulum descriptor's state names {"angle_1", "velocity_1", "angle_2", "velocity_2"} in System.cpp:
// SystemCatalog.cpp loads nothing for a system without state names.
//
// Exact entries (energy, angular_momentum) must satisfy grad(psi).f = lambda psi to rounding: check(...) at 1e-8.
// Principal entries are linear parts only (no series): the field is odd, so the relative residual is O(|x|^2);
// at the states below (|x| ~ 1e-3) the independent check gives 1.7e-7 / 7e-6 (defaults, slow / fast) and
// 1.0e-6 / 1.2e-5 (unequal rig), so 5e-5 is the bound.
// Expected eigenvalues (MATLAB eig of a finite-difference Jacobian, check/check_eigenvalues.m):
//   defaults, damping 0:                       slow +-2.3967900551684i,  fast +-5.78636305734441i
//   m = (0.8, 1.2), l = (0.75, 1.1), b = 0.1:  slow -0.05 +-2.43740112464577i, fast -0.05 +-7.0021960840802i
{
    const auto rate = [](const c::ODESystem& s, const std::string& id) {
        return c::libraryEigenfunctions(s, {id}).front().eigenvalue().continuous;
    };
    const std::vector<std::string> modes{"principal_slow", "principal_slow_conjugate", "principal_fast", "principal_fast_conjugate"};
    const std::vector<std::vector<double>> far{{0.5, 0.3, -0.7, 1.1}, {2.0, -1.0, 1.2, 0.4}, {-1.3, 2.2, 3.0, -0.6}};

    const auto undamped = make("double_pendulum", {{"damping1_n_m_s", 0.0}, {"damping2_n_m_s", 0.0}});
    check(*undamped, {"energy"}, far);
    const auto weightless = make("double_pendulum", {{"gravity_m_s2", 0.0}, {"damping1_n_m_s", 0.0}, {"damping2_n_m_s", 0.0}});
    check(*weightless, {"energy", "angular_momentum"}, far);
    {
        const auto r = c::eigenfunctionGeneratorResidual(*undamped, c::libraryEigenfunctions(*undamped, modes),
                                                         {3e-4, -5e-4, 8e-4, 2e-4, -6e-4, 1e-4, 4e-4, -7e-4});
        for (const double v : r) require(v < 5e-5, "double pendulum undamped modes near the rest state");
        require(std::abs(rate(*undamped, "principal_slow") - Complex(0, 2.3967900551684)) < 1e-9
                    && std::abs(rate(*undamped, "principal_fast_conjugate") - Complex(0, -5.78636305734441)) < 1e-9,
                "double pendulum undamped mode frequencies g(2 -+ sqrt 2)");
    }
    // Proportional damping: damping_i = b m_i l_i^2 with b = 0.1.
    const auto rig = make("double_pendulum", {{"mass1_kg", 0.8}, {"mass2_kg", 1.2}, {"length1_m", 0.75}, {"length2_m", 1.1},
                                              {"damping1_n_m_s", 0.045}, {"damping2_n_m_s", 0.1452}});
    {
        const auto r = c::eigenfunctionGeneratorResidual(*rig, c::libraryEigenfunctions(*rig, modes),
                                                         {3e-4, -5e-4, 8e-4, 2e-4, -6e-4, 1e-4, 4e-4, -7e-4});
        for (const double v : r) require(v < 5e-5, "double pendulum damped modes near the rest state");
        require(std::abs(rate(*rig, "principal_slow") - Complex(-0.05, 2.43740112464577)) < 1e-9
                    && std::abs(rate(*rig, "principal_fast") - Complex(-0.05, 7.0021960840802)) < 1e-9,
                "double pendulum damped rates");
        const auto bank = c::libraryEigenfunctionBank(*rig, modes);
        const auto& s = bank.spectrum;
        require(s.regions().size() == 6 && s.lattices().size() == 1 && s.regions()[0].contains({0.099, 3.0})
                    && !s.regions()[0].contains({0.101, 0.0}), "double pendulum focus-focus regions: L2 Re lambda < b = 0.1");
        bool refused = false;
        try { (void)c::libraryEigenfunctions(*rig, {"energy"}); } catch (const std::invalid_argument&) { refused = true; }
        require(refused, "damped double pendulum has no energy invariant");
    }
    // Unequal damping ratios: no closed-form modes.
    const auto unequal = make("double_pendulum", {{"damping1_n_m_s", 0.01}, {"damping2_n_m_s", 0.02}});
    bool refused = false;
    try { (void)c::libraryEigenfunctions(*unequal, {"principal_slow"}); } catch (const std::invalid_argument&) { refused = true; }
    require(refused, "double pendulum modes need proportional damping");
}

}

void spring_coupled_pendulums() {
// Proposed block for native/tests/system_eigenfunction_library_tests.cpp.
// Needs the spring_coupled_pendulums descriptor's state names {"angle_1", "velocity_1", "angle_2", "velocity_2"}.
//
// energy is exact (check at 1e-8, also with the spring stretched at rest). The principal modes are linear parts:
// for equal pendulums the remainder is cubic (independent check at the states below: 3e-7); for the detuned rig the
// tilted spring makes it quadratic (1e-4..5e-4 at |x| ~ 1e-3), so its states are taken at |x| ~ 1e-5 (1.3e-6 / 3.4e-6).
// Expected eigenvalues (MATLAB eig of a finite-difference Jacobian):
//   defaults, damping 0:  slow +-3.13155712066663i (sqrt g), fast +-3.4360806160427i (sqrt(g + 2))
//   m = (0.8, 1.2), l = (0.85, 1.15), P = 1, k = 3, d0 = sqrt(1.09), b = 0.2:
//                         slow -0.1 +-3.0651406766063i, fast -0.1 +-4.04766780010537i
{
    const auto rate = [](const c::ODESystem& s, const std::string& id) {
        return c::libraryEigenfunctions(s, {id}).front().eigenvalue().continuous;
    };
    const std::vector<std::string> modes{"principal_slow", "principal_slow_conjugate", "principal_fast", "principal_fast_conjugate"};
    const std::vector<std::vector<double>> far{{0.5, 0.3, -0.7, 1.1}, {2.0, -1.0, 1.2, 0.4}, {-1.3, 2.2, 3.0, -0.6}};

    const auto equal = make("spring_coupled_pendulums", {{"damping1_n_m_s", 0.0}, {"damping2_n_m_s", 0.0}});
    check(*equal, {"energy"}, far);
    {
        const auto r = c::eigenfunctionGeneratorResidual(*equal, c::libraryEigenfunctions(*equal, modes),
                                                         {3e-4, -5e-4, 8e-4, 2e-4, -6e-4, 1e-4, 4e-4, -7e-4});
        for (const double v : r) require(v < 1e-5, "spring pendulums equal modes near rest");
        require(std::abs(rate(*equal, "principal_slow") - Complex(0, 3.13155712066663)) < 1e-9
                    && std::abs(rate(*equal, "principal_fast") - Complex(0, 3.4360806160427)) < 1e-9,
                "spring pendulums: sqrt(g/l) and sqrt(g/l + 2 k/m)");
    }
    // Detuned rig with the spring at its rest length at theta = 0 and proportional damping b = 0.2.
    const auto detuned = make("spring_coupled_pendulums", {
        {"mass1_kg", 0.8}, {"mass2_kg", 1.2}, {"length1_m", 0.85}, {"length2_m", 1.15}, {"pivot_separation_m", 1.0},
        {"spring_constant_n_m", 3.0}, {"spring_rest_length_m", std::sqrt(1.09)}, {"damping1_n_m_s", 0.1156}, {"damping2_n_m_s", 0.3174}});
    {
        const auto r = c::eigenfunctionGeneratorResidual(*detuned, c::libraryEigenfunctions(*detuned, modes),
                                                         {3e-6, -5e-6, 8e-6, 2e-6, -6e-6, 1e-6, 4e-6, -7e-6});
        for (const double v : r) require(v < 2e-5, "spring pendulums detuned modes near rest");
        require(std::abs(rate(*detuned, "principal_slow") - Complex(-0.1, 3.0651406766063)) < 1e-9
                    && std::abs(rate(*detuned, "principal_fast") - Complex(-0.1, 4.04766780010537)) < 1e-9,
                "spring pendulums detuned rates");
        const auto bank = c::libraryEigenfunctionBank(*detuned, modes);
        const auto& s = bank.spectrum;
        require(s.regions().size() == 6 && s.lattices().size() == 1, "spring pendulums damped focus-focus regions (L2, C^0, C^1..C^3) and lattice");
    }
    // Spring stretched at theta = 0 (the detuned preset's geometry with rest length 1): energy still exact, modes refused.
    const auto stretched = make("spring_coupled_pendulums", {
        {"mass1_kg", 0.8}, {"mass2_kg", 1.2}, {"length1_m", 0.85}, {"length2_m", 1.15}, {"spring_constant_n_m", 3.0},
        {"spring_rest_length_m", 1.0}, {"damping1_n_m_s", 0.0}, {"damping2_n_m_s", 0.0}});
    check(*stretched, {"energy"}, far);
    bool refused = false;
    try { (void)c::libraryEigenfunctions(*stretched, {"principal_slow"}); } catch (const std::invalid_argument&) { refused = true; }
    require(refused, "spring pendulum modes need the spring at rest length at theta = 0");
}

}

void henon_heiles() {
// Proposed block for native/tests/system_eigenfunction_library_tests.cpp.
// Needs the henon_heiles descriptor's state names {"q_1", "q_2", "p_1", "p_2"} (state order x, y, p_x, p_y).
//
// lam = 1: energy exact (1e-8). The principal linear parts p_k +- i q_k have a quadratic remainder
// (-2 lam q1 q2, -lam (q1^2 - q2^2)), so the relative residual is O(|x|): ~3.5e-4 at |x| ~ 1e-3, ~3.5e-6 at 1e-5.
// lam = 0: everything exact (energy, energy_x, energy_y, angular_momentum, the four modes) at 1e-8.
// Expected eigenvalues at the origin for any lam: +-i, each double (MATLAB eig of the finite-difference Jacobian).
{
    const std::vector<std::string> modes{"principal_x", "principal_x_conjugate", "principal_y", "principal_y_conjugate"};
    const std::vector<std::vector<double>> states{{0.3, -0.2, 0.1, 0.25}, {0.1, 0.4, -0.3, 0.05}};
    const auto hh = make("henon_heiles", {{"lam", 1.0}});
    check(*hh, {"energy"}, states);
    const auto r = c::eigenfunctionGeneratorResidual(*hh, c::libraryEigenfunctions(*hh, modes),
                                                     {3e-6, -5e-6, 8e-6, 2e-6, -6e-6, 1e-6, 4e-6, -7e-6});
    for (const double v : r) require(v < 2e-5, "Henon-Heiles linear parts near the origin");
    const auto x = c::libraryEigenfunctions(*hh, {"principal_x", "principal_y_conjugate"});
    require(std::abs(x[0].eigenvalue().continuous - Complex(0, 1)) < 1e-15 && std::abs(x[1].eigenvalue().continuous - Complex(0, -1)) < 1e-15,
            "Henon-Heiles rates +-i");
    bool refused = false;
    try { (void)c::libraryEigenfunctions(*hh, {"angular_momentum"}); } catch (const std::invalid_argument&) { refused = true; }
    require(refused, "Henon-Heiles angular momentum only at lam = 0");

    const auto linear = make("henon_heiles", {{"lam", 0.0}});
    check(*linear, {"energy", "energy_x", "energy_y", "angular_momentum", "principal_x", "principal_x_conjugate", "principal_y",
                    "principal_y_conjugate"}, states);
    require(c::libraryEigenfunctionBank(*linear, modes).spectrum.lattices().size() == 1, "Henon-Heiles linear lattice at lam = 0");
}

}

void toda_lattice() {
// Proposed block for native/tests/system_eigenfunction_library_tests.cpp. The state names q_1..q_n, p_1..p_n exist already.
// Everything here is exact: check(...) at 1e-8 (the independent check gives relative residuals below 2e-10).
// Expected eigenvalues: momentum_n<n>: -damping; center_n<n>, energy_n<n>, lax_trace_<k>_n<n>: 0.
{
    const auto toda = [](const std::string& preset, std::map<std::string, double> parameters) {
        c::SystemConfiguration config;
        config.identifier = "toda_lattice";
        config.preset = preset;
        config.parameters = std::move(parameters);
        return c::createSystem(config);
    };
    const std::vector<std::vector<double>> three{{0.3, -0.2, 0.5, 0.4, -0.1, 0.7}, {-0.8, 0.6, 0.1, -0.3, 0.9, 0.2}};
    // Live file: total momentum (lambda = -damping) and the damped centre (lambda = 0), both chains.
    for (const char* preset : {"periodic", "open"}) {
        const auto damped = toda(preset, {{"sites", 3}, {"alpha", 1.3}, {"damping", 0.3}});
        check(*damped, {"momentum_n3", "center_n3"}, three);
        require(std::abs(c::libraryEigenfunctions(*damped, {"momentum_n3"}).front().eigenvalue().continuous - Complex(-0.3, 0)) < 1e-15,
                "Toda momentum decays at the damping rate");
        check(*toda(preset, {{"sites", 3}, {"alpha", 1.3}}), {"momentum_n3"}, three);
    }
    {
        std::vector<double> x(40);
        for (std::size_t j = 0; j < x.size(); ++j) x[j] = std::sin(1.7 * double(j) + 0.3);
        check(*toda("open", {{"sites", 20}, {"damping", 0.25}}), {"momentum_n20", "center_n20"}, {x});
    }
    bool refused = false;
    try { (void)c::libraryEigenfunctions(*toda("periodic", {{"sites", 4}}), {"momentum_n3"}); } catch (const std::invalid_argument&) { refused = true; }
    require(refused, "a Toda entry for 3 sites does not apply to 4");

    // Staged file (toda_lattice.with_periodic_flag.json), once SystemsToda.cpp sets c.dimensionlessGroups["periodic"]:
    // for (const char* preset : {"periodic", "open"})
    //     for (std::size_t n = 2; n <= 6; ++n) {
    //         const auto chain = toda(preset, {{"sites", double(n)}, {"alpha", 1.3}});
    //         std::vector<double> x(2 * n);
    //         for (std::size_t j = 0; j < x.size(); ++j) x[j] = 0.7 * std::sin(2.3 * double(j) + 0.4);
    //         std::vector<std::string> ids{"energy_n" + std::to_string(n)};
    //         for (std::size_t k = 3; k <= n; ++k) ids.push_back("lax_trace_" + std::to_string(k) + "_n" + std::to_string(n));
    //         check(*chain, ids, {x});
    //     }
}

}

void fput() {
// Proposed block for native/tests/system_eigenfunction_library_tests.cpp.
// Needs fput state names q_1..q_N, p_1..p_N generated for the configured sites (descriptorFor("fput", 2 * sites)).
//
// energy_n<N>: exact for any alpha, beta (check at 1e-8). mode_<k>_n<N>: exact when alpha = beta = 0 (1e-8);
// otherwise linear parts with a quadratic (alpha != 0) or cubic (alpha = 0) remainder: relative residual O(|x|);
// at the near-rest state below (|x| ~ 1e-5, alpha = beta = 0.25, N = 16) the independent check gives 3.1e-5 (mode 1), 4.3e-6 (mode 16).
// Expected eigenvalues (closed form 2 sin(k pi/(2(N + 1))), MATLAB eig agrees to 9e-16):
//   N = 16: omega_1 = 0.184536718927, omega_2 = 0.367499035633, omega_16 = 1.99146835259
//   N = 32: omega_1 = 0.0951638316475, omega_2 = 0.190112086608, omega_32 = 1.99773467837
{
    const auto state = [](std::size_t n, double scale, double seed) {
        std::vector<double> x(2 * n);
        for (std::size_t j = 0; j < x.size(); ++j) x[j] = scale * std::sin(seed * double(j + 1) + 0.2);
        return x;
    };
    const auto nonlinear = make("fput", {{"sites", 16}, {"alpha", 0.25}, {"beta", 0.25}});
    check(*nonlinear, {"energy_n16"}, {state(16, 0.5, 1.3), state(16, 0.4, 2.9)});
    {
        const auto r = c::eigenfunctionGeneratorResidual(*nonlinear, c::libraryEigenfunctions(*nonlinear, {"mode_1_n16", "mode_16_conjugate_n16"}),
                                                         state(16, 1e-5, 1.3));
        for (const double v : r) require(v < 1e-4, "FPUT modes near rest (alpha = beta = 0.25)");
    }
    const auto linear = make("fput", {{"sites", 32}, {"alpha", 0.0}, {"beta", 0.0}});
    check(*linear, {"energy_n32", "mode_1_n32", "mode_2_n32", "mode_32_n32", "mode_32_conjugate_n32"},
          {state(32, 0.5, 1.3), state(32, 0.4, 2.9)});
    const auto modes = c::libraryEigenfunctions(*linear, {"mode_1_n32", "mode_32_conjugate_n32"});
    require(std::abs(modes[0].eigenvalue().continuous - Complex(0, 0.0951638316475)) < 1e-12
                && std::abs(modes[1].eigenvalue().continuous - Complex(0, -1.99773467837)) < 1e-11,
            "FPUT normal-mode frequencies 2 sin(k pi/(2(N + 1)))");
    check(*make("fput", {{"sites", 5}}), {"energy_n5"}, {state(5, 0.5, 1.1)});
    bool refused = false;
    try { (void)c::libraryEigenfunctions(*nonlinear, {"energy_n32"}); } catch (const std::invalid_argument&) { refused = true; }
    require(refused, "an FPUT entry for 32 sites does not apply to 16");
}

}

void kuramoto() {
// Proposed block for native/tests/system_eigenfunction_library_tests.cpp.
// Needs kuramoto state names theta_1..theta_N generated for the configured oscillators (descriptorFor("kuramoto", count)).
//
// Exact (check at 1e-8): phase_sum_n<N> (any coupling and spread), cross_ratio_<j> (zero spread), rotation_<j> (zero coupling).
// sync_difference_<j>: linear parts at the synchronous state, cubic remainder: relative residual ~2.5e-7 (K = 1) and
// ~2e-6 (K = 5) at |d theta| ~ 1e-3 (independent check at the states below: 4e-7, 2e-6).
// Expected eigenvalues: phase sums and cross ratios 0; sync_difference -K (N - 1 of them; MATLAB eig: -0.999999999973 for
// N = 16, K = 1, and -4.99999999987 for N = 32, K = 5, plus 0); rotations at N = 8, spread 0.5: i omega_j,
// omega_1 = -0.5, omega_3 = -0.2142857142857143, omega_8 = 0.5.
{
    const auto phases = [](std::size_t n, double seed) {
        std::vector<double> x(n);
        for (std::size_t j = 0; j < n; ++j) x[j] = 0.37 * double(j + 1) + 0.1 * std::sin(seed * double(j + 1));  // distinct mod 2 pi
        return x;
    };
    check(*make("kuramoto", {{"oscillators", 16}, {"coupling", 1.0}, {"frequency_spread", 0.5}}), {"phase_sum_n16"},
          {phases(16, 1.3), phases(16, 2.1)});
    const auto identical = make("kuramoto", {{"oscillators", 16}, {"coupling", 1.0}, {"frequency_spread", 0.0}});
    check(*identical, {"phase_sum_n16", "cross_ratio_4", "cross_ratio_7", "cross_ratio_16"}, {phases(16, 1.3), phases(16, 2.1)});
    for (const auto& [n, coupling] : std::vector<std::pair<std::size_t, double>>{{16, 1.0}, {32, 5.0}}) {
        const auto sync = make("kuramoto", {{"oscillators", double(n)}, {"coupling", coupling}, {"frequency_spread", 0.0}});
        std::vector<double> x(n);
        for (std::size_t j = 0; j < n; ++j) x[j] = 0.4 + 1e-3 * std::sin(1.7 * double(j));
        const auto ids = std::vector<std::string>{"sync_difference_2", "sync_difference_" + std::to_string(n)};
        const auto psi = c::libraryEigenfunctions(*sync, ids);
        for (const double v : c::eigenfunctionGeneratorResidual(*sync, psi, x)) require(v < 1e-5, "Kuramoto synchrony modes");
        require(std::abs(psi[0].eigenvalue().continuous + coupling) < 1e-15, "Kuramoto synchrony rate -K");
    }
    const auto uncoupled = make("kuramoto", {{"oscillators", 8}, {"coupling", 0.0}, {"frequency_spread", 0.5}});
    check(*uncoupled, {"phase_sum_n8", "rotation_1", "rotation_3", "rotation_8"}, {phases(8, 1.3), phases(8, 2.1)});
    const auto rot = c::libraryEigenfunctions(*uncoupled, {"rotation_1", "rotation_3", "rotation_8"});
    require(std::abs(rot[0].eigenvalue().continuous - Complex(0, -0.5)) < 1e-15
                && std::abs(rot[1].eigenvalue().continuous - Complex(0, -0.2142857142857143)) < 1e-15
                && std::abs(rot[2].eigenvalue().continuous - Complex(0, 0.5)) < 1e-15, "Kuramoto uncoupled frequencies");
    bool refused = false;
    try { (void)c::libraryEigenfunctions(*make("kuramoto", {{"oscillators", 16}}), {"cross_ratio_4"}); } catch (const std::invalid_argument&) { refused = true; }
    require(refused, "cross ratios need identical oscillators");
}

}

}  // namespace

int main() {
    try {
        double_pendulum();
        spring_coupled_pendulums();
        henon_heiles();
        toda_lattice();
        fput();
        kuramoto();
    } catch (const std::exception& error) {
        std::cerr << "catalog_spectra_mechanical_tests: " << error.what() << '\n';
        return 1;
    }
    std::cout << "catalog_spectra_mechanical_tests passed\n";
    return 0;
}
