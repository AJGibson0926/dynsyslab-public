// Chaotic and neural systems: the catalogue's known Koopman spectra (native/catalog/systems/<id>.json) checked against the configured
// equations. Derivations, references and the independent eigenvalue checks: research/koopman-catalog-2026-12-03 (local).
#include "CatalogSpectraSupport.hpp"

namespace {
using namespace catalog_check;

void linearPart(const c::ODESystem& system, const std::string& id, const std::vector<double>& xs, Complex lambda) {
    const auto psi = c::libraryEigenfunctions(system, {id});
    const auto where = system.descriptor().identifier + "/" + id;
    require(std::abs(psi.front().eigenvalue().continuous - lambda) < 1e-8 * std::max(1.0, std::abs(lambda)), where + " eigenvalue");
    const double u[]{0.6, -0.48, 0.64, 0.3};
    const auto at = [&](double scale) {
        auto x = xs;
        for (std::size_t i = 0; i < x.size(); ++i) x[i] += scale * u[i] * std::max(1.0, std::abs(xs[i]));
        return c::eigenfunctionGeneratorResidual(system, psi, x).front();
    };
    const double far = at(1e-4), close = at(1e-5);
    require(std::isfinite(far) && (close < 1e-9 || (far / close > 5 && at(1e-6) < 1e-2)),
            where + " linear part: residual " + std::to_string(far) + " -> " + std::to_string(close));
}
void lorenz() {
// Proposed additions to native/tests/system_eigenfunction_library_tests.cpp for native/catalog/systems/lorenz.json.
// Uses that file's make(), check() and require(). Exact entries: check() at tolerance 1e-8 (relative generator residual,
// exact gradients). Principal entries are linear parts only (the system has no drift expressions): the helper
// linearPart (shared by the five proposals; add it once, after check()) tests the eigenvalue against the independent
// MATLAB value and that the relative residual |grad(psi).f - L psi| / |psi| falls linearly with the distance from x*
// (it is O(|x - x*|^2)/O(|x - x*|)), or vanishes where the field is affine (Chua).
// Expected values: research/koopman-catalog-2026-12-03/check/check_catalog_chaos_neuro.log (MATLAB eig of the Jacobian).

// ---- helper (add once) ----

// ---- in main() ----
// Lorenz at the classical parameters: the origin (saddle) and C+- (saddle-foci); the mixing attractor's regions.
{
    const auto lorenz = make("lorenz", {{"sigma", 10.0}, {"rho", 28.0}, {"beta", 8.0 / 3}});
    const double q = std::sqrt(8.0 / 3 * 27);  // C+- = (+-q, +-q, rho - 1)
    linearPart(*lorenz, "origin_unstable", {0, 0, 0}, 11.82772345);
    linearPart(*lorenz, "origin_stable", {0, 0, 0}, -22.82772345);
    linearPart(*lorenz, "origin_z", {0, 0, 0}, -8.0 / 3);
    for (const auto& [prefix, s] : std::vector<std::pair<std::string, double>>{{"cplus", 1.0}, {"cminus", -1.0}}) {
        linearPart(*lorenz, prefix + "_real", {s * q, s * q, 27}, -13.85457791);
        linearPart(*lorenz, prefix + "_focus", {s * q, s * q, 27}, {0.09395562391, 10.19450522});
        linearPart(*lorenz, prefix + "_focus_conjugate", {s * q, s * q, 27}, {0.09395562391, -10.19450522});
    }
    bool refused = false;  // three real roots only for 1 < rho < ~1.35
    try { (void)c::libraryEigenfunctions(*lorenz, {"cplus_upper"}); } catch (const std::invalid_argument&) { refused = true; }
    require(refused, "lorenz: cplus_upper does not apply at rho = 28");
    const auto s = c::libraryEigenfunctionBank(*lorenz, {"origin_unstable"}).spectrum;
    const c::SpectralRegion* constants = nullptr; const c::SpectralRegion* axis = nullptr;
    for (const auto& r : s.regions()) {
        if (r.name == "attractor_constants") constants = &r;
        if (r.name == "attractor_continuous") axis = &r;
    }
    require(constants && axis && axis->part == "continuous" && axis->contains({0, 37.0}) && axis->contains({0, -1e6})
                && !axis->contains({1e-6, 1.0}) && constants->contains({0, 0}) && !constants->contains({0, 1e-3}),
            "lorenz: the classical attractor's L2(mu) spectrum");
    const auto moved = make("lorenz", {{"sigma", 10.0}, {"rho", 24.06}, {"beta", 8.0 / 3}});
    for (const auto& r : c::libraryEigenfunctionBank(*moved, {"origin_unstable"}).spectrum.regions())
        require(r.name.rfind("attractor", 0) != 0, "lorenz: the attractor regions hold at the classical parameters only");
}
// rho = 0.5: the origin is a global sink (real rates), with its lattice and its L2 / C0 regions.
{
    const auto sink = make("lorenz", {{"sigma", 10.0}, {"rho", 0.5}, {"beta", 8.0 / 3}});
    linearPart(*sink, "origin_unstable", {0, 0, 0}, -0.4750621894);
    linearPart(*sink, "origin_stable", {0, 0, 0}, -10.52493781);
    linearPart(*sink, "origin_z", {0, 0, 0}, -8.0 / 3);
    const auto s = c::libraryEigenfunctionBank(*sink, {"origin_unstable", "origin_stable", "origin_z"}).spectrum;
    require(s.lattices().size() == 1 && s.lattices()[0].generators.size() == 3, "lorenz: the origin's lattice");
    bool l2 = false;
    for (const auto& r : s.regions())
        if (r.name == "origin_l2") l2 = r.contains({6.83, 50.0}) && !r.contains({6.84, 0.0});  // (sigma + beta + 1)/2 = 6.8333
    require(l2, "lorenz: L2 eigenvalues Re lambda < (sigma + beta + 1)/2");
}
// rho = 1.2: C+- have three real roots.
{
    const auto lorenz = make("lorenz", {{"sigma", 10.0}, {"rho", 1.2}, {"beta", 8.0 / 3}});
    const double q = std::sqrt(8.0 / 3 * 0.2);
    for (const double s : {1.0, -1.0}) {
        const std::string p = s > 0 ? "cplus" : "cminus";
        linearPart(*lorenz, p + "_real", {s * q, s * q, 0.2}, -0.4446842051);
        linearPart(*lorenz, p + "_upper", {s * q, s * q, 0.2}, -2.170479419);
        linearPart(*lorenz, p + "_lower", {s * q, s * q, 0.2}, -11.05150304);
    }
}
// rho = 10: C+- are attracting foci.
{
    const auto lorenz = make("lorenz", {{"sigma", 10.0}, {"rho", 10.0}, {"beta", 8.0 / 3}});
    const double q = std::sqrt(8.0 / 3 * 9);
    linearPart(*lorenz, "cplus_real", {q, q, 9}, -12.47567248);
    linearPart(*lorenz, "cplus_focus", {q, q, 9}, {-0.5954970955, 6.174160922});
    linearPart(*lorenz, "cminus_focus_conjugate", {-q, -q, 9}, {-0.5954970955, -6.174160922});
}
// Exact Darboux eigenfunctions (constant cofactor) on their parameter families: exact everywhere.
{
    const std::vector<std::vector<double>> states{{0.7, -1.2, 2.5}, {-3.0, 0.4, -1.1}, {5.0, 6.0, 20.0}};
    check(*make("lorenz", {{"sigma", 10.0}, {"rho", 28.0}, {"beta", 20.0}}), {"darboux_beta_2sigma"}, states);   // L = -20
    check(*make("lorenz", {{"sigma", 10.0}, {"rho", 0.0}, {"beta", 1.0}}), {"darboux_yz"}, states);              // L = -2
    check(*make("lorenz", {{"sigma", 1.0}, {"rho", 28.0}, {"beta", 1.0}}), {"darboux_sigma1"}, states);          // L = -2
    check(*make("lorenz", {{"sigma", 0.75}, {"rho", 0.5}, {"beta", 2.5}}), {"darboux_quartic_family"}, states);  // L = -3
    check(*make("lorenz", {{"sigma", 1.0 / 3}, {"rho", 28.0}, {"beta", 0.0}}), {"darboux_sigma_third"}, states); // L = -4/3
    check(*make("lorenz", {{"sigma", 1.0}, {"rho", 28.0}, {"beta", 4.0}}), {"darboux_beta4"}, states);           // L = -4
    const auto e = c::libraryEigenfunctions(*make("lorenz", {{"sigma", 0.75}, {"rho", 0.5}, {"beta", 2.5}}), {"darboux_quartic_family"});
    require(std::abs(e.front().eigenvalue().continuous - Complex(-3.0, 0)) < 1e-14, "lorenz: quartic family eigenvalue -4 sigma");
    bool refused = false;
    try { (void)c::libraryEigenfunctions(*make("lorenz", {}), {"darboux_beta_2sigma"}); } catch (const std::invalid_argument&) { refused = true; }
    require(refused, "lorenz: no Darboux eigenfunction at the classical parameters");
}

}

void rossler() {
// Proposed additions to native/tests/system_eigenfunction_library_tests.cpp for native/catalog/systems/rossler.json.
// Uses make(), check(), require() and the linearPart() helper of tests/lorenz.cpp.txt (add it once).
// Principal entries are linear parts only (no drift expressions): residual O(|x - x*|^2), checked by its linear decay.
// Expected eigenvalues: MATLAB eig of the Jacobian (check/check_catalog_chaos_neuro.log).

// Equilibria (a z, -z, z), a z^2 - c z + b = 0.
const auto rosslerEquilibrium = [](double a, double b, double cc, double sign) {
    const double z = (cc + sign * std::sqrt(cc * cc - 4 * a * b)) / (2 * a);
    return std::vector<double>{a * z, -z, z};
};
{
    const auto r = make("rossler", {{"a", 0.2}, {"b", 0.2}, {"c", 5.7}});
    const auto inner = rosslerEquilibrium(0.2, 0.2, 5.7, -1.0), outer = rosslerEquilibrium(0.2, 0.2, 5.7, 1.0);
    linearPart(*r, "zminus_real", inner, -5.686975507);
    linearPart(*r, "zminus_focus", inner, {0.09700085609, 0.995193491});
    linearPart(*r, "zminus_focus_conjugate", inner, {0.09700085609, -0.995193491});
    linearPart(*r, "zplus_real", outer, 0.1929829873);
    linearPart(*r, "zplus_focus", outer, {-4.596071e-06, 5.428025931});
    linearPart(*r, "zplus_focus_conjugate", outer, {-4.596071e-06, -5.428025931});
}
{
    const auto r = make("rossler", {{"a", 0.1}, {"b", 0.1}, {"c", 14.0}});
    linearPart(*r, "zminus_real", rosslerEquilibrium(0.1, 0.1, 14, -1.0), -13.99877798);
    linearPart(*r, "zminus_focus", rosslerEquilibrium(0.1, 0.1, 14, -1.0), {0.04974614887, 0.9987545048});
    linearPart(*r, "zplus_real", rosslerEquilibrium(0.1, 0.1, 14, 1.0), 0.09928572814);
    linearPart(*r, "zplus_focus", rosslerEquilibrium(0.1, 0.1, 14, 1.0), {-2.5149159e-08, 11.87403829});
}
// a = -0.2: the inner equilibrium is an attracting focus: its lattice and L2 region (Re lambda < -tr/2 = 2.9535).
{
    const auto r = make("rossler", {{"a", -0.2}, {"b", 0.2}, {"c", 5.7}});
    const auto inner = rosslerEquilibrium(-0.2, 0.2, 5.7, -1.0);
    linearPart(*r, "zminus_real", inner, -5.701051827);
    linearPart(*r, "zminus_focus", inner, {-0.1029785491, 0.9958261594});
    linearPart(*r, "zplus_real", rosslerEquilibrium(-0.2, 0.2, 5.7, 1.0), 5.254505208);
    const auto s = c::libraryEigenfunctionBank(*r, {"zminus_real", "zminus_focus", "zminus_focus_conjugate"}).spectrum;
    bool l2 = false;
    for (const auto& region : s.regions())
        if (region.name == "zminus_l2") l2 = region.contains({2.95, 0.0}) && !region.contains({2.96, 0.0});
    require(l2 && s.lattices().size() == 1, "rossler: attracting inner focus, its L2 region and lattice");
}
// The degenerate limit a = b = c = 0: x^2 + y^2 + 2z is conserved (exact).
check(*make("rossler", {{"a", 0.0}, {"b", 0.0}, {"c", 0.0}}), {"degenerate_invariant"}, {{0.7, -1.2, 2.5}, {-3.0, 0.4, -1.1}});

}

void chua() {
// Proposed additions to native/tests/system_eigenfunction_library_tests.cpp for native/catalog/systems/chua.json.
// Uses make(), check(), require() and linearPart() (tests/lorenz.cpp.txt).
// The field is affine on each region (|x| < 1 slope m0, |x| > 1 slope m1), so each region's linear eigenfunctions satisfy
// grad(psi).f = L psi EXACTLY at every state of that region: check() at 1e-8 with states well inside the region
// (not on |x| = 1, where the Jacobian switches). Expected eigenvalues: MATLAB eig (check/check_catalog_chaos_neuro.log).
{
    const auto chua = make("chua", {{"alpha", 15.6}, {"beta", 28.0}, {"m0", -1.143}, {"m1", -0.714}});
    check(*chua, {"origin_real", "origin_focus", "origin_focus_conjugate"}, {{0.3, -0.2, 0.5}, {-0.8, 1.0, -2.0}, {0.95, 0.3, 0.1}});
    check(*chua, {"pplus_real", "pplus_focus", "pplus_focus_conjugate"}, {{1.4, 0.1, -1.2}, {2.5, -0.3, 0.4}, {1.05, 2.0, 3.0}});
    check(*chua, {"pminus_real", "pminus_focus", "pminus_focus_conjugate"}, {{-1.4, -0.1, 1.2}, {-2.5, 0.3, -0.4}, {-1.05, -2.0, -3.0}});
    // Eigenvalues; k = (m1 - m0)/(1 + m1) = 1.5.
    linearPart(*chua, "origin_real", {0, 0, 0}, 3.47564237);
    linearPart(*chua, "origin_focus", {0, 0, 0}, {-1.122421185, 4.087987272});
    linearPart(*chua, "pplus_real", {1.5, 0, -1.5}, -6.07259222);
    linearPart(*chua, "pplus_focus", {1.5, 0, -1.5}, {0.3054961102, 4.525326367});
    linearPart(*chua, "pminus_focus_conjugate", {-1.5, 0, 1.5}, {0.3054961102, -4.525326367});
    // The pointwise lattices load with their generators; no region applies (every equilibrium is unstable).
    const auto s = c::libraryEigenfunctionBank(*chua, {"origin_real", "origin_focus", "origin_focus_conjugate"}).spectrum;
    require(s.lattices().size() == 1 && s.regions().empty(), "chua: the inner region's lattice, no sink regions");
    // Outside its region an entry is not an eigenfunction: the origin's mode fails at x = 2.
    const auto psi = c::libraryEigenfunctions(*chua, {"origin_real"});
    require(c::eigenfunctionGeneratorResidual(*chua, psi, {2.0, 0.1, -0.3}).front() > 1e-3, "chua: the origin's mode is local to |x| < 1");
}

}

void hindmarsh_rose() {
// Proposed additions to native/tests/system_eigenfunction_library_tests.cpp for native/catalog/systems/hindmarsh_rose.json.
// Uses make(), check(), require() and linearPart() (tests/lorenz.cpp.txt). Principal entries are linear parts only
// (no drift expressions). Expected eigenvalues: MATLAB eig of the Jacobian (check/check_catalog_chaos_neuro.log).

// The unique equilibrium: a x^3 + (d - b) x^2 + s x - (c + s x_r + I) = 0, y = c - d x^2, z = s (x - x_r).
const auto hrEquilibrium = [](std::map<std::string, double> p) {
    const double x = c::realPolynomialRoot(0, {p["a"], p["d"] - p["b"], p["s"], -(p["c"] + p["s"] * p["x_r"] + p["current"])});
    return std::vector<double>{x, p["c"] - p["d"] * x * x, p["s"] * (x - p["x_r"])};
};
{
    std::map<std::string, double> p{{"a", 1.0}, {"b", 3.0}, {"c", 1.0}, {"d", 5.0}, {"r", 0.006}, {"s", 4.0}, {"x_r", -1.6}, {"current", 3.25}};
    const auto hr = make("hindmarsh_rose", p);
    const auto xs = hrEquilibrium(p);  // (-0.69513024, -1.4160303, 3.619479)
    linearPart(*hr, "rest_real", xs, 0.1727381133);
    linearPart(*hr, "rest_upper", xs, 0.01360834358);
    linearPart(*hr, "rest_lower", xs, -6.812746061);
    p["b"] = 2.7; p["r"] = 0.01; p["current"] = 4.0;  // standard_spiking
    const auto spiking = make("hindmarsh_rose", p);
    linearPart(*spiking, "rest_real", hrEquilibrium(p), 0.2996141743);
    linearPart(*spiking, "rest_upper", hrEquilibrium(p), 0.01990703604);
    linearPart(*spiking, "rest_lower", hrEquilibrium(p), -4.286623096);
}
{
    std::map<std::string, double> p{{"a", 1.0}, {"b", 3.0}, {"c", 1.0}, {"d", 5.0}, {"r", 0.006}, {"s", 4.0}, {"x_r", -1.6}, {"current", 1.0}};
    const auto hr = make("hindmarsh_rose", p);  // attracting focus: regions and lattice apply
    linearPart(*hr, "rest_real", hrEquilibrium(p), -15.18081572);
    linearPart(*hr, "rest_focus", hrEquilibrium(p), {-0.01214899971, 0.03916973578});
    linearPart(*hr, "rest_focus_conjugate", hrEquilibrium(p), {-0.01214899971, -0.03916973578});
    const auto s = c::libraryEigenfunctionBank(*hr, {"rest_real", "rest_focus", "rest_focus_conjugate"}).spectrum;
    bool l2 = false;
    for (const auto& region : s.regions())
        if (region.name == "rest_l2") l2 = region.contains({7.60, 1.0}) && !region.contains({7.61, 1.0});  // -tr/2 = 7.60256
    require(l2 && s.lattices().size() == 1, "hindmarsh_rose: attracting focus at I = 1");
    p["current"] = 8.0;  // repelling focus
    const auto up = make("hindmarsh_rose", p);
    linearPart(*up, "rest_real", hrEquilibrium(p), -0.01462349651);
    linearPart(*up, "rest_focus", hrEquilibrium(p), {0.6237248384, 1.539429083});
}
// r = 0: the adaptation variable is conserved (exact).
check(*make("hindmarsh_rose", {{"r", 0.0}}), {"adaptation_frozen"}, {{0.7, -1.2, 2.5}, {-3.0, 0.4, -1.1}});

}

void hodgkin_huxley() {
// Proposed additions to native/tests/system_eigenfunction_library_tests.cpp for native/catalog/systems/hodgkin_huxley.json.
// Uses make(), check(), require() and linearPart() (tests/lorenz.cpp.txt). Only the passive membrane (g_na = g_k = 0)
// has closed forms: V - V* is exact; the gate modes are linear parts at the rest state (no drift expressions).
// Expected eigenvalues (1/s): MATLAB eig of the Jacobian (check/check_catalog_chaos_neuro.log).

// The rest state (V*, q_inf(V*)) with the rate functions of native/src/HodgkinHuxleyRates.hpp (V* away from -40 and -55).
const auto hhRest = [](double v) {
    const auto ratio = [](double x, double scale, double k) { return k * x / -std::expm1(-x / scale); };
    const double am = ratio(v + 40, 10, .1), bm = 4 * std::exp(-(v + 65) / 18), ah = .07 * std::exp(-(v + 65) / 20),
                 bh = 1 / (1 + std::exp(-(v + 35) / 10)), an = ratio(v + 55, 10, .01), bn = .125 * std::exp(-(v + 65) / 80);
    return std::vector<double>{v, am / (am + bm), ah / (ah + bh), an / (an + bn)};
};
{
    const auto passive = make("hodgkin_huxley", {{"g_na", 0.0}, {"g_k", 0.0}});  // g_l = 0.3, C = 1, e_l = -54.387
    check(*passive, {"passive_voltage"}, {{-60.0, 0.1, 0.5, 0.3}, {-20.0, 0.8, 0.1, 0.9}, {-54.387, 0.05, 0.6, 0.32}});
    const auto rest = hhRest(-54.387);  // (-54.387, 0.1678647, 0.24661007, 0.48500759)
    linearPart(*passive, "passive_voltage", rest, -300.0);
    linearPart(*passive, "passive_gate_m", rest, -2665.638133);
    linearPart(*passive, "passive_gate_h", rest, -166.9663197);
    linearPart(*passive, "passive_gate_n", rest, -212.5663886);
    const auto s = c::libraryEigenfunctionBank(*passive, {"passive_voltage", "passive_gate_m", "passive_gate_h", "passive_gate_n"}).spectrum;
    bool l2 = false;
    for (const auto& region : s.regions())
        if (region.name == "passive_l2") l2 = region.contains({1672.5, 0.0}) && !region.contains({1672.7, 0.0});  // -tr/2 = 1672.586
    require(l2 && s.lattices().size() == 1, "hodgkin_huxley: the passive rest state's L2 region and lattice");

    const auto biased = make("hodgkin_huxley", {{"g_na", 0.0}, {"g_k", 0.0}, {"bias_current", 3.0}});  // V* = -44.387
    linearPart(*biased, "passive_gate_m", hhRest(-44.387), -2069.320471);
    linearPart(*biased, "passive_gate_h", hhRest(-44.387), -306.13726);
    linearPart(*biased, "passive_gate_n", hhRest(-44.387), -258.8867078);
}
// With the active conductances on (the squid-axon defaults) nothing is stated.
{
    std::size_t count = 0;  // an empty selection, or a refusal: either way nothing applies
    try { count = c::libraryEigenfunctions(*make("hodgkin_huxley", {}), {}).size(); } catch (const std::invalid_argument&) {}
    require(count == 0, "hodgkin_huxley: no closed-form entries with g_na, g_k > 0");
    bool refused = false;
    try { (void)c::libraryEigenfunctions(*make("hodgkin_huxley", {}), {"passive_voltage"}); } catch (const std::invalid_argument&) { refused = true; }
    require(refused, "hodgkin_huxley: passive_voltage needs g_na = g_k = 0");
}

}

}  // namespace

int main() {
    try {
        lorenz();
        rossler();
        chua();
        hindmarsh_rose();
        hodgkin_huxley();
    } catch (const std::exception& error) {
        std::cerr << "catalog_spectra_chaotic_tests: " << error.what() << '\n';
        return 1;
    }
    std::cout << "catalog_spectra_chaotic_tests passed\n";
    return 0;
}
