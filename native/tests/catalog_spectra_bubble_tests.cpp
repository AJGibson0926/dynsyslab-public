// Marmottant and Reddy-Szeri: the catalogue's known Koopman spectra (native/catalog/systems/<id>.json) checked against the configured
// equations. Derivations, references and the independent eigenvalue checks: research/koopman-catalog-2026-12-03 (local).
#include "CatalogSpectraSupport.hpp"

namespace {
using namespace catalog_check;

void marmottant() {
// Proposed additions to native/tests/system_eigenfunction_library_tests.cpp (inside main's try block; uses its make(),
// check() and require()): the Marmottant catalogue (native/catalog/systems/marmottant.json).
//
// Each linear principal entry satisfies grad(psi).f = lambda psi to O(|x - x*|^2): at states 1e-6 from x* the relative
// residual max|grad(psi).f - lambda psi| / max|psi| is O(1e-6) times the field's curvature. The tolerances are about 3x the
// residuals computed independently (research/koopman-catalog-2026-12-03/check/marmottant_check.m, same states):
//   kink_slow 1.63e-5, kink_fast 1.89e-4, elastic_focus 1.17e-4, buckled_slow 1.62e-5, buckled_fast 2.01e-4,
//   buckled_focus 5.70e-5, elastic_slow 1.70e-5, elastic_fast 6.54e-4.
// A wrong eigenvalue or eigenvector gives a residual of order |delta lambda|, i.e. O(1e-2) or larger.
// At the kink (defaults) the states lie on the buckled side r < 1: the linear form is the eigenfunction's linear part there.
//
// Expected eigenvalues (MATLAB, closed form and eigenvalues of the one-sided finite-difference Jacobian, agreeing to 1e-8):
//   defaults (R_b = R0, kink):            kink_slow -2.590688087, kink_fast -30.112519571
//                                          (elastic side -16.351603826 +- 27.843623894 i: not Koopman eigenvalues)
//   buckling_radius_m 0.95e-6 (elastic):  elastic_focus -16.410467225 +- 29.724483137 i
//   buckling_radius_m 0.976e-6 (buckled): buckled_slow -2.547975591, buckled_fast -31.419621188, r* = 0.987149677047
//   ... and shell_viscosity_kg_s 1e-9:    buckled_focus -2.136326405 +- 8.688644160 i
//   buckling_radius_m 0.974e-6, shell_viscosity_kg_s 1e-7 (elastic, overdamped): elastic_slow -5.210298898,
//                                          elastic_fast -200.926725429
{
    const auto rate = [](const c::ODESystem& s, const std::string& id) {
        return c::libraryEigenfunctions(s, {id}).front().eigenvalue().continuous;
    };
    const auto refused = [](const c::ODESystem& s, const std::string& id) {
        try { (void)c::libraryEigenfunctions(s, {id}); } catch (const std::invalid_argument&) { return true; }
        return false;
    };
    const double e = 1e-6;
    // Defaults: the equilibrium r* = 1 on the buckling kink; the buckled branch's node.
    const auto kink = make("marmottant", {});
    const std::vector<std::vector<double>> below{{1 - e, e}, {1 - e, -e}, {1 - 2 * e, 0}, {1 - e, 0}};
    check(*kink, {"kink_slow"}, below, 5e-5);
    check(*kink, {"kink_fast"}, below, 6e-4);
    require(std::abs(rate(*kink, "kink_slow") - Complex(-2.590688087, 0)) < 1e-8
                && std::abs(rate(*kink, "kink_fast") - Complex(-30.112519571, 0)) < 1e-8, "marmottant kink rates");
    require(refused(*kink, "elastic_focus") && refused(*kink, "buckled_slow"), "marmottant: one case at a time");
    {
        const auto bank = c::libraryEigenfunctionBank(*kink, {"kink_slow", "kink_fast"});
        const auto& s = bank.spectrum;
        require(s.regions().size() == 2 && s.lattices().size() == 1, "marmottant kink: C0 and L2 regions, one lattice");
        require(s.regions()[0].contains({-1e-3, 50}) && !s.regions()[0].contains({1e-3, 0}) && s.regions()[0].contains({0, 0})
                    && s.regions()[1].contains({16.3, 4}) && !s.regions()[1].contains({16.4, 0}),
                "marmottant kink regions: Re < 0 (C0), Re < c/2 = 16.3516 (L2)");
    }
    // The linear law only.
    require(refused(*make("marmottant", {{"shell_law", 1.0}}), "kink_slow"), "marmottant: smoothed shell laws excluded");
    // R_b < R0: r* = 1 inside the elastic branch, an underdamped focus.
    const auto elastic = make("marmottant", {{"buckling_radius_m", 0.95e-6}});
    const std::vector<std::vector<double>> around{{1 + e, e}, {1 - e, -e}, {1 + 2 * e, 0}, {1, e}};
    check(*elastic, {"elastic_focus", "elastic_focus_conjugate"}, around, 4e-4);
    require(std::abs(rate(*elastic, "elastic_focus") - Complex(-16.410467225, 29.724483137)) < 1e-8, "marmottant elastic focus rate");
    require(refused(*elastic, "kink_slow"), "marmottant: no kink inside the elastic branch");
    // R_b > R0: r* = G^(1/(3 kappa)) inside the buckled branch.
    const auto buckled = make("marmottant", {{"buckling_radius_m", 0.976e-6}});
    const double rb = std::exp(std::log(buckled->configuration().dimensionlessGroups.at("gas_pressure_ratio")) / (3 * 1.095));
    require(std::abs(rb - 0.987149677047) < 1e-11, "marmottant buckled equilibrium radius");
    const std::vector<std::vector<double>> inside{{rb - e, e}, {rb - e, -e}, {rb - 2 * e, 0}, {rb - e, 0}};
    check(*buckled, {"buckled_slow"}, inside, 5e-5);
    check(*buckled, {"buckled_fast"}, inside, 6e-4);
    require(std::abs(rate(*buckled, "buckled_slow") - Complex(-2.547975591, 0)) < 1e-8
                && std::abs(rate(*buckled, "buckled_fast") - Complex(-31.419621188, 0)) < 1e-8, "marmottant buckled rates");
    const auto soft = make("marmottant", {{"buckling_radius_m", 0.976e-6}, {"shell_viscosity_kg_s", 1e-9}});
    check(*soft, {"buckled_focus", "buckled_focus_conjugate"}, inside, 2e-4);
    require(std::abs(rate(*soft, "buckled_focus") - Complex(-2.136326405, 8.688644160)) < 1e-8, "marmottant buckled focus rate");
    // R_b < R0 with a viscous shell: the elastic branch overdamped.
    const auto stiff = make("marmottant", {{"buckling_radius_m", 0.974e-6}, {"shell_viscosity_kg_s", 1e-7}});
    check(*stiff, {"elastic_slow"}, around, 5e-5);
    check(*stiff, {"elastic_fast"}, around, 2e-3);
    require(std::abs(rate(*stiff, "elastic_slow") - Complex(-5.210298898, 0)) < 1e-8
                && std::abs(rate(*stiff, "elastic_fast") - Complex(-200.926725429, 0)) < 1e-7, "marmottant elastic node rates");
}

}

void reddy_szeri() {
// Proposed additions to native/tests/system_eigenfunction_library_tests.cpp (inside main's try block; uses its make(),
// check() and require()): the Reddy-Szeri catalogue (native/catalog/systems/reddy_szeri.json).
//
// Each linear principal entry satisfies grad(psi).f = lambda psi to O(|x - x*|^2). States: x* + 1e-6 * three fixed
// patterns over all 12 states (radius below r* < 1, on the adiabatic side). Tolerances about 3x the residuals computed
// independently (research/koopman-catalog-2026-12-03/check/reddy_szeri_check.m, same states), defaults / compressible:
//   radial 4.69e-5 / 4.81e-5, translation_final_position 2.80e-6 / 2.78e-6, translation_velocity_mode 9.29e-6 / 9.03e-6,
//   shape_2 9.42e-6 / 8.87e-6, shape_3 4.13e-5 / 3.92e-5, shape_4 3.73e-5 / 3.60e-5, shape_5 1.05e-4 / 1.01e-4.
//
// Expected eigenvalues (MATLAB: closed form, and the eigenvalues of the 12x12 central-difference Jacobian, agreeing to 1e-9):
//   defaults (R0 = 2 um, air-water 20 C, liquid and gas sound speeds 0): r* = 0.996207723049595
//     radial -0.256979643 +- 6.354311154 i, translation 0 and -2.312816790,
//     shapes +-5.344210713 i, +-9.757149199 i, +-14.635723799 i, +-19.996205492 i
//   liquid_sound_speed_m_s 1500, gas_sound_speed_m_s 340, kappa 1.4: r* = 0.996408074965705
//     radial -0.391871216 +- 6.339910230 i, translation 0 and -2.249793957,
//     shapes +-5.199106992 i, +-9.492227260 i, +-14.238340891 i, +-19.453277080 i
{
    const auto rate = [](const c::ODESystem& s, const std::string& id) {
        return c::libraryEigenfunctions(s, {id}).front().eigenvalue().continuous;
    };
    const auto refused = [](const c::ODESystem& s, const std::string& id) {
        try { (void)c::libraryEigenfunctions(s, {id}); } catch (const std::invalid_argument&) { return true; }
        return false;
    };
    const auto states = [](double r) {
        const double e = 1e-6;
        const double p[3][12]{{-1, 1, 0.5, 1, 1, -1, 1, 1, -1, 1, 1, -1},
                              {-2, 0, -1, -1, 0, 1, -1, 0, 0, 1, 1, 1},
                              {1, -1, 0, 1, -1, -1, 0, 1, 1, 0, -1, 1}};
        std::vector<std::vector<double>> out;
        for (const auto& row : p) {
            std::vector<double> x(12);
            for (int i = 0; i < 12; ++i) x[i] = e * row[i];
            x[0] += r;
            out.push_back(x);
        }
        return out;
    };
    const struct Case {
        std::map<std::string, double> parameters;
        double radius;
        Complex radial, translation, shape[4];
    } cases[]{
        {{}, 0.996207723049595, {-0.256979643, 6.354311154}, {-2.312816790, 0},
         {{0, 5.344210713}, {0, 9.757149199}, {0, 14.635723799}, {0, 19.996205492}}},
        {{{"liquid_sound_speed_m_s", 1500}, {"gas_sound_speed_m_s", 340}, {"kappa", 1.4}}, 0.996408074965705,
         {-0.391871216, 6.339910230}, {-2.249793957, 0},
         {{0, 5.199106992}, {0, 9.492227260}, {0, 14.238340891}, {0, 19.453277080}}}};
    for (const auto& k : cases) {
        const auto s = make("reddy_szeri", k.parameters);
        const auto x = states(k.radius);
        check(*s, {"radial", "radial_conjugate"}, x, 1.5e-4);
        check(*s, {"translation_final_position"}, x, 1e-5);
        check(*s, {"translation_velocity_mode", "shape_2", "shape_2_conjugate"}, x, 3e-5);
        check(*s, {"shape_3", "shape_3_conjugate", "shape_4", "shape_4_conjugate"}, x, 1.5e-4);
        check(*s, {"shape_5", "shape_5_conjugate"}, x, 3.5e-4);
        require(std::abs(rate(*s, "radial") - k.radial) < 1e-8 && std::abs(rate(*s, "radial_conjugate") - std::conj(k.radial)) < 1e-8
                    && std::abs(rate(*s, "translation_final_position")) < 1e-14
                    && std::abs(rate(*s, "translation_velocity_mode") - k.translation) < 1e-8, "reddy_szeri radial and translation rates");
        for (int n = 2; n <= 5; ++n)
            require(std::abs(rate(*s, "shape_" + std::to_string(n)) - k.shape[n - 2]) < 1e-8
                        && std::abs(rate(*s, "shape_" + std::to_string(n) + "_conjugate") - std::conj(k.shape[n - 2])) < 1e-8,
                    "reddy_szeri shape " + std::to_string(n) + " rate");
        require(refused(*s, "radial_slow") && refused(*s, "translation_frozen_position"), "reddy_szeri: underdamped, translation on");
        const auto bank = c::libraryEigenfunctionBank(*s);
        require(bank.spectrum.regions().size() == 1 && bank.spectrum.lattices().size() == 1
                    && bank.spectrum.regions()[0].contains({-1e-3, 3}) && !bank.spectrum.regions()[0].contains({1e-3, 3}),
                "reddy_szeri: the C0 region and the lattice");
    }
    // No vapour pressure: r* = 1, on the gas-law switch; the smooth entries do not apply.
    require(refused(*make("reddy_szeri", {{"vapor_pressure_pa", 0.0}}), "radial"), "reddy_szeri: r* = 1 is the kink");
    // Translation disabled: position and velocity are exactly constant.
    const auto frozen = make("reddy_szeri", {{"translation_enabled", 0.0}});
    check(*frozen, {"translation_frozen_position", "translation_frozen_velocity"},
          {{1.1, 0.2, 0.3, 0.4, 0.01, 0.02, -0.01, 0.0, 0.03, -0.02, 0.0, 0.01}, {0.8, -0.5, -2.0, 1.5, 0, 0, 0, 0, 0, 0, 0, 0}}, 1e-14);
    require(refused(*frozen, "translation_velocity_mode"), "reddy_szeri: no translation mode when it is disabled");
}

}

}  // namespace

int main() {
    try {
        marmottant();
        reddy_szeri();
    } catch (const std::exception& error) {
        std::cerr << "catalog_spectra_bubble_tests: " << error.what() << '\n';
        return 1;
    }
    std::cout << "catalog_spectra_bubble_tests passed\n";
    return 0;
}
