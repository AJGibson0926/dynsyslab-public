// Tests of the Krawczyk enclosure of a saddle cycle and of its multipliers (core/CertifiedSaddle.hpp): the period-1 saddle of
// the driven pendulum theta'' + 0.75 theta' + 2.25 sin theta = 2.25 gamma cos t at its first band merge, gamma = 1.0859472;
// then the saddle over a (damping, amplitude) box and the damping derivatives of its multipliers against finite differences.
#include <dynsyslab/core/CertifiedSaddle.hpp>
#include <dynsyslab/core/ForcedOrbitShooting.hpp>
#include <dynsyslab/core/System.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
}  // namespace

int main() {
    try {
        using namespace dynsyslab::core;
        using dynsyslab::numerics::Interval;
        const double pi = std::acos(-1.0), T = 2 * pi, merge = 2.25 * 1.0859472;
        SystemConfiguration c;
        c.identifier = "nonlinear_pendulum";
        c.parameters = {{"length_m", 1.0}, {"mass_kg", 1.0}, {"gravity_m_s2", 2.25}, {"damping_n_m_s", 0.75}};
        c.driver = {2.25 * 1.062, 1 / T, 0.0};
        const auto system = createSystem(c);
        StroboscopicSettings s;
        s.angles = {0};
        std::vector<double> x{-pi / 2, 0.0};
        for (int k = 0; k < 2000; ++k) x = stroboscopicMap(*system, c.driver, s, x);
        const auto sink = forcedOrbitShooting(*system, c.driver, s, {x}, 1);
        auto target = c.driver;
        target.amplitude = merge;
        const auto saddle = continueForcedOrbit(*system, target, s, sink, c.driver.amplitude, merge, 0.004);
        require(saddle.complete && orbitStability(saddle.orbit).type == "saddle", "numerical saddle at the merge");
        const double au = saddle.orbit.multipliers[0].real(), as = saddle.orbit.multipliers[1].real();
        const double chi = orbitStability(saddle.orbit).crisisExponent;

        DrivenSineOscillator osc;
        osc.beta = 0.75;
        osc.a = 2.25;
        osc.amplitude = Interval(merge);
        const std::vector<std::array<double, 2>> seed{{saddle.orbit.points[0][0], saddle.orbit.points[0][1]}};
        const auto thin = certifySaddle(osc, seed, {0});
        require(thin.orbitProved && thin.saddleProved, "saddle proved at one amplitude");
        require(thin.unstable.contains(au) || std::abs(thin.unstable.mid() / au - 1) < 1e-8, "unstable multiplier enclosed");
        require(std::abs(thin.stable.mid() / as - 1) < 1e-6, "stable multiplier enclosed");
        require(thin.crisisExponent.width() < 1e-6 && std::abs(thin.crisisExponent.mid() - chi) < 1e-6, "crisis exponent enclosed");
        osc.amplitude = Interval(merge - 2.25e-6, merge + 2.25e-6);
        const auto range = certifySaddle(osc, seed, {0});
        require(range.orbitProved && range.saddleProved && range.crisisExponent.contains(thin.crisisExponent.mid()),
                "saddle and exponent over an amplitude interval");
        // Damping derivatives at one (beta, A): central differences of the numerical multipliers at beta +- 1e-4.
        const auto at = [&](double beta) {
            auto d = c;
            d.parameters["damping_n_m_s"] = beta;
            const auto sys = createSystem(d);
            const auto o = forcedOrbitShooting(*sys, target, s, saddle.orbit.points, 1);
            return std::array<double, 3>{o.multipliers[0].real(), o.multipliers[1].real(), orbitStability(o).crisisExponent};
        };
        const double h = 1e-4;
        const auto up = at(0.75 + h), down = at(0.75 - h);
        const double dau = (up[0] - down[0]) / (2 * h), dr = (up[2] - down[2]) / (2 * h);
        osc.amplitude = Interval(merge);
        const auto sens = certifySaddleOverBox(osc, seed, {0}, SaddleBoxOptions{});
        require(sens.saddleProved && sens.sensitivity.proved, "damping derivatives enclosed");
        const auto near = [](Interval x, double v, double tol) { return x.lo - tol <= v && v <= x.hi + tol; };
        require(near(sens.sensitivity.unstable, dau, 1e-3 * (1 + std::abs(dau))), "d a_u / d beta matches finite differences");
        require(near(sens.sensitivity.ratioDerivative, dr, 1e-3 * (1 + std::abs(dr))), "dr / d beta matches finite differences");
        require(sens.sensitivity.ratioDerivative.width() < 1e-3 * (1 + std::abs(dr)), "dr / d beta enclosure is tight");
        require(near(sens.sensitivity.ratio, chi - 0.5, 1e-6), "r = chi - 1/2");

        // The saddle over a damping interval and an amplitude interval at once.
        osc.beta = Interval(0.75 - 4e-6, 0.75 + 4e-6);
        osc.amplitude = Interval(merge - 2.25e-6, merge + 2.25e-6);
        const auto box = certifySaddleOverBox(osc, seed, {0}, SaddleBoxOptions{2, true});
        require(box.orbitProved && box.saddleProved && box.sensitivity.proved, "saddle and derivatives over a (beta, A) box");
        require(box.crisisExponent.contains(thin.crisisExponent.mid()), "the box exponent holds the point one");
        require(box.sensitivity.ratioDerivative.contains(sens.sensitivity.ratioDerivative.mid()), "box dr/dbeta holds the point one");
        // The same box by multiple shooting in four segments per period.
        const auto shot = certifySaddleOverBox(osc, seed, {0}, SaddleBoxOptions{2, true, 4});
        require(shot.orbitProved && shot.saddleProved && shot.sensitivity.proved && shot.boxes.size() == 1,
                "saddle and derivatives over the box by segmented shooting");
        require(shot.crisisExponent.contains(thin.crisisExponent.mid()) &&
                shot.sensitivity.ratioDerivative.contains(sens.sensitivity.ratioDerivative.mid()), "segmented shooting agrees");
        std::cout << "dr/dbeta in [" << box.sensitivity.ratioDerivative.lo << ", " << box.sensitivity.ratioDerivative.hi
                  << "] over " << box.cells.size() << " cell(s); finite difference " << dr << "\n";
        std::cout << "certified saddle tests passed: a_u in [" << range.unstable.lo << ", " << range.unstable.hi << "], chi in ["
                  << range.crisisExponent.lo << ", " << range.crisisExponent.hi << "]\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
