// Tests of the Krawczyk enclosure of a saddle cycle and of its multipliers (core/CertifiedSaddle.hpp): the period-1 saddle of
// the driven pendulum theta'' + 0.75 theta' + 2.25 sin theta = 2.25 gamma cos t at its first band merge, gamma = 1.0859472.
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
        std::cout << "certified saddle tests passed: a_u in [" << range.unstable.lo << ", " << range.unstable.hi << "], chi in ["
                  << range.crisisExponent.lo << ", " << range.crisisExponent.hi << "]\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
