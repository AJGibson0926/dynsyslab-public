// Tests of the phase-grid sections and the periodic orbits of the torus view (core/TorusSections.hpp).
#include <dynsyslab/core/TorusSections.hpp>

#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
}  // namespace

int main() {
    try {
        using namespace dynsyslab::core;
        const double pi = std::acos(-1.0), T = 2 * pi;
        {   // Linear damped oscillator: the section at phase phi is the fixed point of P for the driver shifted by 2 pi phi.
            SystemConfiguration c;
            c.identifier = "duffing";
            c.parameters = {{"delta", 0.3}, {"alpha", -1.0}, {"beta", 0.0}};
            c.driver = {0.7, 1 / T, 0.4};
            const auto system = createSystem(c);
            StroboscopicSettings s;
            const auto grid = recordSectionGrid(*system, c.driver, s, {0.0, 0.0}, 400, 3, 128, T);
            require(grid.valid() && grid.periods() == 3, "grid has three periods");
            for (const double phi : {0.0, 0.3173, 0.5, 0.9921}) {
                auto shifted = c.driver;
                shifted.phaseRadians += T * phi;
                const auto fixed = forcedPeriodicOrbit(*system, shifted, s, {0.0, 0.0}, 1).points[0];
                for (const auto& point : grid.section(phi))
                    require(std::abs(point[0] - fixed[0]) < 2e-5 && std::abs(point[1] - fixed[1]) < 2e-5,
                            "section equals the shifted-phase fixed point");
            }
        }
        // The driven pendulum of Taylor's parameters; its first flip is at gamma_1 = 1.0663728624552 (a = 2.25).
        SystemConfiguration c;
        c.identifier = "nonlinear_pendulum";
        c.parameters = {{"length_m", 1.0}, {"mass_kg", 1.0}, {"gravity_m_s2", 2.25}, {"damping_n_m_s", 0.75}};
        StroboscopicSettings s;
        s.angles = {0};
        SectionOrbitOptions options;
        options.settlePeriods = 300;
        const auto find = [&](double gamma) {
            c.driver = {2.25 * gamma, 1 / T, 0.0};
            const auto t0 = std::chrono::steady_clock::now();
            auto result = std::make_pair(createSystem(c), sectionOrbits(*createSystem(c), c.driver, s, {{-pi / 2, 0.0}}, options));
            std::cout << "gamma " << gamma << ": " << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << " s\n";
            for (const auto& o : result.second) {
                std::cout << "  x0 " << o.orbit.points[0][0] << ' ' << o.orbit.points[0][1] << " res " << o.orbit.residual;
                std::cout << "  period " << o.orbit.period << ' ' << o.stability << (o.attractor ? " attractor" : "") << " critical=" << o.critical
                          << " unstable=" << o.instability << " multipliers";
                for (const auto& m : o.orbit.multipliers) std::cout << " (" << m.real() << ',' << m.imag() << ')';
                std::cout << '\n';
            }
            return result;
        };
        {   // Just below the flip: a period-1 sink with a multiplier near -1.
            const auto [system, orbits] = find(1.0660);
            require(!orbits.empty() && orbits.front().attractor && orbits.front().orbit.period == 1, "period-1 attractor below the flip");
            require(orbits.front().stability == "sink" && orbits.front().critical == "flip", "a sink whose multiplier is near -1 is labelled flip");
            require(orbits.front().instability.empty(), "a sink is not unstable");
        }
        {   // Above the flip: a period-2 sink and the period-1 saddle it was born from, unstable through -1.
            const auto [system, orbits] = find(1.0750);
            require(orbits.size() >= 2 && orbits.front().attractor && orbits.front().orbit.period == 2, "period-2 attractor above the flip");
            require(orbits.front().stability == "sink", "period-2 orbit is a sink");
            const SectionOrbit* saddle = nullptr;
            for (const auto& o : orbits)   // the weakest period-1 saddle: the one the flip created from the old sink
                if (o.orbit.period == 1 && !o.attractor && (!saddle || std::abs(o.orbit.multipliers[0]) < std::abs(saddle->orbit.multipliers[0]))) saddle = &o;
            require(saddle && saddle->stability == "saddle" && saddle->instability == "flip", "period-1 saddle unstable through -1");
            require(saddle->orbit.multipliers[0].real() < -1 || saddle->orbit.multipliers[1].real() < -1, "multiplier below -1");
            require(orbits.size() >= 4, "mirror-image orbits (theta, omega, t) -> (-theta, -omega, t + T/2) are found too");
            // The orbit's loop closes: after one period the point returns, and the section at any phase has one point.
            require(saddle->loop.section(0.37).size() == 1, "period-1 section has one point");
            // The two points of the period-2 orbit are one flow apart: section(phase) of the 2-period loop has two points.
            const auto section = orbits.front().loop.section(0.62);
            require(section.size() == 2, "period-2 section has two points");
            // Transported eigen-direction: after one period the direction is multiplied by its multiplier.
            require(!saddle->directions.empty(), "saddle has a real eigen-direction");
            for (const auto& d : saddle->directions) {
                const auto first = d.field.stateAt(0.0), last = d.field.stateAt(1.0);
                for (std::size_t i = 0; i < 2; ++i) require(std::abs(last[i] - d.multiplier * first[i]) < 1e-5 * (1 + std::abs(d.multiplier)), "M v = mu v");
            }
        }
        {   // Just past the symmetry-breaking fork (gamma about 1.0043) the period-1 orbit attracts so slowly that hundreds of
            // periods leave a cloud of transients, whose points recur at every period: it is one orbit, of period 1.
            c.driver = {2.25 * 1.0046, 1 / T, 0.0};
            const auto system = createSystem(c);
            const auto settled = settleAttractor(*system, c.driver, s, {-pi / 2, 0.0}, 640);
            require(settled.orbit && settled.orbit->period == 1, "a slowly attracting orbit is found at its minimal period");
            const auto image = stroboscopicMap(*system, c.driver, s, settled.state);
            require(std::hypot(std::remainder(image[0] - settled.state[0], T), image[1] - settled.state[1]) < 1e-8, "and it is the orbit itself");
            auto once = options;
            once.search = false;
            const auto orbits = sectionOrbits(*system, c.driver, s, {{-pi / 2, 0.0}, {-1.5, 0.1}, {pi / 2, 0.0}}, once);
            std::size_t sinks = 0;
            for (const auto& o : orbits) { require(o.orbit.period == 1, "no orbit is reported at a multiple of its period"); ++sinks; }
            require(sinks >= 1 && sinks <= 2, "one orbit per attractor: at most the two mirror images");
            const auto grid = recordOrbitGrid(*system, c.driver, s, *settled.orbit, 24, 128, T);
            require(grid.valid() && grid.periods() == 24, "a periodic orbit's grid repeats one turn");
            const auto direct = recordSectionGrid(*system, c.driver, s, settled.state, 0, 2, 128, T);
            for (std::size_t i = 0; i < direct.states.size(); ++i)
                require(std::abs(direct.states[i] - grid.states[i]) < 1e-7, "the repeated turn is the flow");
        }
        {   // At the fork itself (gamma 1.0043194774) the equation is flat along the critical direction: Newton's method stops at
            // points up to 1e-4 apart, which are one orbit. These four starts are archived sweep orbits of that column.
            c.driver = {2.25 * 1.0043194774, 1 / T, 0.0};
            const auto system = createSystem(c);
            auto once = options;
            once.search = false;
            const auto t0 = std::chrono::steady_clock::now();
            const auto orbits = sectionOrbits(*system, c.driver, s, {{-1.07193098, 2.84585808}, {-1.07185516, 2.84589215},
                                              {-1.07194395, 2.84585226}, {-1.07192172, 2.84586225}, {-1.06952486, 2.84693719}}, once);
            std::cout << "at the fork: " << orbits.size() << " orbit(s), " << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << " s\n";
            require(orbits.size() == 1 && orbits.front().orbit.period == 1, "solutions that cannot be told apart are one orbit");
        }
        std::cout << "torus sections tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
