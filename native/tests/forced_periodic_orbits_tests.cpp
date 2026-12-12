// Tests of the stroboscopic map, forced periodic orbits and flip cascades (core/ForcedPeriodicOrbits.hpp).
#include <dynsyslab/core/ForcedOrbitShooting.hpp>
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>
#include <dynsyslab/core/System.hpp>

#include <cmath>
#include <complex>
#include <iostream>
#include <stdexcept>

namespace {
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
}  // namespace

int main() {
    try {
        using namespace dynsyslab::core;
        const double pi = std::acos(-1.0), T = 2 * pi;
        {   // Linear damped oscillator x'' + delta x' + x = u (Duffing with alpha = -1, beta = 0): the multipliers of P are
            // the eigenvalues of exp(A T), e^{(-delta/2 +- i w) T} with w = sqrt(1 - delta^2/4).
            SystemConfiguration c;
            c.identifier = "duffing";
            c.parameters = {{"delta", 0.3}, {"alpha", -1.0}, {"beta", 0.0}};
            c.driver = {0.7, 1 / T, 0.4};
            const auto system = createSystem(c);
            StroboscopicSettings s;
            const auto orbit = forcedPeriodicOrbit(*system, c.driver, s, {0.0, 0.0}, 1);
            require(orbit.residual < 1e-11 && orbit.iterations <= 3, "linear forced orbit: one Newton step solves an affine map");
            const double w = std::sqrt(1 - 0.3 * 0.3 / 4);
            const std::complex<double> expected = std::exp(std::complex<double>(-0.15, w) * T);
            bool matched = false;
            for (const auto& m : orbit.multipliers) matched = matched || std::abs(m - expected) < 1e-12 || std::abs(m - std::conj(expected)) < 1e-12;
            require(matched, "linear multipliers equal exp(A T)");
            const auto image = stroboscopicMap(*system, c.driver, s, orbit.points[0]);
            require(std::abs(image[0] - orbit.points[0][0]) < 1e-11 && std::abs(image[1] - orbit.points[0][1]) < 1e-11, "fixed point of P");
        }
        {
            // State-dependent acoustic input. The configured physical input differs from the
            // prescribed model input of the map, so its derivative must not appear twice.
            SystemConfiguration c;
            c.identifier = "rpe";
            c.driver = {20000.0, 120000.0, 0.3};
            const auto system = createSystem(c);
            const SinusoidalDriver prescribed{0.035, 0.8, 0.2};
            const StroboscopicSettings settings;
            const std::vector<double> state{1.05, 0.03};
            std::vector<double> jacobian;
            (void)stroboscopicMap(*system, prescribed, settings, state, &jacobian);
            constexpr double step = 2e-6;
            for (std::size_t j = 0; j < state.size(); ++j) {
                auto plus = state, minus = state;
                plus[j] += step;
                minus[j] -= step;
                const auto up = stroboscopicMap(*system, prescribed, settings, plus);
                const auto down = stroboscopicMap(*system, prescribed, settings, minus);
                for (std::size_t i = 0; i < state.size(); ++i)
                    require(std::abs(jacobian[i * state.size() + j] - (up[i] - down[i]) / (2 * step)) < 2e-6,
                            "forced stroboscopic Jacobian matches the explicitly driven map");
            }
        }
        {   // Damped driven pendulum theta'' + 0.75 theta' + 2.25 sin theta = 2.25 gamma cos t: the first two flips, near
            // gamma = 1.0663 and 1.0793 (Taylor, Classical Mechanics, 2005, sec. 12.5), and det DP^p = e^{-0.75 T p}.
            SystemConfiguration c;
            c.identifier = "nonlinear_pendulum";
            c.parameters = {{"length_m", 1.0}, {"mass_kg", 1.0}, {"gravity_m_s2", 2.25}, {"damping_n_m_s", 0.75}};
            c.driver = {2.385, 1 / T, 0.0};
            const auto system = createSystem(c);
            StroboscopicSettings s;
            s.angles = {0};
            FlipCascadeOptions o;
            o.amplitudeStart = 2.385;
            o.amplitudeEnd = 2.43675;
            o.initialStep = 0.001;
            o.levels = 2;
            const auto flips = flipCascade(*system, c.driver, s, {-pi / 2, 0.0}, o);
            require(flips.size() == 2 && flips[0].period == 1 && flips[1].period == 2, "two flips, periods 1 and 2");
            require(std::abs(flips[0].amplitude / 2.25 - 1.066372862) < 1e-8, "first flip of the driven pendulum");
            require(std::abs(flips[1].amplitude / 2.25 - 1.079313906) < 1e-8, "second flip of the driven pendulum");
            for (const auto& f : flips) {
                std::complex<double> det = 1;
                for (const auto& m : f.orbit.multipliers) det *= m;
                require(std::abs(det.real() / std::exp(-0.75 * T * double(f.period)) - 1) < 1e-9, "monodromy determinant");
                double nearest = 10;
                for (const auto& m : f.orbit.multipliers) nearest = std::min(nearest, std::abs(m + 1.0));
                require(nearest < 1e-8, "a multiplier at -1");
            }
            // Basin fields (forcedCycleField). Below the first flip the slow multiplier is negative and psi(P x) = mu psi(x),
            // so sgn psi alternates; above it the period-2 index advances by one under P.
            auto below = c.driver;
            below.amplitude = 2.25 * 1.062;
            const auto o1 = forcedPeriodicOrbit(*system, below, s, flips[0].orbit.points[0], 1);
            const std::vector<double> x{o1.points[0][0] + 0.05, o1.points[0][1] + 0.05};
            const auto px = stroboscopicMap(*system, below, s, x);
            const auto f1 = forcedCycleField(*system, below, s, o1, {x, px}, 4000, 1e-5);
            require(f1.slow < 0 && f1.slow > -1 && f1.index[0] == 0 && f1.index[1] == 0, "period-1 basin field");
            require(std::abs(f1.principal[1] / (f1.slow * f1.principal[0]) - 1) < 1e-3, "psi(P x) = mu psi(x)");
            auto above = c.driver;
            above.amplitude = 2.25 * 1.072;
            const auto o2 = forcedPeriodicOrbit(*system, above, s, flips[1].orbit.points[0], 2);
            // (A start near the old fixed point can fall to a coexisting attractor here, so start next to the cycle.)
            const std::vector<double> x2{o2.points[0][0] + 0.01, o2.points[0][1] - 0.01};
            const auto f2 = forcedCycleField(*system, above, s, o2, {x2, stroboscopicMap(*system, above, s, x2)}, 4000, 1e-5);
            require(f2.index[0] >= 0 && f2.index[1] == (f2.index[0] + 1) % 2, "period-2 index advances under P");
            // Multiple shooting (ForcedOrbitShooting.hpp) agrees with single shooting on the attracting period-2 orbit.
            const auto m2 = forcedOrbitShooting(*system, above, s, {o2.points[0], o2.points[1]}, 2);
            require(m2.residual < 1e-11 && orbitStability(m2).type == "sink", "multiple shooting: period-2 sink");
            require(std::abs(std::remainder(m2.points[0][0] - o2.points[0][0], 2 * pi)) < 1e-9 &&
                        std::abs(m2.points[0][1] - o2.points[0][1]) < 1e-9, "multiple shooting matches single shooting");
            // The period-1 orbit past the first flip is a saddle: continue it from the sink below, then search for it.
            const auto saddle = continueForcedOrbit(*system, c.driver, s, o1, below.amplitude, above.amplitude, 0.004);
            require(saddle.complete, "continuation of the period-1 orbit through its flip");
            const auto st = orbitStability(saddle.orbit);
            require(st.type == "saddle" && st.unstable == 1, "period-1 orbit is a saddle past the flip");
            const double au = saddle.orbit.multipliers[0].real(), as = saddle.orbit.multipliers[1].real();
            require(au < -1 && std::abs(au * as / std::exp(-0.75 * T) - 1) < 1e-9, "flip saddle: a_u < -1, a_u a_s = det");
            require(std::abs(st.crisisExponent - (0.5 + std::log(-au) / std::abs(std::log(std::abs(as))))) < 1e-14 &&
                        st.crisisExponent > 0.5 && st.crisisExponent < 1, "GORY crisis exponent of the saddle");
            const auto fixed = stroboscopicMap(*system, above, s, saddle.orbit.points[0]);
            require(std::abs(std::remainder(fixed[0] - saddle.orbit.points[0][0], 2 * pi)) < 1e-10, "saddle is fixed by P");
            const auto found = findForcedOrbits(*system, above, s, {saddle.orbit.points[0], {saddle.orbit.points[0][0] + 0.02, saddle.orbit.points[0][1]}}, 1);
            require(found.size() == 1 && orbitStability(found[0]).type == "saddle", "search finds the saddle once");
            // A cascade started on the period-2 orbit: its flip is the second flip of the pendulum.
            FlipCascadeOptions o2c = o;
            o2c.amplitudeStart = above.amplitude;
            o2c.startPeriod = 2;
            o2c.levels = 1;
            o2c.multipleShooting = true;
            o2c.settlePeriods = 0;
            const auto r2 = flipCascadeReport(*system, c.driver, s, o2.points[0], o2c);
            require(r2.flips.size() == 1 && r2.flips[0].period == 2 && r2.stopReason == "levels reached", "cascade from period 2");
            require(std::abs(r2.flips[0].amplitude / 2.25 - 1.079313906) < 1e-8, "flip of the period-2 orbit");
            // Downward: the drive -A cos t is the drive A cos t shifted by half a period, so the flips sit at -A_k.
            FlipCascadeOptions down = o;
            down.amplitudeStart = -2.385;
            down.amplitudeEnd = -2.43675;
            down.levels = 1;
            const auto rd = flipCascadeReport(*system, c.driver, s, {pi / 2, 0.0}, down);
            require(rd.flips.size() == 1 && std::abs(rd.flips[0].amplitude / 2.25 + 1.066372862) < 1e-8, "downward cascade");
            // Levels already found are kept when the search stops early.
            FlipCascadeOptions part = o;
            part.levels = 3;
            part.amplitudeEnd = 2.25 * 1.081;
            const auto rp = flipCascadeReport(*system, c.driver, s, {-pi / 2, 0.0}, part);
            require(rp.flips.size() == 2 && rp.stopReason == "amplitude range ended before the next flip" && rp.stoppedPeriod == 4,
                    "levels kept, with the reason");
        }
        std::cout << "forced periodic orbit tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
