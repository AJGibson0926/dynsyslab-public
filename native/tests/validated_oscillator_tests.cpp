// Tests of the validated stroboscopic map and the Krawczyk certificates (ValidatedOscillator.hpp, CertifiedFlips.hpp).
#include <dynsyslab/core/CertifiedFlips.hpp>
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>
#include <dynsyslab/core/System.hpp>

#include <cmath>
#include <cstdio>
#include <iostream>
#include <stdexcept>

namespace {
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
}  // namespace

int main(int argc, char** argv) {
    try {
        using namespace dynsyslab;
        using numerics::Interval;
        const bool verbose = argc > 1;
        const double pi = std::acos(-1.0), T = 2 * pi;
        // Interval arithmetic encloses known values.
        const Interval s = numerics::sin(Interval(1.0, 2.0));
        require(s.hi == 1 && s.lo <= std::sin(1.0), "sin of [1, 2] contains its maximum 1");
        const Interval third = Interval(1) / Interval(3);
        require(third.lo < 1.0 / 3 && 1.0 / 3 < third.hi, "outward rounding of 1/3");

        // The driven pendulum: enclosure of P at a point against the DOP853 map, and of DP.
        core::SystemConfiguration c;
        c.identifier = "nonlinear_pendulum";
        c.parameters = {{"length_m", 1.0}, {"mass_kg", 1.0}, {"gravity_m_s2", 2.25}, {"damping_n_m_s", 0.75}};
        const double amplitude = 2.25 * 1.06;
        c.driver = {amplitude, 1 / T, 0.0};
        const auto system = core::createSystem(c);
        core::StroboscopicSettings settings;
        settings.angles = {0};
        std::vector<double> x{-pi / 2, 0.0};
        for (int i = 0; i < 2000; ++i) x = core::stroboscopicMap(*system, c.driver, settings, x);
        const auto orbit = core::forcedPeriodicOrbit(*system, c.driver, settings, x, 1);
        std::vector<double> dp;
        const auto image = core::stroboscopicMap(*system, c.driver, settings, orbit.points[0], &dp);

        core::DrivenSineOscillator osc;
        osc.beta = 0.75; osc.a = 2.25; osc.kappa = 1; osc.omega = 1; osc.amplitude = Interval(amplitude);
        core::LohnerSet thin;
        thin.center = {orbit.points[0][0], orbit.points[0][1]};
        thin.radius = {Interval(0), Interval(0)};
        const auto enclosed = core::enclosePeriod(osc, thin, false).image.hull();
        if (verbose) std::printf("P(x): [%.17g, %.17g] [%.17g, %.17g] vs %.17g %.17g\n", enclosed[0].lo, enclosed[0].hi,
                                 enclosed[1].lo, enclosed[1].hi, image[0], image[1]);
        require(enclosed[0].contains(image[0]) && enclosed[1].contains(image[1]), "enclosure contains the DOP853 map");
        require(enclosed[0].width() < 1e-10 && enclosed[1].width() < 1e-10, "thin enclosure is tight");
        const numerics::IVec2 box{Interval(orbit.points[0][0] - 1e-8, orbit.points[0][0] + 1e-8),
                                  Interval(orbit.points[0][1] - 1e-8, orbit.points[0][1] + 1e-8)};
        const auto d = core::enclosePeriod(osc, box).derivative;
        for (int i = 0; i < 4; ++i) {
            if (verbose) std::printf("DP[%d]: [%.17g, %.17g] vs %.17g\n", i, d[i].lo, d[i].hi, dp[i]);
            require(d[i].lo <= dp[i] + 1e-9 && dp[i] - 1e-9 <= d[i].hi && d[i].width() < 1e-4, "derivative enclosure");
        }
        // Krawczyk certificate of the attracting period-1 orbit.
        const auto cert = core::certifyOrbit(osc, {{orbit.points[0][0], orbit.points[0][1]}}, {0}, 1e-9);
        if (verbose) std::printf("Krawczyk certified %d, contraction %.3g\n", int(cert.certified), cert.contraction);
        require(cert.certified, "period-1 orbit certified");

        // The first flip, near gamma = 1.0663729 (FORCED_PERIODIC_ORBITS.md), certified inside a small amplitude interval.
        const double flip = 2.25 * 1.0663728624552, e = 1e-6;
        auto seed = [&](double a) {
            auto d = c.driver; d.amplitude = a;
            const auto o = core::forcedPeriodicOrbit(*system, d, settings, orbit.points[0], 1);
            return std::vector<std::array<double, 2>>{{o.points[0][0], o.points[0][1]}};
        };
        for (const double r : {1e-9, 1e-6, 3e-5, 1e-4, 1e-3}) {
            core::DrivenSineOscillator range = osc;
            range.amplitude = Interval(flip - e, flip + e);
            const auto rc = core::certifyOrbit(range, seed(flip), {0}, r);
            if (verbose) std::printf("range r=%g certified %d contraction %.3g\n", r, int(rc.certified), rc.contraction);
        }
        const auto fc = core::certifyFlip(osc, flip - e, flip + e, seed(flip - e), seed(flip), seed(flip + e), {0});
        if (verbose) std::printf("flip: range %d sign %d attracting %d chi(-1) [%.3g, %.3g] -> [%.3g, %.3g]\n", int(fc.orbitOverRange),
                                 int(fc.signChange), int(fc.attractingBelow), fc.chiMinusOneLow.lo, fc.chiMinusOneLow.hi,
                                 fc.chiMinusOneHigh.lo, fc.chiMinusOneHigh.hi);
        require(fc.proved(), "first flip of the driven pendulum proved");

        const Interval oneTurn = Interval(2) * dynsyslab::numerics::piInterval();
        require(!core::detail::proveMinimalPeriod({{Interval(0), Interval(0)}, {oneTurn, Interval(0)}}),
                "angle lifts separated by one turn can be the same period-1 point");
        require(core::detail::proveMinimalPeriod({{Interval(0), Interval(0)}, {oneTurn, Interval(1)}}),
                "distinct velocities separate cylinder points");


        {   // The attracting period-4 orbit at the third flip, by multiple shooting (seed from the numerical cascade).
            const double a4 = 2.434689864662004;
            auto d4 = c.driver; d4.amplitude = a4;
            const auto o4 = core::forcedPeriodicOrbit(*system, d4, settings, {-0.11107076312920418, 2.857056735765573}, 4);
            std::vector<std::array<double, 2>> pts;
            for (const auto& q : o4.points) pts.push_back({q[0], q[1]});
            core::DrivenSineOscillator thin4 = osc;
            thin4.amplitude = Interval(a4);
            const auto rc = core::certifyOrbit(thin4, pts, {0, 0, 0, 0}, 1e-8);
            if (verbose) std::printf("period 4 certified %d contraction %.3g\n", int(rc.certified), rc.contraction);
            require(rc.certified && rc.contraction < 0.1, "period-4 orbit certified");
            // Validated Newton refinement lets the boxes shrink to 1e-11 (unrefined seeds need 1e-8).
            const auto refined = core::refineOrbit(thin4, pts, {0, 0, 0, 0});
            require(core::certifyOrbit(thin4, refined, {0, 0, 0, 0}, 1e-11).certified, "refined period-4 orbit certified in 1e-11 boxes");
            // A proved branch of period-4 orbits, continued 2e-4 down in amplitude in linked pieces.
            const auto branch = core::certifyBranch(osc, a4, a4 - 2e-4, refined, {0, 0, 0, 0}, 1e-12, 400);
            if (verbose) std::printf("branch: reached %.12g in %zu pieces, radius <= %g\n", branch.amplitudeReached, branch.pieces, branch.largestRadius);
            require(branch.certified && branch.pieces > 1, "period-4 branch continued");
        }
        std::cout << "validated oscillator tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
