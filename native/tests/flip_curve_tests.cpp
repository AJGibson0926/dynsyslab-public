// Tests of the interval jets, the validated period-map jets and the flip-curve certificates (IntervalJet.hpp,
// OscillatorJets.hpp, CertifiedFlipCurves.hpp).
#include <dynsyslab/core/CertifiedFlipCurves.hpp>
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>
#include <dynsyslab/core/HillFlip.hpp>
#include <dynsyslab/core/System.hpp>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <stdexcept>

namespace {
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
using dynsyslab::numerics::Interval;
bool near(Interval x, double v, double tol) { return x.lo - tol <= v && v <= x.hi + tol; }
}  // namespace

int main(int argc, char** argv) {
    try {
        using namespace dynsyslab;
        const bool verbose = argc > 1;
        (void)argv;
        const double pi = std::acos(-1.0), T = 2 * pi;
        {   // Jets: f(x, y) = sin(x) y at (0.3, 2): f_xxy = -sin(0.3) (coefficient of x^2 y is f_xxy / 2).
            const auto& s = numerics::JetSpace::get(2, 3);
            require(s.size == 10, "10 monomials of degree <= 3 in 2 variables");
            numerics::Jet sn(s), cs(s);
            numerics::sinCos(numerics::Jet::variable(s, Interval(0.3), 0), sn, cs);
            const auto f = sn * numerics::Jet::variable(s, Interval(2.0), 1);
            require(near(core::thirdDerivative(f, 0, 0, 1), -std::sin(0.3), 1e-15), "jet third derivative");
            require(near(core::secondDerivative(f, 0, 0), -2 * std::sin(0.3), 1e-15), "jet second derivative");
            require(near(core::firstDerivative(f, 1), std::sin(0.3), 1e-15), "jet first derivative");
            // Composition: (u + u^2) o (2u) = 2u + 4u^2.
            const auto& one = numerics::JetSpace::get(1, 2);
            auto outer = numerics::Jet::variable(one, Interval(5), 0);
            outer[2] = Interval(1);
            auto inner = numerics::Jet::variable(one, Interval(7), 0);
            inner[1] = Interval(2);
            const auto c = numerics::compose({outer}, {inner})[0];
            require(near(c[0], 5, 0) && near(c[1], 2, 0) && near(c[2], 4, 0), "jet composition");
        }
        // The driven pendulum at Taylor's parameters, near its first flip.
        core::SystemConfiguration config;
        config.identifier = "nonlinear_pendulum";
        config.parameters = {{"length_m", 1.0}, {"mass_kg", 1.0}, {"gravity_m_s2", 2.25}, {"damping_n_m_s", 0.75}};
        const double flip = 2.25 * 1.0663728624552;
        config.driver = {flip, 1 / T, 0.0};
        const auto system = core::createSystem(config);
        core::StroboscopicSettings settings;
        settings.angles = {0};
        std::vector<double> x{-pi / 2, 0.0};
        auto settle = config.driver;
        settle.amplitude = 2.25 * 1.06;
        for (int i = 0; i < 2000; ++i) x = core::stroboscopicMap(*system, settle, settings, x);
        const auto orbit = core::forcedPeriodicOrbit(*system, config.driver, settings, x, 1);
        std::vector<double> dp;
        const auto image = core::stroboscopicMap(*system, config.driver, settings, orbit.points[0], &dp);

        core::OscillatorBox box;
        box.beta = Interval(0.75);
        box.amplitude = Interval(flip);
        box.a = 2.25;
        core::LohnerSet thin;
        thin.center = {orbit.points[0][0], orbit.points[0][1]};
        thin.radius = {Interval(0), Interval(0)};
        auto t0 = std::chrono::steady_clock::now();
        const auto J = core::enclosePeriodJet(box, thin, 4, 2);
        if (verbose) std::printf("jet (4 variables, degree 2) over one period: %.3f s\n",
                                 std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        const auto hull = J.image.hull();
        require(near(hull[0], image[0], 1e-10) && near(hull[1], image[1], 1e-10), "jet image contains the DOP853 map");
        for (int r = 0; r < 2; ++r)
            for (int c = 0; c < 2; ++c) {
                const Interval d = core::firstDerivative(J.map[std::size_t(r)], c);
                if (verbose) std::printf("DP[%d%d] [%.15g, %.15g] vs %.15g\n", r, c, d.lo, d.hi, dp[std::size_t(2 * r + c)]);
                require(near(d, dp[std::size_t(2 * r + c)], 1e-9) && d.width() < 1e-9, "jet derivative encloses DP");
            }
        // Second derivatives against central differences of DP (error O(h^2)), and dP/dA against differences in A.
        const double h = 1e-5;
        for (int c = 0; c < 2; ++c) {
            auto plus = thin, minus = thin;
            plus.center[std::size_t(c)] += h;
            minus.center[std::size_t(c)] -= h;
            const auto Jp = core::enclosePeriodJet(box, plus, 2, 1), Jm = core::enclosePeriodJet(box, minus, 2, 1);
            for (int r = 0; r < 2; ++r)
                for (int k = 0; k < 2; ++k) {
                    const double fd = (core::firstDerivative(Jp.map[std::size_t(r)], k).mid() - core::firstDerivative(Jm.map[std::size_t(r)], k).mid()) / (2 * h);
                    require(near(core::secondDerivative(J.map[std::size_t(r)], k, c), fd, 1e-6), "second derivative against differences");
                }
        }
        {
            auto up = box, down = box;
            up.amplitude = Interval(flip + h);
            down.amplitude = Interval(flip - h);
            const auto Ju = core::enclosePeriodJet(up, thin, 2, 1), Jd = core::enclosePeriodJet(down, thin, 2, 1);
            for (int r = 0; r < 2; ++r) {
                const double fd = (Ju.image.hull()[std::size_t(r)].mid() - Jd.image.hull()[std::size_t(r)].mid()) / (2 * h);
                require(near(core::firstDerivative(J.map[std::size_t(r)], 3), fd, 1e-7), "dP/dA against differences");
            }
        }

        // The flip point at beta = 0.75 by Newton on the augmented system, and a certified box of dampings around it.
        core::FlipCurveSettings fs;
        fs.segments = 4;   // four shooting segments per period
        core::FlipPoint guess{{{orbit.points[0][0], orbit.points[0][1]}}, flip, {0}};
        double residual = 0;
        const auto point = core::refineFlipPoint(fs, 0.75, core::subdivideFlipPoint(fs, 0.75, guess), 4, &residual);
        require(point.points.size() == 4, "four nodes per period");
        if (verbose) std::printf("flip point A = %.15g (gamma %.13g), residual %.3g\n", point.amplitude, point.amplitude / 2.25, residual);
        require(std::abs(point.amplitude - flip) < 1e-8 && residual < 1e-12, "flip point at Taylor's damping");
        const auto tangent = core::flipTangent(fs, 0.75, point);
        t0 = std::chrono::steady_clock::now();
        const auto cert = core::certifyFlipBox(fs, Interval(0.749, 0.751), point, tangent);
        if (verbose)
            std::printf("box [0.749, 0.751]: proved %d krawczyk %d contraction %.3g radius %.3g crossing %d c [%.6g, %.6g] "
                        "A* hull [%.15g, %.15g] slope %.6g (%.2f s, %zu inflations) %s\n",
                        int(cert.proved), int(cert.krawczyk), cert.contraction, cert.radius, cert.crossing, cert.normalForm.lo,
                        cert.normalForm.hi, cert.amplitudeHull.lo, cert.amplitudeHull.hi, cert.slope,
                        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(), cert.inflations,
                        cert.failure.c_str());
        require(cert.proved && cert.crossing == -1 && cert.nondegenerate && cert.normalForm.lo > 0, "first flip curve certified");
        require(cert.amplitudeHull.contains(point.amplitude), "the tube contains the flip at its centre");
        {   // The same flip from harmonic balance and Hill's method, proved in Fourier space on the same damping box.
            // Samples theta(2 pi k / 64) of the orbit at the flip, carried from the shooting point by the validated integrator.
            std::vector<double> samples(64);
            for (std::size_t k = 0; k < samples.size(); ++k) {
                core::OscillatorBox o = core::segmentBox(fs, Interval(0.75), Interval(point.amplitude), 0);
                o.stepsPerPeriod = samples.size();
                o.steps = k;
                double th = point.points[0][0];
                if (k > 0) th = core::enclosePeriodJet(o, core::LohnerSet::box({Interval(th), Interval(point.points[0][1])}), 2, 1).image.hull()[0].mid();
                if (k > 0) th -= T * std::round((th - samples[k - 1]) / T);
                samples[k] = th;
            }
            core::HillFlipSettings hs;
            hs.harmonics = 20;
            t0 = std::chrono::steady_clock::now();
            double hr = 0;
            const auto hp = core::refineHillFlip(hs, 0.75, core::hillFlipSeed(hs, 0.75, core::fourierFromSamples(samples, hs.harmonics), point.amplitude),
                                                 1, &hr);
            const auto state = core::hillFlipState(hp);
            if (verbose) std::printf("Hill flip point A = %.15g, residual %.3g, theta(0) = %.12g vs %.12g\n", hp.amplitude, hr,
                                     state[0], point.points[0][0]);
            require(std::abs(hp.amplitude - point.amplitude) < 1e-9 && std::abs(state[0] - point.points[0][0]) < 1e-8,
                    "harmonic balance agrees with the shooting flip point");
            const auto ht = core::hillFlipTangent(hs, 0.75, hp);
            const auto hc = core::certifyHillFlipBox(hs, Interval(0.7499, 0.7501), hp, ht);
            if (verbose) std::printf("Hill box [0.7499, 0.7501]: proved %d r %.3g Y0 %.3g Z0 %.3g Z %.3g A hull [%.15g, %.15g] (%.2f s) %s\n",
                                     int(hc.proved), hc.radius, hc.y0, hc.z0, hc.zTotal, hc.amplitudeHull.lo, hc.amplitudeHull.hi,
                                     std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(), hc.failure.c_str());
            require(hc.proved && hc.amplitudeHull.contains(point.amplitude), "first flip proved by harmonic balance and Hill's method");
            require(hc.state[0].contains(point.points[0][0]), "Fourier enclosure of theta(0) contains the shooting value");
        }
        std::cout << "flip curve tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
