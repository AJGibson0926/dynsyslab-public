#include <dynsyslab/core/SINDy.hpp>
#include <dynsyslab/core/System.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <optional>
#include <stdexcept>

int main() {
    try {
        constexpr std::size_t samples = 101; const double dt = 0.01;
        std::vector<double> states, velocities, time;
        for (std::size_t index = 0; index < samples; ++index) {
            const double t = index * dt, x = std::exp(-t);
            time.push_back(t); states.push_back(x); velocities.push_back(-x);
        }
        dynsyslab::core::KoopmanSINDyOptions options;
        options.polynomialDegree = 2; options.threshold = 1e-8; options.maximumIterations = 2;
        options.normalizeStates = false;
        const auto result = dynsyslab::core::fitKoopmanEigenfunctions(
            states, samples, 1, time, {{-1.0, 0.0}}, velocities, options);
        if (result.functions.dictionary().size() != 3 || result.functions.coefficients().size() != 3)
            throw std::runtime_error("polynomial feature shape");
        const double point[]{0.5};
        const auto value = result.functions.evaluate(0, point);
        const auto gradient = result.functions.gradient(0, point);
        if (!std::isfinite(value.real()) || gradient.size() != 1 || result.spectrum.residual(0)->value > 1e-8)
            throw std::runtime_error("polynomial eigenfunction fit");
        // A slow eigenfunction with noisy rates is not the constant, whose ratio ||(G - lambda T) c|| / ||T c|| is
        // only |lambda| (psi = x, lambda = -0.05; the noise exceeds |lambda| |x|).
        {
            constexpr std::size_t n = 1001;
            std::vector<double> clock, x, rate;
            unsigned long long state = 12345;
            const auto noise = [&] { state = state * 6364136223846793005ULL + 1442695040888963407ULL;
                                     return double(state >> 33) / double(1ULL << 31) - 0.5; };
            for (std::size_t k = 0; k < n; ++k) {
                clock.push_back(0.01 * double(k)); x.push_back(std::exp(-0.05 * clock.back()));
                rate.push_back(-0.05 * x.back() + 0.2 * noise());
            }
            dynsyslab::core::KoopmanSINDyOptions slow;
            slow.polynomialDegree = 3;
            const auto fit = dynsyslab::core::fitKoopmanEigenfunctions(x, n, 1, clock, {{-0.05, 0.0}}, rate, slow);
            const auto psi = [&](double q) { return fit.functions.evaluate(0, &q); };
            const auto start = psi(x.front());
            double error = 0, size = 0;
            for (std::size_t k = 0; k < n; ++k) {
                error += std::norm(psi(x[k]) - start * x[k]); size += std::norm(start * x[k]);
            }
            if (!(std::sqrt(error / size) < 0.1)) throw std::runtime_error("slow eigenfunction with noisy rates: " + std::to_string(std::sqrt(error / size)));
            // Its own eigenvalue 0 still gives the constant.
            const auto flat = dynsyslab::core::fitKoopmanEigenfunctions(x, n, 1, clock, {{0.0, 0.0}}, std::vector<double>(), slow);
            const double a = 0.9, b = 0.7;
            if (std::abs(flat.functions.evaluate(0, &a) / flat.functions.evaluate(0, &b) - 1.0) > 1e-6)
                throw std::runtime_error("the constant at eigenvalue 0");
        }
        std::vector<double> dynamicalStates, dynamicalVelocities;
        for (std::size_t index=0;index<samples;++index) {
            const double x=states[index];
            dynamicalStates.insert(dynamicalStates.end(),{x,0.25*x});
            dynamicalVelocities.insert(dynamicalVelocities.end(),{-x,-0.25*x});
        }
        dynsyslab::core::SystemConfiguration configuration;
        configuration.identifier="duffing"; configuration.preset="double_well_reference";
        const auto system=dynsyslab::core::createSystem(configuration);
        const auto coordinate=system->observableCatalog().at("position");
        const auto mapped=dynsyslab::core::fitKoopmanEigenfunctionsInCoordinates(
            dynamicalStates,samples,2,time,{{-1.0,0.0}},coordinate,
            dynamicalVelocities,options);
        if (mapped.functions.coordinates().dimension!=1
            || mapped.functions.coordinates().physicalStateDimension!=std::optional<std::size_t>(2)
            || mapped.functions.coordinates().names!=std::vector<std::string>{"position"}
            || mapped.spectrum.residual(0)->value>1e-8)
            throw std::runtime_error("observable-coordinate SINDy fit");

        // A damped linear oscillator xdot = A x, A = [[-s, w], [-w, -s]]: eigenvalues -s ± i w with
        // eigenfunctions x1 ∓ i x2 (phi = x1 - i x2 has lambda = -s + i w).
        const double s = 0.1, w = 2.0; constexpr std::size_t n = 1001;
        std::vector<double> oscillator, rates, clock;
        for (std::size_t k = 0; k < n; ++k) {
            const double t = 0.01 * k, decay = std::exp(-s * t);
            const double x1 = decay * std::cos(w * t), x2 = -decay * std::sin(w * t);
            clock.push_back(t); oscillator.insert(oscillator.end(), {x1, x2});
            rates.insert(rates.end(), {-s * x1 + w * x2, -w * x1 - s * x2});
        }
        const auto state = system->observableCatalog().at("state");
        dynsyslab::core::KoopmanSINDyOptions linear; linear.polynomialDegree = 2; linear.threshold = 1e-8;
        // 1. Eigenvalues from data alone (Kaiser, Kutz & Brunton 2021, Algorithm 1).
        const auto found = dynsyslab::core::estimateKoopmanEigenvaluesInCoordinates(
            oscillator, n, 2, clock, state, rates, linear);
        const auto near = [&](std::complex<double> target) {
            return std::any_of(found.eigenvalues.begin(), found.eigenvalues.end(),
                               [&](auto value) { return std::abs(value - target) < 1e-6; });
        };
        if (!near({-s, w}) || !near({-s, -w}) || near({0.0, 0.0}))
            throw std::runtime_error("eigenvalues from data: -s ± i w found, trivial zero dropped");
        // 2. An anchored fit reproduces reference values, including their scale and phase.
        const std::complex<double> factor = std::polar(3.0, 0.7);
        std::vector<double> anchorStates; std::vector<std::complex<double>> anchorValues;
        for (std::size_t k = 0; k < n; k += 10) {
            anchorStates.insert(anchorStates.end(), {oscillator[2 * k], oscillator[2 * k + 1]});
            anchorValues.push_back(factor * std::complex<double>(oscillator[2 * k], -oscillator[2 * k + 1]));
        }
        linear.anchorStates = &anchorStates; linear.anchorValues = &anchorValues;
        const auto anchored = dynsyslab::core::fitKoopmanEigenfunctionsInCoordinates(
            oscillator, n, 2, clock, {{-s, w}}, state, rates, linear);
        const double probe[]{0.3, -0.2};
        const auto expected = factor * std::complex<double>(0.3, 0.2);
        if (std::abs(anchored.functions.evaluate(0, probe) - expected) > 1e-6
            || anchored.spectrum.residual(0)->value > 1e-6)
            throw std::runtime_error("anchored SINDy fit does not reproduce the reference eigenfunction");
        {   // The residual is minimized relative to the function: on x' = -x with differenced rates and the
            // default threshold, psi = x is kept and x^2, x^3, x^4 are dropped (scaling the generator's
            // columns by their own norms kept those three and dropped x: relative residual 0.235).
            std::vector<double> line, t;
            for (std::size_t k = 0; k <= 300; ++k) { t.push_back(0.01 * k); line.push_back(std::exp(-0.01 * k)); }
            dynsyslab::core::KoopmanSINDyOptions plain;
            plain.normalizeStates = false;
            const auto fit = dynsyslab::core::fitKoopmanEigenfunctions(line, line.size(), 1, t, {{-1.0, 0.0}}, {}, plain);
            const auto coefficients = fit.functions.coefficients();  // 1, x, x^2, x^3, x^4
            if (std::abs(coefficients[1]) < 0.999 || fit.spectrum.residual(0)->value > 1e-4
                || fit.spectrum.residual(0)->definition != "generator-relative")
                throw std::runtime_error("SINDy keeps the term that satisfies the generator equation");
            // A library without the constant vanishes at its center: about x = 0 it holds psi = x exactly.
            dynsyslab::core::KoopmanSINDyOptions about;
            about.includeConstant = false;
            about.center = {0.0};
            std::vector<double> exact;
            for (const double x : line) exact.push_back(-x);
            const auto centered = dynsyslab::core::fitKoopmanEigenfunctions(line, line.size(), 1, t, {{-1.0, 0.0}}, exact, about);
            if (centered.spectrum.residual(0)->value > 1e-10) throw std::runtime_error("SINDy center");
        }
        {   // Collinear rows (one orbit of a straight line in the plane) have a solution, not a singular system.
            std::vector<double> plane, planeRates, t;
            for (std::size_t k = 0; k < 200; ++k) {
                const double x = std::exp(-0.02 * k);
                t.push_back(0.02 * k); plane.insert(plane.end(), {x, 2 * x}); planeRates.insert(planeRates.end(), {-x, -2 * x});
            }
            dynsyslab::core::KoopmanSINDyOptions collinear;
            collinear.polynomialDegree = 2; collinear.normalizeStates = false;
            const auto found = dynsyslab::core::estimateKoopmanEigenvaluesInCoordinates(
                plane, 200, 2, t, state, planeRates, collinear);
            if (!std::any_of(found.eigenvalues.begin(), found.eigenvalues.end(),
                             [](auto value) { return std::abs(value + 1.0) < 1e-6; }))
                throw std::runtime_error("eigenvalues from collinear data");
        }
        std::cout << "dynsyslab_sindy_tests: PASS\n"; return 0;
    } catch (const std::exception& error) {
        std::cerr << "dynsyslab_sindy_tests: FAIL: " << error.what() << '\n'; return 1;
    }
}
