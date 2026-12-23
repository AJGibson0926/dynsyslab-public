// Tests of the Poincare return map and the autonomous flip cascade (core/PoincareReturnMap.hpp, core/PoincareCascade.hpp):
//   - the return map's Jacobian and return-time gradient against central differences, and Liouville's formula along a
//     cycle (sum of ln |det DP| = divergence integral; for Lorenz exactly -(sigma + 1 + beta) T);
//   - the Rossler cascade at a = b = 0.2 against the survey's flips (research survey-flows, Taylor-series driver
//     flowmerge.cpp): c_1 = 2.8324448341, c_2 = 3.8373586518, c_3 = 4.1242146657, c_4 = 4.1869969179;
//   - the return-time drift past the first Rossler flip, -(T_2/(2T_1) - 1)/sigma -> q/k = 0.147;
//   - the Lorenz cascade at sigma = 10, beta = 8/3 in decreasing rho (survey 99.9796667380, 99.6285455686).
#include <dynsyslab/core/PoincareCascade.hpp>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>

namespace {
using namespace dynsyslab::core;

void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }

AutonomousFamily family(const std::string& name, std::map<std::string, double> base, const std::string& parameter) {
    return [=](double mu) {
        SystemConfiguration c;
        c.identifier = name;
        c.parameters = base;
        c.parameters[parameter] = mu;
        return std::shared_ptr<const ODESystem>(createSystem(c));
    };
}

PoincareSection axis(std::size_t n, std::size_t k, double value, int direction) {
    PoincareSection s;
    s.normal.assign(n, 0.0);
    s.normal[k] = 1;
    s.offset = value;
    s.direction = direction;
    return s;
}

void derivatives() {
    const auto rossler = family("rossler", {{"a", 0.2}, {"b", 0.2}}, "c");
    PoincareSettings settings;
    settings.step = 0.02;
    PoincareSection tilted;   // a non-coordinate section through the attractor
    tilted.normal = {0.3, 1.0, 0.1};
    tilted.direction = -1;
    for (const auto& section : {axis(3, 1, 0, -1), tilted}) {
        const PoincareReturnMap map(rossler(3.0), section, settings);
        const std::vector<double> y{-4.2, 0.1};
        const auto r = map(y, true);
        double worstJ = 0, worstT = 0;
        for (std::size_t j = 0; j < 2; ++j) {
            const double h = 1e-6;
            auto a = y, b = y;
            a[j] += h;
            b[j] -= h;
            const auto ra = map(a, false), rb = map(b, false);
            for (std::size_t i = 0; i < 2; ++i)
                worstJ = std::max(worstJ, std::abs((ra.point[i] - rb.point[i]) / (2 * h) - r.jacobian[i * 2 + j]));
            worstT = std::max(worstT, std::abs((ra.time - rb.time) / (2 * h) - r.timeGradient[j]));
        }
        const double det = r.jacobian[0] * r.jacobian[3] - r.jacobian[1] * r.jacobian[2];
        std::printf("Rossler return (normal %g %g %g): T %.10f, |DP - FD| %.1e, |dT - FD| %.1e, ln det %.12f vs Liouville %.12f\n",
                    section.normal[0], section.normal[1], section.normal[2], r.time, worstJ, worstT, std::log(std::abs(det)), r.logDet);
        require(worstJ < 1e-6 && worstT < 1e-6, "return map derivatives");
        require(std::abs(std::log(std::abs(det)) - r.logDet) < 1e-9, "Liouville formula for one return");
        const auto t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < 20; ++i) (void)map(y, true);
        const auto t1 = std::chrono::steady_clock::now();
        for (int i = 0; i < 20; ++i) (void)map(y, false);
        const auto t2 = std::chrono::steady_clock::now();
        std::printf("  one return: %.2f ms with the variational equation, %.2f ms without\n",
                    std::chrono::duration<double, std::milli>(t1 - t0).count() / 20, std::chrono::duration<double, std::milli>(t2 - t1).count() / 20);
        const auto t3 = std::chrono::steady_clock::now();
        for (int i = 0; i < 5; ++i) (void)rossler(3.0 + 1e-3 * i);
        std::printf("  one system construction: %.2f ms\n",
                    std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t3).count() / 5);
        require(std::abs(map.section().normal[0] * r.state[0] + map.section().normal[1] * r.state[1] +
                         map.section().normal[2] * r.state[2] - section.offset) < 1e-13, "the return lies on the section");
    }
}

void rosslerCascade() {
    const auto rossler = family("rossler", {{"a", 0.2}, {"b", 0.2}}, "c");
    PoincareSettings settings;
    settings.step = 0.02;
    PoincareCascadeOptions o;
    o.parameterStart = 2.5;
    o.parameterEnd = 4.3;
    o.initialStep = 0.05;
    o.levels = 4;
    const auto section = axis(3, 1, 0, -1);
    const auto report = poincareCascade(rossler, section, settings, {1, 1, 0}, o);
    const double expected[] = {2.8324448341, 3.8373586518, 4.1242146657, 4.1869969179};
    require(report.basePeriod == 1, "Rossler base period 1");
    require(report.flips.size() == 4, "four Rossler flips: " + report.stopReason);
    for (std::size_t k = 0; k < report.flips.size(); ++k) {
        const auto& f = report.flips[k];
        std::printf("Rossler flip %zu: period %zu, c = %.12f (survey %.10f), log_det %.10f, divergence %.10f, T %.8f\n", k + 1,
                    f.period, f.parameter, expected[k], f.orbit.logDet, f.orbit.divergence, f.orbit.flowPeriod);
        // The survey's flips come from extrapolating d^2 to zero (fit spread 2e-7); the Taylor-series driver drift.cpp
        // solved c_1 = 2.8324450278629 by Newton on the cycle, the same method as here.
        require(std::abs(f.parameter - expected[k]) < 1e-6, "Rossler flip against the survey");
        if (k == 0) require(std::abs(f.parameter - 2.8324450278629) < 1e-9, "Rossler c_1 against the Taylor-series driver");
        require(std::abs(f.orbit.logDet - f.orbit.divergence) < 1e-8 * (1 + std::abs(f.orbit.divergence)), "Liouville along the cycle");
    }
    const auto& F = report.flips;
    const double d1 = (F[1].parameter - F[0].parameter) / (F[2].parameter - F[1].parameter);
    const double d2 = (F[2].parameter - F[1].parameter) / (F[3].parameter - F[2].parameter);
    std::printf("Rossler delta_1 %.4f (survey 3.5032), delta_2 %.4f (survey 4.5691)\n", d1, d2);
    require(std::abs(d1 - 3.5032) < 1e-3 && std::abs(d2 - 4.5691) < 1e-3, "Rossler ratios");

    const auto drift = returnTimeDrift(rossler, section, settings, F[0], 1, {0.01, 0.005, 0.0025}, o);
    for (const auto& r : drift.rows)
        std::printf("  drift: c - c1 %.4f, T1 %.10f, Lambda %.8f, sigma %.6e, T2/2T1-1 %.6e, ratio %.6f\n", r.offset, r.parentPeriod,
                    r.multiplier, r.sigma, r.drift, r.ratio);
    std::printf("Rossler return-time drift: q/k -> %.5f (Taylor driver 0.1472 at c - c1 = 0.00125)\n", drift.limit);
    require(std::abs(drift.limit - 0.1474) < 2e-3, "Rossler return-time drift");
}

void lorenzCascade() {
    const auto lorenz = family("lorenz", {{"sigma", 10.0}, {"beta", 8.0 / 3}}, "rho");
    PoincareSettings settings;
    settings.step = 0.004;
    PoincareCascadeOptions o;
    o.parameterStart = 100.0;
    o.parameterEnd = 99.55;
    o.initialStep = 0.01;
    o.levels = 2;
    const auto report = poincareCascade(lorenz, axis(3, 2, 98.5, -1), settings, {1, 1, 1}, o);
    require(report.flips.size() == 2, "two Lorenz flips: " + report.stopReason);
    const double expected[] = {99.9796667380, 99.6285455686};
    for (std::size_t k = 0; k < 2; ++k) {
        const auto& f = report.flips[k];
        const double liouville = -(10 + 1 + 8.0 / 3) * f.orbit.flowPeriod;
        std::printf("Lorenz flip %zu: period %zu returns, rho = %.10f (survey %.10f), log_det %.10f, -(s+1+b)T %.10f\n", k + 1,
                    f.period, f.parameter, expected[k], f.orbit.logDet, liouville);
        // The survey's extrapolation of d^2 had a fit spread of 1e-5 at k = 1 and 1.5e-7 at k = 2. Halving the step here
        // moves the flips by under 1e-10 (99.9796511055, 99.6285454218).
        require(std::abs(f.parameter - expected[k]) < (k == 0 ? 2e-5 : 3e-7), "Lorenz flip against the survey");
        require(std::abs(f.orbit.logDet - liouville) < 1e-8 * std::abs(liouville), "Lorenz: constant divergence");
    }
}

}  // namespace

int main() {
    try {
        derivatives();
        rosslerCascade();
        lorenzCascade();
        std::cout << "poincare cascade tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "FAILED: " << e.what() << "\n";
        return 1;
    }
}
