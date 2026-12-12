// Tests of ensemble transport by the stroboscopic map, with and without additive noise (core/StroboscopicEnsemble.hpp).
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>
#include <dynsyslab/core/StroboscopicEnsemble.hpp>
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
        const double pi = std::acos(-1.0), T = 2 * pi, delta = 0.5;
        // Linear damped driven oscillator x'' + delta x' + x = u (Duffing with alpha = -1, beta = 0). P is affine,
        // P(x) = x* + M (x - x*), so the mean deviation obeys m(t) = M^t m(0) exactly.
        SystemConfiguration c;
        c.identifier = "duffing";
        c.parameters = {{"delta", delta}, {"alpha", -1.0}, {"beta", 0.0}};
        c.driver = {0.7, 1 / T, 0.4};
        const auto system = createSystem(c);
        const auto orbit = forcedPeriodicOrbit(*system, c.driver, StroboscopicSettings{}, {0.0, 0.0}, 1);
        const auto& x0 = orbit.points[0];
        const auto& M = orbit.monodromy;
        {
            std::vector<std::vector<double>> starts;
            std::vector<double> weights;
            for (int i = 0; i < 7; ++i)
                for (int j = 0; j < 5; ++j) {
                    const double a = 0.1 * (i - 3), b = 0.07 * (j - 2);
                    starts.push_back({x0[0] + a, x0[1] + b});
                    weights.push_back(1 + 2 * a + b);   // a linear density: nonzero mean deviation
                }
            EnsembleSettings s;
            s.stepsPerPeriod = 64;
            const std::vector<EnsembleObservable> g{{{1, 0}, {}}, {{0, 1}, {}}, {{}, {}}, {{}, {1.0, 0.0}}};
            const auto r = stroboscopicEnsemble({system.get()}, c.driver, s, starts, weights, x0, g, 3);
            double m0 = r.means[0][0], m1 = r.means[0][1];
            for (int t = 1; t <= 3; ++t) {
                const double a = M[0] * m0 + M[1] * m1, b = M[2] * m0 + M[3] * m1;
                m0 = a; m1 = b;
                require(std::abs(r.means[t][0] - m0) < 1e-10 && std::abs(r.means[t][1] - m1) < 1e-10, "linear means follow M^t");
                require(std::abs(r.means[t][2] - 1) < 1e-14, "the constant observable has mean 1");
            }
            double expected = 0;
            for (std::size_t i = 0; i < starts.size(); ++i) {
                const double a = starts[i][0] - x0[0];
                expected += weights[i] * ((a > 0) - (a < 0));
            }
            require(std::abs(r.means[0][3] - expected / r.totalWeight) < 1e-14, "sign observable at t = 0");
        }
        {   // Additive noise sigma dW on the velocity. The stationary covariance solves A S + S A^T + B B^T = 0 with
            // A = [[0, 1], [-1, -delta]]: Var x = Var v = sigma^2 / (2 delta), Cov(x, v) = 0 (Gardiner, Handbook of
            // Stochastic Methods, sec. 4.4.6). 4000 independent trajectories: sampling error about 2.2% per variance.
            const double sigma = 0.2;
            std::vector<std::vector<double>> starts(4000, x0);
            std::vector<double> weights(4000, 1.0);
            EnsembleSettings s;
            s.stepsPerPeriod = 64;
            s.noise = {0.0, sigma};
            s.seed = 7;
            const std::vector<EnsembleObservable> g{{{2, 0}, {}}, {{0, 2}, {}}, {{1, 1}, {}}, {{1, 0}, {}}};
            const auto worker2 = createSystem(c);
            const auto one = stroboscopicEnsemble({system.get()}, c.driver, s, starts, weights, x0, g, 12);
            const auto two = stroboscopicEnsemble({system.get(), worker2.get()}, c.driver, s, starts, weights, x0, g, 12);
            const double v = sigma * sigma / (2 * delta);
            for (int t = 8; t <= 12; ++t) {   // e^{-delta T t} < 1e-8: stationary
                require(std::abs(one.means[t][0] / v - 1) < 0.1 && std::abs(one.means[t][1] / v - 1) < 0.1, "stationary variances");
                require(std::abs(one.means[t][2]) < 0.1 * v, "stationary covariance vanishes");
                require(std::abs(one.means[t][3]) < 4 * std::sqrt(v / 4000), "noise leaves the mean of a linear system unchanged");
                for (int k = 0; k < 4; ++k)
                    require(std::abs(one.means[t][k] - two.means[t][k]) < 1e-12 * (1 + std::abs(one.means[t][k])),
                            "per-trajectory streams: the result does not depend on the thread count");
            }
        }
        {   // Rejections.
            bool threw = false;
            try { (void)stroboscopicEnsemble({system.get()}, c.driver, EnsembleSettings{}, {{0.0}}, {1.0}, x0, {}, 1); }
            catch (const std::invalid_argument&) { threw = true; }
            require(threw, "start dimension is checked");
        }
        std::cout << "stroboscopic ensemble tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "stroboscopic ensemble test failed: " << e.what() << "\n";
        return 1;
    }
}
