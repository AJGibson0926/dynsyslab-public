// core/MovingRiccati.hpp on one mode whose input direction turns at a constant rate W: e' = (s + i w) e + exp(i W t) u. Seen from the
// turning direction it is the constant system with the rate s + i (w - W), so the moving solution is known exactly:
// P(t) is that system's algebraic solution, turned by W t.
#include <dynsyslab/core/LQR.hpp>
#include <dynsyslab/core/MovingRiccati.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace core = dynsyslab::core;
namespace {
void check(bool ok, const std::string& what) { if (!ok) throw std::runtime_error(what); }
using Matrix = std::vector<double>;
Matrix times(const Matrix& a, const Matrix& b) { return {a[0] * b[0] + a[1] * b[2], a[0] * b[1] + a[1] * b[3], a[2] * b[0] + a[3] * b[2], a[2] * b[1] + a[3] * b[3]}; }

struct Turning {
    double s, w, W, q;
    Matrix A() const { return {s, -w, w, s}; }
    core::RiccatiInstant at(double t) const { const double c = std::cos(W * t), d = std::sin(W * t); return {A(), {c * c, c * d, c * d, d * d}}; }
    core::MovingRiccati schedule(double period = 0) const {
        const auto self = *this;
        return core::MovingRiccati({2, {q, 0, 0, q}, [self](double t) { return self.at(t); },
            [self](double t) {
                const auto r = core::solveContinuousLQR(self.A(), {std::cos(self.W * t), std::sin(self.W * t)}, {self.q, 0, 0, self.q}, {1}, 2, 1);
                return core::RiccatiEnd{r.riccati, -std::max(r.closedLoopPoles[0].real(), r.closedLoopPoles[1].real())};
            }, period, 0});
    }
    // log |Phi(T, 0)| / T of e' = (A - S P) e.
    template <class F> double growth(const F& P, double T) const {
        Matrix E{1, 0, 0, 1};
        const double h = 0.002;
        const auto slope = [&](double t, const Matrix& e) {
            const auto now = at(t); const auto SP = times(now.S, P(t));
            return times({now.A[0] - SP[0], now.A[1] - SP[1], now.A[2] - SP[2], now.A[3] - SP[3]}, e);
        };
        const auto plus = [](Matrix a, const Matrix& b, double f) { for (int i = 0; i < 4; ++i) a[i] += f * b[i]; return a; };
        for (double t = 0; t < T - h / 2; t += h) {
            const auto a = slope(t, E), b = slope(t + h / 2, plus(E, a, h / 2)), c = slope(t + h / 2, plus(E, b, h / 2)), d = slope(t + h, plus(E, c, h));
            for (int i = 0; i < 4; ++i) E[i] += h / 6 * (a[i] + 2 * b[i] + 2 * c[i] + d[i]);
        }
        return std::log(std::sqrt(E[0] * E[0] + E[1] * E[1] + E[2] * E[2] + E[3] * E[3])) / T;
    }
};
}  // namespace

int main() {
    try {
        // w = 1 and Q/R = 3: the frozen design fails for turning rates between 1 and 2.
        for (const double W : {0.0, 0.5, 1.3, 1.5, 1.9, 6.0, -2.0}) {
            const Turning system{0, 1, W, 3};
            const auto P = system.schedule();
            const auto still = core::solveContinuousLQR({0, -(1 - W), 1 - W, 0}, {1, 0}, {3, 0, 0, 3}, {1}, 2, 1);
            double slowest = -1e9;
            for (const auto& pole : still.closedLoopPoles) slowest = std::max(slowest, pole.real());
            for (const double t : {0.0, 0.37, 2.9, 11.3, 4.4}) {   // asked out of order
                const double c = std::cos(W * t), d = std::sin(W * t);
                const auto wanted = times(times({c, -d, d, c}, still.riccati), {c, d, -d, c}), found = P.at(t);
                for (int i = 0; i < 4; ++i) check(std::abs(found[i] - wanted[i]) < 2e-4 * still.riccati[0], "P at the turning rate " + std::to_string(W) + ", t = " + std::to_string(t) + ": " + std::to_string(found[i]) + " for " + std::to_string(wanted[i]));
            }
            const double moving = system.growth([&](double t) { return P.at(t); }, 40);
            check(std::abs(moving - slowest) < 0.06, "the loop decays at the shifted design's rate: " + std::to_string(moving) + " for " + std::to_string(slowest));
            const double frozen = system.growth([&](double t) {
                const double c = std::cos(W * t), d = std::sin(W * t);
                return core::solveContinuousLQR(system.A(), {c, d}, {3, 0, 0, 3}, {1}, 2, 1).riccati; }, 40);
            check((frozen > 0.02) == (W > 1 && W < 2), "the frozen design grows exactly between 1 and 2: " + std::to_string(frozen) + " at " + std::to_string(W));
        }
        {   // The period only saves work.
            const Turning system{-0.1, 1, 1.5, 3};
            const auto plain = system.schedule(), repeated = system.schedule(3.14159265358979323846 / 0.75);
            const auto a = plain.at(37.0), b = repeated.at(37.0);
            for (int i = 0; i < 4; ++i) check(std::abs(a[i] - b[i]) < 1e-5, "a period gives the same gain");
        }
        {   // Turning with the undamped mode: the input never reaches one direction, and no gain exists.
            const Turning system{0, 1, 1, 3};
            std::string reason;
            try { (void)system.schedule().at(0); } catch (const std::runtime_error& error) { reason = error.what(); }
            check(reason.find("does not reach") != std::string::npos, "an unreachable direction is refused: " + reason);
        }
        std::cout << "moving Riccati tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "moving Riccati tests failed: " << error.what() << "\n";
        return 1;
    }
}
