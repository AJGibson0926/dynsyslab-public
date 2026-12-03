// The Van der Pol limit cycle by shooting on the Poincare section v = 0, x > 0 (VanDerPolCycle.hpp). The return map
// P(x0) is integrated with Dormand and Prince's 5(4) pair (J. Comput. Appl. Math. 6:19-26, 1980), the crossing located
// exactly by Henon's trick of taking v as the independent variable for the last step (Physica D 5:412-414, 1982), and
// P(x0) = x0 solved by the secant method.
#include <dynsyslab/core/VanDerPolCycle.hpp>

#include <algorithm>
#include <cmath>
#include <map>
#include <mutex>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

// y = (x, v, t, I): the state, the time and the integral of mu (1 - x^2) dt, as functions of the time.
struct State { double x, v, t, I; };

State rate(double mu, const State& s) { const double d = mu * (1 - s.x * s.x); return {s.v, d * s.v - s.x, 1, d}; }
State add(const State& a, const State& k, double h) { return {a.x + h * k.x, a.v + h * k.v, a.t + h * k.t, a.I + h * k.I}; }

// One Dormand-Prince step of size h; the error estimate in `error` (relative to the state's size).
State step(double mu, const State& s, double h, double& error) {
    const auto k1 = rate(mu, s);
    const auto k2 = rate(mu, add(s, k1, h / 5));
    const State s3{s.x + h * (3 * k1.x + 9 * k2.x) / 40, s.v + h * (3 * k1.v + 9 * k2.v) / 40, 0, 0};
    const auto k3 = rate(mu, s3);
    const State s4{s.x + h * (44 * k1.x / 45 - 56 * k2.x / 15 + 32 * k3.x / 9), s.v + h * (44 * k1.v / 45 - 56 * k2.v / 15 + 32 * k3.v / 9), 0, 0};
    const auto k4 = rate(mu, s4);
    const State s5{s.x + h * (19372 * k1.x / 6561 - 25360 * k2.x / 2187 + 64448 * k3.x / 6561 - 212 * k4.x / 729),
                   s.v + h * (19372 * k1.v / 6561 - 25360 * k2.v / 2187 + 64448 * k3.v / 6561 - 212 * k4.v / 729), 0, 0};
    const auto k5 = rate(mu, s5);
    const State s6{s.x + h * (9017 * k1.x / 3168 - 355 * k2.x / 33 + 46732 * k3.x / 5247 + 49 * k4.x / 176 - 5103 * k5.x / 18656),
                   s.v + h * (9017 * k1.v / 3168 - 355 * k2.v / 33 + 46732 * k3.v / 5247 + 49 * k4.v / 176 - 5103 * k5.v / 18656), 0, 0};
    const auto k6 = rate(mu, s6);
    const auto combine = [&](auto field, double c1, double c3, double c4, double c5, double c6) {
        return c1 * field(k1) + c3 * field(k3) + c4 * field(k4) + c5 * field(k5) + c6 * field(k6);
    };
    const auto X = [](const State& k) { return k.x; };
    const auto V = [](const State& k) { return k.v; };
    const auto II = [](const State& k) { return k.I; };
    State next{s.x + h * combine(X, 35.0 / 384, 500.0 / 1113, 125.0 / 192, -2187.0 / 6784, 11.0 / 84),
               s.v + h * combine(V, 35.0 / 384, 500.0 / 1113, 125.0 / 192, -2187.0 / 6784, 11.0 / 84), s.t + h,
               s.I + h * combine(II, 35.0 / 384, 500.0 / 1113, 125.0 / 192, -2187.0 / 6784, 11.0 / 84)};
    const auto k7 = rate(mu, next);
    const double e1 = 71.0 / 57600, e3 = -71.0 / 16695, e4 = 71.0 / 1920, e5 = -17253.0 / 339200, e6 = 22.0 / 525, e7 = -1.0 / 40;
    const double ex = h * (e1 * k1.x + e3 * k3.x + e4 * k4.x + e5 * k5.x + e6 * k6.x + e7 * k7.x);
    const double ev = h * (e1 * k1.v + e3 * k3.v + e4 * k4.v + e5 * k5.v + e6 * k6.v + e7 * k7.v);
    const double scale = 1e-14 + 1e-12 * std::max({std::abs(s.x), std::abs(s.v), std::abs(next.x), std::abs(next.v)});
    error = std::max(std::abs(ex), std::abs(ev)) / scale;
    return next;
}

// From (x0, 0) once around to the next crossing of v = 0 downward with x > 0.
State around(double mu, double x0) {
    State s{x0, 0, 0, 0};
    double h = 1e-3;
    bool left = false;   // passed through x < 0
    for (std::size_t n = 0; n < 50000000; ++n) {
        double error = 0;
        const auto next = step(mu, s, h, error);
        if (error > 1) { h *= std::max(0.1, 0.9 * std::pow(error, -0.2)); continue; }
        if (next.x < 0) left = true;
        if (left && s.v > 0 && next.v <= 0 && next.x > 0) {
            // Henon: with v as the variable, d(x, t, I)/dv = (x', 1, I') / v', one RK4 step from s.v to 0.
            const auto f = [mu](const State& a) { const auto r = rate(mu, a); return State{r.x / r.v, 1, r.t / r.v, r.I / r.v}; };
            const double dv = -s.v;
            const auto shift = [](const State& a, const State& k, double c) { return State{a.x + c * k.x, a.v + c * k.v, a.t + c * k.t, a.I + c * k.I}; };
            const auto a1 = f(s), a2 = f(shift(s, a1, dv / 2)), a3 = f(shift(s, a2, dv / 2)), a4 = f(shift(s, a3, dv));
            State end = s;
            end.x += dv * (a1.x + 2 * a2.x + 2 * a3.x + a4.x) / 6;
            end.t += dv * (a1.t + 2 * a2.t + 2 * a3.t + a4.t) / 6;
            end.I += dv * (a1.I + 2 * a2.I + 2 * a3.I + a4.I) / 6;
            end.v = 0;
            return end;
        }
        s = next;
        h *= std::min(5.0, 0.9 * std::pow(std::max(error, 1e-10), -0.2));
    }
    throw std::runtime_error("Van der Pol cycle: no return to the section");
}

VanDerPolCycle solve(double mu) {
    // The return map's fixed point by the secant method from the averaged amplitude 2.
    double a = 2.0, b = 2.0 + 1e-3;
    double fa = around(mu, a).x - a, fb = around(mu, b).x - b;
    for (int iteration = 0; iteration < 100 && std::abs(b - a) > 1e-14 * b; ++iteration) {
        if (fb == fa) break;
        const double c = b - fb * (b - a) / (fb - fa);
        a = b; fa = fb;
        b = std::clamp(c, 0.5 * b, 2.0 * b);
        fb = around(mu, b).x - b;
    }
    const auto cycle = around(mu, b);
    if (!(std::abs(cycle.x - b) < 1e-9 * b)) throw std::runtime_error("Van der Pol cycle: the return map did not converge");
    VanDerPolCycle out;
    out.period = cycle.t;
    out.frequency = 2 * 3.14159265358979323846 / cycle.t;
    out.amplitude = b;
    out.floquetExponent = cycle.I / cycle.t;
    return out;
}

}  // namespace

VanDerPolCycle vanDerPolCycle(double mu) {
    if (!(mu > 0) || mu > 1000) throw std::invalid_argument("Van der Pol cycle: mu must be in (0, 1000]");
    static std::mutex lock;
    static std::map<double, VanDerPolCycle> cache;
    {
        std::lock_guard<std::mutex> guard(lock);
        if (const auto found = cache.find(mu); found != cache.end()) return found->second;
    }
    const auto cycle = solve(mu);
    std::lock_guard<std::mutex> guard(lock);
    return cache.emplace(mu, cycle).first->second;
}

}  // namespace dynsyslab::core
