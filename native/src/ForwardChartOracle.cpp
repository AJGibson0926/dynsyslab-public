// Floating-point oracle of the forward chart and the critical point of its 1-D part (core/CertificateDesign.hpp). Design
// only: port of research/pendulum-atlas/runs/famcert/oracle.py and design.py. Classical fourth-order Runge-Kutta with the
// variational equation along the line (Hairer, Norsett & Wanner, Solving ODEs I, 1993, section II.1), Richardson
// extrapolation over two step sizes (Richardson 1911). The validated counterpart is core/ForwardChart.hpp.
#include <dynsyslab/core/CertificateDesign.hpp>

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using C = std::complex<double>;
constexpr double kPi = 3.14159265358979323846;
using State = std::array<C, 4>;   // x, v, dx/ds, dv/ds

State field(const ChartOracle& o, double t, const State& z, C gamma) {
    const C x = z[0], v = z[1];
    const C force = o.a * std::sin(x) + o.linear * x + o.cubic * x * x * x - o.bias;
    const C stiff = o.a * std::cos(x) + o.linear + 3.0 * o.cubic * x * x;
    return {v, -o.beta * v - force + o.kappa * std::cos(o.omega * t + o.phase) * gamma, z[3], -o.beta * z[3] - stiff * z[2]};
}

State flow(const ChartOracle& o, State z, C gamma, int steps) {
    const double h = 2 * kPi / o.omega / steps;
    const long total = long(o.periods) * steps;
    for (long k = 0; k < total; ++k) {
        const double t = k * h;
        State k1 = field(o, t, z, gamma), y{}, k2, k3, k4;
        for (int i = 0; i < 4; ++i) y[i] = z[i] + h / 2 * k1[i];
        k2 = field(o, t + h / 2, y, gamma);
        for (int i = 0; i < 4; ++i) y[i] = z[i] + h / 2 * k2[i];
        k3 = field(o, t + h / 2, y, gamma);
        for (int i = 0; i < 4; ++i) y[i] = z[i] + h * k3[i];
        k4 = field(o, t + h, y, gamma);
        for (int i = 0; i < 4; ++i) z[i] += h / 6 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
    }
    return z;
}

// rows of the inverse of [u e]: pi(z) = (inv[0][0] (x - o_x) + inv[0][1] (v - o_v) - piC) / lambda
std::array<double, 2> firstRow(const ForwardChartFrame& f) {
    const double det = f.u[0] * f.e[1] - f.e[0] * f.u[1];
    return {f.e[1] / det, -f.e[0] / det};
}
}  // namespace

ChartOracle::Values ChartOracle::evaluate(const std::vector<C>& s, C g, double y, bool both) const {
    Values out;
    const auto row = firstRow(frame);
    const double a = std::abs(frame.lambda);
    // x is an angle when the restoring force is a sin x: on a rotating orbit (the Josephson junction, the pendulum at
    // damping 0.2) P^N advances it by whole turns, which the frame must not see. The shift is locally constant in s.
    const double turn = 2 * 3.14159265358979323846;
    const auto angle = [&](C d) { return this->a == 0 ? d : d - turn * std::round(d.real() / turn); };
    const auto pi = [&](const State& z) { return (row[0] * angle(z[0] - frame.origin[0]) + row[1] * (z[1] - frame.origin[1]) - frame.piC) / frame.lambda; };
    const auto dpi = [&](const State& z) { return (row[0] * z[2] + row[1] * z[3]) / frame.lambda; };
    for (const C& si : s) {
        State z{frame.critical[0] + frame.lambda * y * frame.u[0] + a * si * frame.e[0],
                frame.critical[1] + frame.lambda * y * frame.u[1] + a * si * frame.e[1], a * frame.e[0], a * frame.e[1]};
        z = flow(*this, z, g, steps);
        out.x.push_back(pi(z)); out.dx.push_back(dpi(z));
        if (!both) continue;
        z = flow(*this, z, g, steps);
        out.f2.push_back(pi(z)); out.df2.push_back(dpi(z));
    }
    return out;
}

ChartOracle::Values ChartOracle::extrapolated(const std::vector<C>& s, C g, double y) const {
    ChartOracle fine = *this;
    fine.steps = 2 * steps;
    const Values a = evaluate(s, g, y, true), b = fine.evaluate(s, g, y, true);
    Values r = b;
    for (std::size_t i = 0; i < s.size(); ++i) {   // RK4: error ~ h^4, so (16 b - a) / 15
        r.x[i] = (16.0 * b.x[i] - a.x[i]) / 15.0; r.dx[i] = (16.0 * b.dx[i] - a.dx[i]) / 15.0;
        r.f2[i] = (16.0 * b.f2[i] - a.f2[i]) / 15.0; r.df2[i] = (16.0 * b.df2[i] - a.df2[i]) / 15.0;
    }
    return r;
}

ForwardChartFrame tiltedFrame(const ForwardChartFrame& f, double tilt) {
    ForwardChartFrame r = f;
    // e may carry the chart's s scale (its length, see family_certificate design "s_scale"); the tilt turns its direction.
    const double m = std::hypot(f.e[0], f.e[1]);
    const double ex = f.e[0] / m + tilt * f.u[0], ey = f.e[1] / m + tilt * f.u[1], n = std::hypot(ex, ey);
    r.e = {m * ex / n, m * ey / n};
    const auto row = firstRow(r);
    r.piC = row[0] * (f.critical[0] - f.origin[0]) + row[1] * (f.critical[1] - f.origin[1]);
    return r;
}

DesignCritical designCritical(const ChartOracle& o, C gamma, double guess, double span) {
    double s = guess;
    if (!std::isfinite(s)) {
        // The sign change of F2' on [-span, span] whose X and F2 are nearest the normalization of the level frames (the
        // critical point at X = 0, the critical value at F2 = 1). The line meets other folds of F2 too: on Duffing's
        // level-5 chart the one nearest s = 0 has X = 2.2 and F2 = -2.8, outside the window.
        std::vector<C> grid;
        for (int i = -80; i <= 80; ++i) grid.emplace_back(span * i / 80.0, 0);
        const auto v = o.evaluate(grid, gamma, 0, true);
        double best = std::numeric_limits<double>::infinity(), miss = best;
        for (std::size_t i = 0; i + 1 < grid.size(); ++i)
            if (v.df2[i].real() * v.df2[i + 1].real() <= 0) {
                const double m = 0.5 * (grid[i].real() + grid[i + 1].real());
                const double d = std::abs(0.5 * (v.x[i] + v.x[i + 1]).real()) + std::abs(0.5 * (v.f2[i] + v.f2[i + 1]).real() - 1);
                if (d < miss) { miss = d; best = m; }
            }
        if (!std::isfinite(best)) throw std::runtime_error("design: no critical point of F2 on the real line");
        s = best;
    }
    for (int it = 0; it < 12; ++it) {
        const double h = 1e-5;
        const auto d = o.extrapolated({C(s - h), C(s), C(s + h)}, gamma, 0).df2;
        const double step = d[1].real() / ((d[2].real() - d[0].real()) / (2 * h));
        s -= step;
        if (std::abs(step) < 1e-12) break;
    }
    const auto v = o.extrapolated({C(s)}, gamma, 0);
    return {s, v.x[0].real(), v.f2[0].real()};
}

}  // namespace dynsyslab::core
