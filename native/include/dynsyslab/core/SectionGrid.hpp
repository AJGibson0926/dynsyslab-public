#pragma once
// A trajectory of a periodically driven system sampled on a grid of drive phases, and its Poincare sections at any phase.
//
// The flow of x' = f(t, x) + B(x) u(t) with u of period T is recorded at t = (k + j/M) T for periods k = 0..K-1 and phases
// j = 0..M-1, plus the closing sample at t = K T. The section of the flow at drive phase phi (a fraction of the period) is the
// return map's orbit {x(t = (k + phi) T)}, k = 0..K-1: the stroboscopic map P_phi of Kuznetsov, Elements of Applied Bifurcation
// Theory, 3rd ed. (2004), sec. 1.4 and 4.3. Phases between grid samples use the Catmull-Rom cubic (Catmull & Rom 1974), whose
// error is O(h^4) in the grid step h = T/M; at M = 128 it is below 1e-5 of the orbit's size for the driven pendulum.
// The angles are stored unwrapped (the flow is continuous), so interpolation never crosses a wrap, and they are wrapped only
// when a section is returned. Header-only: the viewer evaluates sections of a received grid without linking the solver.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace dynsyslab::core {

struct SectionGrid {
    std::size_t phases{};                // M samples per forcing period
    std::size_t dimension{};             // state dimension n
    std::vector<std::size_t> angles;     // state components that are angles (wrapped by `wrap` in sections)
    double wrap{6.283185307179586};
    std::vector<double> states;          // (K*M + 1) samples of n values, row-major in time

    [[nodiscard]] std::size_t periods() const { return phases ? (states.size() / std::max<std::size_t>(dimension, 1) - 1) / phases : 0; }
    [[nodiscard]] bool valid() const { return phases >= 4 && dimension && states.size() >= (phases + 1) * dimension
        && states.size() % dimension == 0 && (states.size() / dimension - 1) % phases == 0; }

    // The state at t = time * T (time in forcing periods, 0 <= time <= K), unwrapped angles.
    [[nodiscard]] std::vector<double> stateAt(double time) const {
        const std::size_t count = states.size() / dimension;
        const double s = std::clamp(time * double(phases), 0.0, double(count - 1));
        const auto i1 = std::min(static_cast<std::size_t>(s), count - 2);
        const double u = s - double(i1);
        const auto i0 = i1 ? i1 - 1 : i1, i2 = i1 + 1, i3 = std::min(i1 + 2, count - 1);
        std::vector<double> out(dimension);
        for (std::size_t c = 0; c < dimension; ++c) {
            const double p0 = states[i0 * dimension + c], p1 = states[i1 * dimension + c];
            const double p2 = states[i2 * dimension + c], p3 = states[i3 * dimension + c];
            out[c] = .5 * ((2 * p1) + (-p0 + p2) * u + (2 * p0 - 5 * p1 + 4 * p2 - p3) * u * u
                           + (-p0 + 3 * p1 - 3 * p2 + p3) * u * u * u);
        }
        return out;
    }

    [[nodiscard]] std::vector<double> wrapped(std::vector<double> state) const {
        for (const auto c : angles)
            if (c < state.size()) state[c] -= wrap * std::round(state[c] / wrap);
        return state;
    }

    // The section at drive phase `phase` (a fraction of the period, any real number): one state per recorded period.
    [[nodiscard]] std::vector<std::vector<double>> section(double phase) const {
        std::vector<std::vector<double>> out;
        const double fraction = phase - std::floor(phase);
        for (std::size_t k = 0, n = periods(); k < n; ++k) out.push_back(wrapped(stateAt(double(k) + fraction)));
        return out;
    }
};

}  // namespace dynsyslab::core
