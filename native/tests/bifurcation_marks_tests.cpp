// The Melnikov threshold of the damped driven pendulum against a direct quadrature, and the strong-drive bands.
#include <dynsyslab/core/BifurcationMarks.hpp>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace { void require(bool ok, const char* what) { if (!ok) throw std::runtime_error(what); } }

int main() {
    using Kind = dynsyslab::core::BifurcationMark::Kind;
    try {
        const double b = 0.75, a = 2.25, omega = 1, root = std::sqrt(a);
        double loss = 0, work = 0;
        for (int i = -400000; i <= 400000; ++i) {
            const double t = i * 1e-4, v = 2 * root / std::cosh(root * t);
            loss += b * v * v * 1e-4; work += v * std::cos(omega * t) * 1e-4;
        }
        const auto marks = dynsyslab::core::bifurcationMarks("nonlinear_pendulum",
            {{"length_m", 1}, {"mass_kg", 1}, {"gravity_m_s2", a}, {"damping_n_m_s", b}}, omega, 9 * a);
        int bands = 0; bool threshold = false; double last = 0;
        for (const auto& m : marks) {
            require(m.amplitude >= last && m.amplitude <= 9 * a, "marks ascend within the range"); last = m.amplitude;
            if (m.kind == Kind::threshold) { threshold = true; require(std::abs(m.amplitude - loss / work) < 1e-8, "the threshold balances loss and work"); }
            if (m.kind == Kind::band && ++bands == 1) require(std::abs(m.amplitude - 2.404825557695773 * 1.25) < 1e-12, "first zero of J_0");
        }
        require(threshold && bands >= 4, "a threshold and the bands in range");
        for (const auto& m : dynsyslab::core::bifurcationMarks("nonlinear_pendulum", {{"length_m", 1}, {"gravity_m_s2", a}}, omega, 20))
            require(m.kind != Kind::threshold, "no threshold without damping");
        require(dynsyslab::core::bifurcationMarks("lorenz", {}, 1, 10).empty(), "nothing is claimed for other systems");
    } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
    std::cout << "bifurcation marks: ok\n";
}
