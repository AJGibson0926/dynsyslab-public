// Attracting cycles found by Newton's method and continuation (core/StableWindows.hpp), on the driven pendulum of Taylor's
// parameters: the period-3 cycles that coexist with the main cascade near 1.0828, and the small basins no start needs to hit.
#include <dynsyslab/core/StableWindows.hpp>
#include <dynsyslab/core/TorusSections.hpp>

#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <thread>

using namespace dynsyslab::core;
namespace {
void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }

StableWindows search(double first, double last, std::size_t period) {
    SystemConfiguration c;
    c.identifier = "nonlinear_pendulum";
    c.parameters = {{"length_m", 1.0}, {"mass_kg", 1.0}, {"gravity_m_s2", 2.25}, {"damping_n_m_s", 0.75}};
    c.driver = {2.25, 1 / (2 * std::acos(-1.0)), 0.0};
    const std::shared_ptr<const ODESystem> system = createSystem(c);
    StroboscopicSettings s;
    s.angles = {0};
    StableWindowOptions o;
    o.maxPeriod = period;
    o.values = 3;
    o.low = {-std::acos(-1.0), -4};
    o.high = {std::acos(-1.0), 4};
    o.threads = std::max(1u, std::thread::hardware_concurrency() / 2);
    const auto t0 = std::chrono::steady_clock::now();
    const DrivenFamily family = [&](double g) { auto d = c.driver; d.amplitude = 2.25 * g; return std::pair{system, d}; };
    const auto found = stableWindows(family, s, first, last, o);
    std::cout << first << " to " << last << ": " << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << " s, "
              << found.cycles << " cycles on " << found.curves << " curves\n";
    std::cout.precision(10);
    for (const auto& w : found.windows) {
        std::cout << "  period " << w.period << (w.fold ? " fold " : "      ") << w.birth << " to " << w.end << ", expected to " << w.lastExpected()
                  << "; start " << w.startParameter << " (" << w.start[0][0] << ", " << w.start[0][1] << ")\n";
        // Each window's cycle attracts: a run from beside it settles on it.
        const auto [at, driver] = family(w.startParameter);
        auto x = w.start.front();
        x[0] += 1e-4 * std::abs(w.end - w.birth);   // the basin shrinks with the window
        const auto settled = settleAttractor(*at, driver, s, x, 4000, w.period);
        require(settled.orbit && settled.orbit->period == w.period, "a run from the cycle stays on it (period " + std::to_string(w.period)
                + " at " + std::to_string(w.startParameter) + ")");
        double nearest = 1;
        for (const auto& p : settled.orbit->points) nearest = std::min(nearest, std::hypot(std::remainder(p[0] - w.start[0][0], 2 * std::acos(-1.0)), p[1] - w.start[0][1]));
        require(nearest < 1e-5, "and it is that cycle");
    }
    return found;
}
}  // namespace

int main() {
    try {
        const auto cascade = search(1.06, 1.085, 3);
        bool main = false, three = false;
        for (const auto& w : cascade.windows) {
            main = main || (w.period == 1 && std::abs(w.end - 1.0663728624552) < 1e-6);
            three = three || (w.period == 3 && w.fold && w.birthInside);
        }
        require(main, "the main branch, up to its first flip at 1.0663728624552");
        require(three, "a period-3 cycle born in a fold inside the range");
        const auto chaos = search(1.095, 1.11, 5);     // within the chaotic range: narrow windows
        std::size_t inside = 0;
        for (const auto& w : chaos.windows) inside += w.fold && std::abs(w.end - w.birth) < 1e-3;
        require(inside >= 3, "narrow windows inside chaos");
        // A symmetric cycle that ends in a pitchfork, listed once, and the two mirror images that take over there.
        std::size_t symmetric = 0, mirrored = 0;
        for (const auto& w : chaos.windows)
            if (w.period == 5 && std::abs(w.birth - 1.104010766) < 1e-8) { ++symmetric; require(std::abs(w.end - 1.104245513) < 2e-9, "the pitchfork that ends it"); }
            else if (w.period == 5 && std::abs(w.birth - 1.104245513) < 1e-8) ++mirrored;
        require(symmetric == 1 && mirrored == 2, "each cycle listed once");
        std::cout << "stable windows passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
