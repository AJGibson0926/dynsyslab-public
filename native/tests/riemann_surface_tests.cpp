// Known facts: z^2 swaps its two preimages around 0; exp shifts them by 2 pi i (log's sheets); z^3 - 3z has critical
// points +-1; the Belyi map 4z(1 - z) lifts [0, 1] to two edges meeting at its critical point.
#include <dynsyslab/core/RiemannSurface.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

int main() {
    namespace c = dynsyslab::core;
    const auto require = [](bool ok, const std::string& what) { if (!ok) throw std::runtime_error(what); };
    try {
        const c::ZChart box;
        const c::HolomorphicMap square("z^2");
        const auto roots = c::preimages(square, 1.0, box);
        require(roots.size() == 2 && std::abs(roots[0] + 1.0) < 1e-9 && std::abs(roots[1] - 1.0) < 1e-9, "square roots of 1");
        const auto swap = c::monodromy(square, 0.0, 1.0, box);
        require(swap.permutation == std::vector<int>({1, 0}), "the loop about 0 swaps the sheets of sqrt");
        require(c::monodromy(square, 2.0, 0.5, box).permutation == std::vector<int>({0, 1}), "a loop missing 0 does nothing");

        c::ZChart strip; strip.aLower = -1; strip.aUpper = 1; strip.bLower = -7; strip.bUpper = 7;
        const auto log = c::monodromy(c::HolomorphicMap("exp(z)"), 0.0, 1.0, strip);
        require(log.fibre.size() == 3 && log.permutation == std::vector<int>({1, 2, -1}), "log climbs one sheet");

        const auto critical = c::criticalPoints(c::HolomorphicMap("z^3-3*z"), box);
        require(critical.size() == 2 && std::abs(critical[0] + 1.0) < 1e-4 && std::abs(critical[1] - 1.0) < 1e-4, "critical points");

        const auto edges = c::liftSegment(c::HolomorphicMap("4*z*(1-z)"), 0.0, 1.0, box);
        require(edges.size() == 2, "two edges");
        for (const auto& e : edges) require(std::min(std::abs(e.back() - 0.5), std::abs(e.front() - 0.5)) < 1e-3, "edges meet at 1/2");

        const auto series = c::riemannSurface("z^2", "w+i*z", box, "re_z");
        const auto& field = series.frames.front();
        double q[2];
        field.grid.point(7, q);
        const std::complex<double> z{q[0], q[1]};
        require(std::abs(field.value(7, 0) - z * z) < 1e-12 && std::abs(field.value(7, 1) - (z * z + std::complex<double>(0, 1) * z)) < 1e-12,
                "pull-back values");
        std::cout << "riemann surface tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
