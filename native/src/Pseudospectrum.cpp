#include <dynsyslab/core/Pseudospectrum.hpp>

#include <algorithm>
#include <cmath>
#include <limits>

namespace dynsyslab::core {

Pseudospectrum normalPseudospectrum(std::vector<std::complex<double>> eigenvalues, std::vector<std::complex<double>> grid) {
    if (eigenvalues.empty()) throw std::invalid_argument("a pseudospectrum needs eigenvalues");
    Pseudospectrum out;
    out.definition = "distance to the nearest eigenvalue";
    out.scope = "the span of the eigenfunctions, in the norm in which they are orthonormal";
    std::sort(eigenvalues.begin(), eigenvalues.end(), [](auto a, auto b) { return a.real() < b.real(); });
    out.minimum.reserve(grid.size());
    for (const auto z : grid) {
        // Outward from z's real part: a side is done once its real distance alone exceeds the best.
        const auto middle = std::lower_bound(eigenvalues.begin(), eigenvalues.end(), z.real(), [](auto a, double x) { return a.real() < x; });
        double best = std::numeric_limits<double>::infinity();
        for (auto up = middle; up != eigenvalues.end() && up->real() - z.real() < best; ++up) best = std::min(best, std::abs(*up - z));
        for (auto down = middle; down != eigenvalues.begin() && z.real() - (down - 1)->real() < best; --down) best = std::min(best, std::abs(*(down - 1) - z));
        out.minimum.push_back(best);
    }
    out.grid = std::move(grid);
    return out;
}

}  // namespace dynsyslab::core
