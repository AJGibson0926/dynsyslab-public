// Shared helpers for the catalogue-spectrum tests (catalog_spectra_*_tests.cpp): build a system and check that each
// catalogue entry satisfies the generator identity grad(psi).f = lambda psi (or a band's level-set identity), as in
// system_eigenfunction_library_tests.cpp.
#pragma once
#include <dynsyslab/core/KnownEigenfunctions.hpp>
#include <dynsyslab/core/PolynomialRoots.hpp>
#include <dynsyslab/core/SpectrumArchive.hpp>

#include <array>
#include <cmath>
#include <complex>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace catalog_check {
namespace c = dynsyslab::core;
using Complex = std::complex<double>;

inline void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

inline std::unique_ptr<c::ODESystem> make(const std::string& id, std::map<std::string, double> parameters) {
    c::SystemConfiguration config;
    config.identifier = id;
    config.parameters = std::move(parameters);
    return c::createSystem(config);
}

// Each entry at each state: an eigenfunction's generator residual, or a band's level-set identity
// |grad(phi).f - i level(x) phi| / |phi| for a shell entry.
inline void check(const c::ODESystem& system, const std::vector<std::string>& ids, const std::vector<std::vector<double>>& states,
           double tolerance = 1e-8) {
    for (const auto& id : ids) {
        const auto bands = c::libraryBands(system, {id});
        for (const auto& x : states) {
            double residual = 0;
            if (bands.empty()) {
                residual = c::eigenfunctionGeneratorResidual(system, c::libraryEigenfunctions(system, {id}), x).front();
            } else {
                const auto& g = bands.front().eigenfunctions;
                require(g.levelSet() && bands.front().support == c::band_support::imaginaryAxis, id + " is a level-set band");
                std::vector<double> f(x.size());
                system.rhs(0.0, x.data(), f.data());
                const auto phi = g.functions->evaluate(x.data()).front();
                const auto gradient = g.functions->jacobian(x.data());
                Complex lie{};
                for (std::size_t i = 0; i < x.size(); ++i) lie += gradient[i] * f[i];
                const auto lambda = c::bandPoint(bands.front(), g.level->evaluate(x.data()).front().real());
                residual = std::abs(lie - lambda * phi) / std::max(std::abs(phi), 1e-300);
            }
            require(std::isfinite(residual) && residual < tolerance,
                    system.descriptor().identifier + "/" + id + " generator residual " + std::to_string(residual));
        }
    }
}


}  // namespace catalog_check
