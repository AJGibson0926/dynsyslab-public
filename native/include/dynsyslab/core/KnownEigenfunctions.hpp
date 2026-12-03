#pragma once
#include <dynsyslab/core/Eigenfunction.hpp>
#include <dynsyslab/core/EigenfunctionFit.hpp>
#include <dynsyslab/core/System.hpp>
#include <optional>

namespace dynsyslab::core {
// Exact, system-specific mathematics; never a fitted bank or sampled certificate.
// Owned by the eigenfunction module, so systems do not depend on Koopman runtime.
struct KnownEigenfunctionResult {
    std::string identifier, status{"unavailable"}, reason, conditions;
    std::vector<std::string> names, references;
    std::optional<EigenfunctionFitResult> eigenfunctions;  // shared expansion + spectrum
    // coordinate x output mode x predictor mode; partial_j z = D_j z.
    std::vector<double> derivativeOperators;
    // physical state x mode, if a linear state readout exists.
    std::vector<double> stateReadout;
};
KnownEigenfunctionResult knownPolynomialEigenfunctions(const ODESystem& system);

// The system's own eigenfunction library (DynamicalKnowledge::eigenfunctions, hand-derived exact
// and principal eigenfunctions) with the configured parameters substituted. `ids` selects entries
// in that order; by default every applicable entry. Throws if a requested entry is missing or not
// applicable.
//   libraryEigenfunctions      one Eigenfunction object per entry with a constant eigenvalue, on the
//                              physical state
//   libraryEigenfunctionBank   the same as one shared FunctionExpansion (outputs named by entry id,
//                              terms from FunctionExpansion::fromExpressions) plus their spectrum,
//                              whose bands hold the shell entries requested (all, by default)
//   libraryBands               the "shell" entries as spectral bands
// A "shell" entry e^{i n phi} has eigenvalue i n Omega(H), constant on each level set of an invariant H
// but not globally: where the frequency varies (twist) it is not an eigenfunction on the phase space
// but the profile of generalized eigenfunctions delta(n Omega(H(x)) - p) e^{i n phi(x)} on a band of the
// imaginary axis (Mezic 2020, section 11), parametrized by the frequency p, with level map n Omega(H).
// `grid` samples the band's frequencies when given.
[[nodiscard]] std::vector<Eigenfunction> libraryEigenfunctions(const ODESystem& system,
                                                               const std::vector<std::string>& ids = {});
// How a series entry is summed. Its coefficients follow from the equations to any order; a load stops at `order`, or, when
// it is 0, at the first of 10, 20, ... maximumOrder (40) whose relative generator residual on `states` (rows of the state) is at
// most `tolerance` (the last when none is: the states then lie outside where the series converges). Without states and order: 30.
// The residual on `states` becomes each pair's residual, and `diagnostics.directFitCount` the order used.
struct LibrarySeriesOptions {
    std::size_t order{}, maximumOrder{40};   // 40: the resummed form's limit
    double tolerance{1e-10};
    std::vector<double> states;
};
// The bank also carries the catalogue's applicable regions and lattices whose generators are loaded (SpectralRegions.hpp).
[[nodiscard]] EigenfunctionFitResult libraryEigenfunctionBank(const ODESystem& system,
                                                              const std::vector<std::string>& ids = {},
                                                              const LibrarySeriesOptions& series = {});
[[nodiscard]] std::vector<SpectralBand> libraryBands(const ODESystem& system, const std::vector<std::string>& ids = {},
                                                     const std::vector<double>& grid = {});
// The equilibria at which applicable library entries have power series, with the coordinates the catalogue
// gives for their basins (empty when it gives none).
struct LibraryEquilibrium {
    std::vector<double> point;
    std::vector<AnalyticExpression> coordinates;
};
[[nodiscard]] std::vector<LibraryEquilibrium> libraryEquilibria(const ODESystem& system);
// A principal series entry `id` as its power series at its equilibrium to `order` (EquilibriumSeries.hpp), with the
// configured field and eigenvalue: what continuing it into complex states needs (ComplexContinuation.hpp).
struct LibraryPrincipalSeries {
    std::vector<AnalyticExpression> field;
    std::vector<double> equilibrium;
    std::complex<double> rate;
    FunctionExpansion series;
};
[[nodiscard]] LibraryPrincipalSeries libraryPrincipalSeries(const ODESystem& system, const std::string& id, std::size_t order);
// Per eigenfunction, max |grad psi . f - lambda psi| / max |psi| over `states` (rows of the physical
// state), f the unforced drift: zero for an exact eigenfunction, small near x* for a linearized
// principal one. Works for any Eigenfunction (expansion or interpolation); checks library entries
// against the configured equations.
[[nodiscard]] std::vector<double> eigenfunctionGeneratorResidual(const ODESystem& system,
                                                                 const std::vector<Eigenfunction>& eigenfunctions,
                                                                 const std::vector<double>& states);
json::Value knownEigenfunctionsJson(const KnownEigenfunctionResult& result);
} // namespace dynsyslab::core
