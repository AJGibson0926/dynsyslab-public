#pragma once
#include "dynsyslab_viewer/Model.hpp"
#include <optional>
namespace dsl {
struct KromWorkspaceOptions {
    // Local retained-mode indices. Unspecified selects the first mode; an empty list selects none.
    std::optional<std::vector<std::size_t>> modes;
    bool allModes = false;
    std::string complexDisplay = "real-imaginary";
    // The spectrum view (SpectrumView.hpp) and the eigenvalue plane: "continuous" or "discrete" (empty: as the spectrum was
    // computed), the step of the discrete plane (0: the spectrum's own), the lattice order shown, and the pseudospectrum.
    std::string timeDomain;
    double deltaT = 0;
    std::size_t latticeOrder = 4;
    bool pseudospectrum = true;
    // Eigenfunctions the spectrum view draws on a box of a two-state domain: pairs (`modes`, positions) and lattice members
    // (exponents, one per generator of the first lattice, e.g. {2, 0}: psi_0^2). `domain` {x0, x1, y0, y1}; empty: the
    // K-ROM's training states.
    std::vector<std::vector<std::size_t>> latticeFunctions;
    std::vector<double> domain;
    // A spectrum archive (e.g. a system's library load) whose regions, lattices and pairs the spectrum view draws beneath
    // the source's pseudospectrum and eigenvalues; empty: the source's own.
    std::filesystem::path referenceSpectrum;
    // A K-ROM whose eigenvalues the spectrum view marks as the ones kept (e.g. the pair used for control); empty: none.
    std::filesystem::path keptSpectrum;
};
Payload buildKromWorkspace(const std::filesystem::path& source,
    const KromWorkspaceOptions& options = {});
}
