#pragma once
#include "dynsyslab_viewer/Model.hpp"
#include <optional>
namespace dsl {
struct KromWorkspaceOptions {
    // Local retained-mode indices. Unspecified selects the first mode; an empty list selects none.
    std::optional<std::vector<std::size_t>> modes;
    bool allModes = false;
    std::string complexDisplay = "phase-contours";
    // What is drawn of each eigenfunction: "value" (psi, as complexDisplay says) or a measure of its gradient
    // (dynsyslab/core/EigenfunctionMeasures.hpp). One that the K-ROM cannot give falls back to psi.
    std::string measure = "value";
    // The spectrum view (SpectrumView.hpp) and the eigenvalue plane: "continuous" or "discrete" (empty: discrete, unless
    // its pseudospectrum was computed in rates), the step of the discrete plane (0: the spectrum's own, else 0.01), the lattice order shown, and the pseudospectrum.
    std::string timeDomain;
    double deltaT = 0;
    std::size_t latticeOrder = 4;
    std::optional<bool> pseudospectrum;   // unset: drawn when the method computed one (not when only the lattice gives it)
    // Eigenfunctions the spectrum view draws on a box of a two-state domain: pairs (`modes`, positions) and lattice members
    // (exponents, one per generator of its lattice, e.g. {2, 0}: psi_0^2; `latticeIndices` names each one's lattice, empty: the first). `domain` {x0, x1, y0, y1}; empty: the
    // K-ROM's training states.
    std::vector<std::vector<std::size_t>> latticeFunctions;
    std::vector<std::size_t> latticeIndices;
    std::vector<double> domain;
    // A spectrum archive (e.g. a system's library load) whose regions, lattices and pairs the spectrum view draws beneath
    // the source's pseudospectrum and eigenvalues; empty: the source's own.
    std::filesystem::path referenceSpectrum;
    // A K-ROM whose eigenvalues the spectrum view marks as the ones kept (e.g. the pair used for control); empty: none.
    std::filesystem::path keptSpectrum;
    // The spectrum view as a split workspace (the Viewer): the spectrum with the eigenfunction of every selected eigenvalue
    // beside it. `selection` indexes Payload::spectralChoices.
    bool eigenpairs = false;
    std::vector<std::size_t> selection;
    // What each of those ids stood for when it was selected: ids change with the lattice order, these do not.
    std::vector<SpectralChoice> chosen;
};
Payload buildKromWorkspace(const std::filesystem::path& source,
    const KromWorkspaceOptions& options = {});
// The options that draw a split workspace again as its toolbar and its selection now stand.
KromWorkspaceOptions workspaceOptions(const Payload& payload);
}
