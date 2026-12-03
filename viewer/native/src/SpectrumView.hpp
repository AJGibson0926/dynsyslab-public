#pragma once
// The "spectrum" view: the Spectrum of any archive that holds one (a K-ROM, a spectral fit, a library load), drawn in the
// continuous rates lambda or the multipliers mu = exp(lambda dt): its pairs, its lattices (smooth eigenfunctions, to
// `latticeOrder`), its regions with their function spaces (point regions filled, continuous ones as lines), its bands on a
// grid, and its pseudospectrum when it was computed in the plane shown. Nothing about where the spectrum came from is used.
#include "dynsyslab_viewer/KromWorkspace.hpp"

#include <filesystem>

namespace dsl {
Payload buildSpectrumPayload(const std::filesystem::path& source, const KromWorkspaceOptions& options = {});
}
