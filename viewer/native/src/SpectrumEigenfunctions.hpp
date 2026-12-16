#pragma once
// The eigenfunctions a spectrum view draws beside its eigenvalues (SpectrumView.hpp), on a box of a two-state domain.
#include "dynsyslab_viewer/KromWorkspace.hpp"

#include <dynsyslab/core/Spectrum.hpp>

#include <filesystem>
#include <string>
#include <vector>

namespace dsl {
inline constexpr const char* pairColors[] = {"#3bbfb8", "#e8745b", "#4e8bdd", "#b384e0", "#e9ba51", "#64be7a"};
dynsyslab::core::Spectrum loadSpectrum(const std::filesystem::path& source);
std::string shortNumber(double value);   // four digits
void appendEigenfunctions(const std::filesystem::path& source, const dynsyslab::core::Spectrum& spectrum, const KromWorkspaceOptions& options, Payload& payload);
void appendEigenpairs(const std::vector<std::size_t>& selection, const KromWorkspaceOptions& options, Payload& payload);
}  // namespace dsl
