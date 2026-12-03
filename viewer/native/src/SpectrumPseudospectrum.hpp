#pragma once
// A spectrum's pseudospectrum (the smallest residual on a grid, Colbrook & Townsend 2024) as a heat map in the plotted
// plane: lambda (continuous) or mu = exp(lambda dt) (discrete). The grid is a rectangular lattice in the plane the method
// computed it in, the multipliers mu or (residual_grid "rates") the rates lambda = log(mu)/dt. When that is the plotted
// plane the lattice is drawn as it is; otherwise its log10 residual is resampled onto a lattice of the plotted plane
// (bilinearly, in the computed plane), blank outside the computed region.
#include <dynsyslab/core/Spectrum.hpp>

#include "dynsyslab_viewer/Model.hpp"

#include <optional>
#include <string>

namespace dsl {
// nullopt, with `why` set, when the grid is a lattice in neither plane. Colours: viridis reversed (small residual
// bright), in bands, from the 1st percentile of the finite residuals (an exact zero would stretch the scale) to the largest.
std::optional<Trace> pseudospectrumTrace(const dynsyslab::core::Spectrum& own, bool discrete, double dt, std::string& why);
}  // namespace dsl
