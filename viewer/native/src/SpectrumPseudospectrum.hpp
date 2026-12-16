#pragma once
// A spectrum's pseudospectrum (the smallest residual on a grid, Colbrook & Townsend 2024) as a heat map in the plotted
// plane: lambda (continuous) or mu = exp(lambda dt) (discrete). The grid is a rectangular lattice in the plane the method
// computed it in, the multipliers mu or (residual_grid "rates") the rates lambda = log(mu)/dt. When that is the plotted
// plane the lattice is drawn as it is; otherwise its log10 residual is resampled onto a lattice of the plotted plane
// (bilinearly, in the computed plane), blank outside the computed region.
#include <dynsyslab/core/Spectrum.hpp>

#include "dynsyslab_viewer/Model.hpp"

#include <array>
#include <complex>
#include <optional>
#include <string>
#include <vector>

namespace dsl {
// nullopt, with `why` set, when the grid is a lattice in neither plane. Colours: viridis reversed (small residual
// bright), in bands, from the 1st percentile of the finite residuals (an exact zero would stretch the scale) to the largest, with contour lines every half decade.
std::optional<Trace> pseudospectrumTrace(const dynsyslab::core::Spectrum& own, bool discrete, double dt, std::string& why);
// The exact pseudospectrum of the operator on the span of the eigenfunctions with these values (normalPseudospectrum in
// core/Pseudospectrum.hpp), on a grid over the box {x0, x1, y0, y1} of their plane, drawn the same way.
Trace exactPseudospectrumTrace(std::vector<std::complex<double>> eigenvalues, const std::array<double, 4>& box);
// The legend's entry for the contour lines of either.
Trace pseudospectrumContourKey();
}  // namespace dsl
