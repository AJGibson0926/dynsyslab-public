#pragma once
// Complex values on a 2-D domain as heat maps. A complex scalar on a grid is drawn as a pair of
// panels whose encoding can be switched without re-evaluating the grid (the values stay on the
// trace, Trace::complexValues):
//   phase-contours    panel 0: arg g in a cyclic map (twilight), |g| as contours at powers of two;  panel 1: |g|
//   domain-coloring   panel 0: hue = arg, brightness = |g| (DomainColor.hpp); panel 1: |g|
//   real-imaginary    panel 0: Re g;  panel 1: Im g
//   magnitude-phase   panel 0: |g|;   panel 1: arg g
// Phase with modulus contours is the default for complex scalars on 2-D domains (phase plots: Wegert, Visual Complex
// Functions, Birkhauser 2012).
#include "dynsyslab_viewer/Model.hpp"

#include <complex>
#include <string>

namespace dsl {

inline constexpr const char* kDefaultComplexDisplay = "phase-contours";
inline constexpr const char* kComplexDisplays = "phase-contours, real-imaginary, magnitude-phase or domain-coloring";

[[nodiscard]] bool validComplexDisplay(const std::string& display);
// Whether one panel shows the whole value (phase-contours, domain-coloring) rather than two parts.
[[nodiscard]] bool singlePanelDisplay(const std::string& display);
// The values of an eigenfunction on the trace's grid as panel `part` of `display`: the trace's colours and contours, and the
// figure's colour label and caption (the contour levels). Every plot of an eigenfunction is drawn through this.
void encodeEigenfunction(Figure& figure, Trace& trace, const std::vector<std::complex<double>>& values, const std::string& display, unsigned part);
// Scalar shown in a split panel (part 0 or 1) for real-imaginary or magnitude-phase.
[[nodiscard]] double complexComponent(std::complex<double> value, const std::string& display, unsigned part);
[[nodiscard]] std::string complexComponentLabel(const std::string& name, const std::string& display, unsigned part);
// Re-encode every heat-map trace that carries complex values for `display` (titles, colour labels,
// z, magnitudes, encoding). `name` is the function's display name, e.g. "\\psi_{3}".
void encodeComplexHeatmap(Figure& figure, const std::string& display);

}  // namespace dsl
