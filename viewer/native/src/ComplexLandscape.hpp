#pragma once
// An analytic landscape: a complex function on a 2-D grid of the complex plane as a surface whose height is |g| and whose
// hue is arg g (the way gamma is drawn in Abramowitz and Stegun, Handbook of Mathematical Functions, 1964, fig. 6.1, and
// Jahnke and Emde, Tables of Functions, 1909). Heights are clipped at `ceiling` (flat tops where |g| exceeds it, as at a
// pole); undefined points leave holes.
#include "dynsyslab_viewer/Model.hpp"

#include <dynsyslab/core/DomainGrid.hpp>

#include <string>

namespace dsl {

// One complex output on a 2-D grid. `ceiling` <= 0: three times the 75th percentile of |g|. The trace has encoding
// "surface-domain-color": x, y, z per node (rows = second axis, zShape {rows, columns}), colorValues = arg g.
[[nodiscard]] Figure buildComplexLandscape(const dynsyslab::core::GridField& field, const std::string& name, double ceiling = 0);

}  // namespace dsl
