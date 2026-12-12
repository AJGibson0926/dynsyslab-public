#pragma once
// Figures of a "riemann_surface" archive (core/RiemannSurface.hpp): the surface over the w-plane, coloured by the
// phase of the pulled-back function (Wegert, Visual Complex Functions, 2012), with the lifted paths on it, and the
// lifted paths and critical points in the z-plane. Only stored values are drawn.
#include "dynsyslab_viewer/Model.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/GridFieldArchive.hpp>

#include <vector>

namespace dsl {

// A domain_field "lift" (workflow DomainFieldLift.hpp): psi on the surface (y_1, y_2, y_3) of the state grid, and the
// map's orientation over the state plane, whose sign changes are the fold lines.
void appendLiftedSurface(Payload& payload, const dynsyslab::core::GridFieldSeries& series);

void appendRiemannSurface(Payload& payload, const dynsyslab::core::GridFieldSeries& series,
                          const dynsyslab::core::NpzRecord& record);

}  // namespace dsl
