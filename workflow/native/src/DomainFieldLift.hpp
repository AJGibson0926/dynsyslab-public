#pragma once
// domain_field "lift": a function psi of the state drawn on the graph of a coordinate map h. Where h folds the state
// plane, psi is not a function of h(x), but it is single valued on the surface {(h(x), s(x))} parametrised by x, with s
// a third coordinate that holds the sheets apart. This is the delay-embedding question (Takens, LNM 898, 1981; Sauer,
// Yorke and Casdagli, J. Stat. Phys. 65:579-616, 1991): whether the lifted coordinates separate the states that matter.
//
// The result keeps the state grid. Outputs: psi, y_1, y_2, y_3, orientation (sign of det d(y_1,y_2)/dx, whose changes
// are the fold lines). Metadata "lift" tests the triangulated image of the grid: overlap_2d, the share of states whose
// (y_1, y_2) a distant triangle also covers, and crossing_3d, the share of triangles of the lifted surface that a distant
// one crosses (grid neighbours within two steps are not counted). They are exact for the mesh, not proofs for the map.
#include <dynsyslab/core/DomainGrid.hpp>
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/core/Observable.hpp>

#include <optional>

namespace dynsyslab::workflow::postprocess_detail {

struct Lift {
    core::GridField field;
    core::json::Value report;
};

// `psi` on a 2-D state grid; `map` gives y (3 outputs, or 2 with `height` the state component used as y_3).
[[nodiscard]] Lift liftField(const core::GridField& psi, const core::Observable& map, std::optional<std::size_t> height);

}  // namespace dynsyslab::workflow::postprocess_detail
