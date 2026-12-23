#pragma once
// Dynamical structures behind the points of a point board (PointBoard.hpp): equilibria (a filled dot is stable, an open one
// unstable, a cross a saddle, a diamond neither), the one-dimensional separatrices of saddles, and a sparse field of arrows.
// The numerics are the core's (dynsyslab/core/PlaneStructures.hpp); the board only asks for the window it shows, on a worker
// thread, and draws the answer. docs/architecture/PLANE_STRUCTURES.md.
#include <dynsyslab/core/PlaneStructures.hpp>

#include <windows.h>

#include <functional>
#include <string>

namespace dsl {

struct PointBoardStructures {
    bool equilibria = false, manifolds = false, field = false;   // which are drawn
};
// Answers for the board's system, from any thread (it makes its own system object); empty when the system has no vector field.
using PlaneStructureSource = std::function<dynsyslab::core::PlaneStructures(const dynsyslab::core::PlaneStructureRequest&)>;

// `key` names the system the source answers for: another key forgets what was computed, the same one keeps it (so moving points,
// or switching what is drawn, costs nothing).
void setPointBoardStructures(HWND board, std::string key, PlaneStructureSource source, PointBoardStructures shown);

}  // namespace dsl
