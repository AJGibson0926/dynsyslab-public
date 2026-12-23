#pragma once
// Where theory or an earlier computation says something begins or ends along the drive amplitude of a sinusoidally driven
// system, for marks over a bifurcation diagram. Three kinds, never to be confused:
//   threshold   a closed-form first-order (Melnikov) threshold: the stable and unstable curves of the saddle first touch
//               there to first order in damping and drive. It bounds no attractor: chaos may begin on either side of it.
//   band        a heuristic centre of a chaotic band at strong drive, from averaging.
//   located     a value found numerically, from resources/settings/bifurcation-marks.json, valid for the parameters it names.
// Melnikov 1963, Trans. Moscow Math. Soc. 12; Guckenheimer & Holmes 1983, Nonlinear Oscillations, sec. 4.5.
#include <map>
#include <string>
#include <vector>

namespace dynsyslab::core {

struct BifurcationMark {
    enum class Kind { threshold, band, located };
    Kind kind{};
    double amplitude{};      // of the drive, in the system's units
    std::string label;       // math text
    std::string meaning;     // one phrase
};

// Ascending; empty for a system without any. `parameters` by the catalogue's names; omega is the drive's angular frequency;
// marks above `highest` are left out.
[[nodiscard]] std::vector<BifurcationMark> bifurcationMarks(const std::string& system,
    const std::map<std::string, double>& parameters, double omega, double highest);

}  // namespace dynsyslab::core
