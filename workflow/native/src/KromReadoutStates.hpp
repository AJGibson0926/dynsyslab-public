#pragma once
// The states a fitted K-ROM readout (krom_readout kind "fit") is fitted over, in the K-ROM system's own coordinates:
//
//   "states": [[x1...], [x2...], ...]                       the states themselves
//   "states": {"runs": {"from": [[x...], ...], "duration": T, "points": N}}
//                                                          N samples of each free run of the system from each state
//   absent                                                  free runs from the rest state displaced along its first
//                                                          coordinate by -10 %, -5 %, +5 % and +10 % of its size,
//                                                          for ten periods of the K-ROM's slowest oscillation (ten
//                                                          time constants of its slowest decay when none oscillates)
//
// A K-ROM of one eigenpair decodes linearly, so the range sets the fit: on the RPE (R0 = 10 um) its echo and radius
// decode to 6 % relative residual from +-5 % starts, 12 % from +-10 % and 50 % when +30 % is included. Each fit's
// residual is published with the K-ROM (krom_edit.fits); more eigenpairs, or explicit states, widen the range.
// The readout then holds where the estimator's plant goes, not only at one point.
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/core/KoopmanModel.hpp>

#include <vector>

namespace dynsyslab::workflow {

struct ReadoutStates {
    std::vector<double> values;   // samples x state dimension
    std::size_t samples{};
    core::json::Value evidence;   // how they were chosen
};

[[nodiscard]] ReadoutStates readoutStates(const core::json::Value& spec, const core::KoopmanModel& model);

}  // namespace dynsyslab::workflow
