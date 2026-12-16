#pragma once
// Starting settings of a controller and its target, from the runs of this project: the one place the Solver's and the
// Viewer's forms, the command line (dynsyslab_cli control-defaults) and agents take them from. A job says what it uses, so
// changing a default here never changes a saved job.
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/core/KoopmanModel.hpp>
#include <dynsyslab/core/System.hpp>

#include <string>

namespace dynsyslab::core {

// {"settings": ..., "target": ..., "solver": ...} as a solve job writes them, for the law `kind` (klqr, kpid, kmpc, lqr,
// sdre, mpc, pid; waveform and random_pulse have no target). `krom`: the Koopman laws' model, when one is chosen; a K-ROM
// with a twist has it removed, and one on measured histories uses its own clock and input map.
[[nodiscard]] json::Value controlDefaults(const std::string& kind, const SystemConfiguration& system, const KoopmanModel* krom = nullptr);

}  // namespace dynsyslab::core
