#pragma once
// Starting settings of an estimator: the one place the Solver's Estimator page, the command line
// (dynsyslab_cli estimator-defaults) and agents take them from, as ControlDefaults.hpp is for controllers. A job says what
// it uses, so changing a default here never changes a saved job.
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/core/KoopmanModel.hpp>
#include <dynsyslab/core/System.hpp>

#include <string>
#include <vector>

namespace dynsyslab::core {

// The job's "estimator" block for `kind` (klqe), for the system and, when one is chosen, the estimator's K-ROM: it measures
// the system's echo when it has one (else the K-ROM's first readout that is not the state), decodes the state, and predicts
// the input through the K-ROM's fitted input map ("none" without one). History K-ROMs get the process covariance of the
// published echo runs (1e4); others 1. The clock is the K-ROM's own sample interval; without one the block has none and
// the estimator runs on the controller's clock, else the output step.
[[nodiscard]] json::Value estimatorDefaults(const std::string& kind, const SystemConfiguration& system,
                                            const KoopmanModel* krom = nullptr);

// The readouts a K-ROM needs for the default estimator of this system: its measurement (the echo) and the state. A K-ROM
// of exact eigenfunctions has neither, and "Use in estimation" fits them (krom_readout kind "fit").
[[nodiscard]] std::vector<std::string> estimatorReadouts(const SystemConfiguration& system);

}  // namespace dynsyslab::core
