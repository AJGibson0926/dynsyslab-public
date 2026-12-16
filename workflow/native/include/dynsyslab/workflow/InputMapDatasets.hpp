#pragma once
// Which controlled runs of an archive can give this K-ROM its input map B_psi (post-processing method "input_map"), and why the
// others cannot. Every user of the list goes through here: the Solver's Control page, the CLI and agents.
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/core/KoopmanModel.hpp>

#include <filesystem>

namespace dynsyslab::workflow {

// B_psi = grad(psi) . g belongs to one plant, so a run counts only when its resolved physics equal the K-ROM's: the same system,
// equations, parameters (viscosity, pressure, ...) and units. It must also hold one scalar input, no other drive, states the
// eigenfunctions can be evaluated on, and a control clock and time step that the regression can use. Only metadata is read.
//   {"schema": "dynsyslab.input-map-datasets/v1", "status": "ready" | "none" | "unsupported", "message",
//    "datasets": [{"path", "label", "controller", "feedback", "step", "duration", "samples"}],     prescribed inputs first, newest first
//    "excluded": [{"path", "label", "controller", "reasons": [text]}], "other_systems": count, "on_other_storage": count,
//    "missing": count}
// Archives behind links to other storage are counted and not read (core/ArchiveLinks.hpp).
[[nodiscard]] core::json::Value inputMapDatasets(const core::KoopmanModel& model, const std::filesystem::path& kromPath,
                                                 const std::filesystem::path& archiveRoot);

}  // namespace dynsyslab::workflow
