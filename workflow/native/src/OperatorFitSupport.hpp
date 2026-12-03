#pragma once
// What the autonomous operator fits (dmd, edmd, hdmd, the spectral family) share: the records they read,
// the domain of functions of a record's columns, training references, residuals and channel readouts.
#include "PostprocessInternal.hpp"

#include <complex>
#include <optional>
#include <string>
#include <vector>

namespace dynsyslab::workflow::postprocess_detail {

// Setting `name` as a whole number of at least `minimum`.
[[nodiscard]] std::size_t countSetting(const json::Value& settings, const char* name, std::size_t fallback,
                                       std::size_t minimum = 0);

// True when a record's values are kept in stored dimensional units ("analysis_coordinates": "archive"): they
// are data coordinates then, not the state of the system, which integrates in its own units.
[[nodiscard]] bool inArchiveUnits(const SourceData& source);

// The records of a fit: `lead`, then settings "additional_sources", in the lead's units. When the stage reads
// an analytic coordinate change (use_previous_output; also an expanded observable shorthand), a member that is
// not a coordinate record gets the same change (an extra object of the step).
[[nodiscard]] std::vector<SourceData> fitRecords(const SourceData& lead, const json::Value& settings,
                                                 const std::filesystem::path& root, const std::string& label);

// The domain of functions of all of a record's columns: the state of a solve, h(x) of an analytic coordinate
// change, history or measured coordinates with their transform; nullopt when the record identifies none.
[[nodiscard]] std::optional<dynsyslab::core::FunctionDomain> recordDomain(const SourceData& source);

// `metadataJson` with every record as a training data set (KoopmanDatasets.hpp).
[[nodiscard]] std::string withTrainingReferences(const std::string& metadataJson, const std::vector<SourceData>& records);

// One-step residuals on the training pairs; a pair without a finite one keeps none.
void setOneStepResiduals(dynsyslab::core::KoopmanModel& model, const std::vector<double>& residuals,
                         const std::string& definition = dynsyslab::core::residual_definition::oneStep);

// The readout of every column of the record the model was fitted on, from its samples: `modes` is columns x
// pairs. The readouts are named after the columns.
void setColumnReadouts(dynsyslab::core::KoopmanModel& model, const SourceData& source,
                       const std::vector<std::complex<double>>& modes);

// The Koopman modes C of one measured channel, with the residual of C psi on the samples given
// (psi: samples x modes; channel: one value per sample). With an `offset`, channel ~ offset + C psi.
[[nodiscard]] dynsyslab::core::KoopmanModes channelModes(std::vector<std::complex<double>> row,
    const std::vector<std::complex<double>>& psi, const std::vector<double>& channel, double offset = 0.0);

}  // namespace dynsyslab::workflow::postprocess_detail
