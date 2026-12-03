#pragma once
// Builds the H-DMD K-ROM (spectrum and eigenfunctions, core/KoopmanModel.hpp) from a fit.
#include "HankelAnalysis.hpp"
#include <dynsyslab/core/KoopmanModel.hpp>
#include <dynsyslab/core/HankelRepresentations.hpp>
#include <dynsyslab/core/Spectral.hpp>

namespace dynsyslab::workflow::postprocess_detail {

// One record of an H-DMD fit: the series it reads (all channels), the stretch of it in the time window and
// that stretch's Hankel pair.
struct HdmdMember {
    SourceData view, windowed;
    std::size_t first{};          // first record row of the time window
    std::size_t offset{};         // this record's first row in the records concatenated in order
    HankelAnalysis hankel;
};

// The source and settings "additional_sources", each with its own pair; every record must give the same
// layout and share one sample interval (HdmdPooled.cpp).
[[nodiscard]] std::vector<HdmdMember> hdmdMembers(const SourceData& source, const json::Value& settings,
                                                  const std::filesystem::path& root, const std::string& label);
// The members' pairs side by side, their ticks as rows of the concatenated records: no window and no shifted
// pair crosses from one record into the next. Consumes the members' matrices (their layout stays).
[[nodiscard]] dynsyslab::core::HankelMatrix hdmdPairs(std::vector<HdmdMember>& members);

struct HdmdFitContext {
    const std::vector<HdmdMember>* members{};
    std::size_t labelOffset{};    // window label minus window start, in record rows
    const json::Value* settings{};
};

// The record of a concatenated row, and the row in it.
[[nodiscard]] std::pair<std::size_t, std::size_t> hdmdRow(const std::vector<HdmdMember>& members, std::size_t row);

// Window layout in record columns, from a prepared Hankel analysis (H-DMD and H-SVD share it).
[[nodiscard]] dynsyslab::core::HankelWindowLayout recordWindowLayout(const HankelAnalysis& hankel,
    const dynsyslab::core::TimeSeriesRecord& record, std::size_t labelOffset);

// Spectrum, samples, origin and representations, ordered by setting "representations":
// "interpolation" (the shared interpolation on setting "interpolation_domain", default the full
// state; SampledDomain.hpp) and "expansion" (the window map); the pairs' one-step residuals and the
// readouts C of the channels the matrix read.
[[nodiscard]] dynsyslab::core::KoopmanModel hdmdEigenfunctions(
    const dynsyslab::core::HankelDMDResult& result, const HdmdFitContext& context);

// ||R(p_k) - psi_k|| / ||psi_k|| over the training samples for the evaluated representation R, per mode: zero
// up to rounding for an interpolant that reproduces its own samples.
[[nodiscard]] std::vector<double> hdmdValueErrors(const dynsyslab::core::KoopmanModel& model, const HdmdFitContext& context);

}  // namespace dynsyslab::workflow::postprocess_detail
