#pragma once
// Viewer payloads for JSON result documents (no archive): the presentation of results that native
// queries already computed. The Viewer only arranges the supplied numbers; it fits nothing.
//
//   periodic-analysis spectral_compare result ("method": "periodic-spectral-comparison"):
//       one page per observable, family and packet centre: the spectral measure (symlog) and the
//       RMS packet amplitude across orbits; view "frequency" (default) or "parameter" as abscissa.
//   dynsyslab.phase-cover-geometry/v1 (analytic query phase_cover): one panel per tower level, the
//       sampled orbit coloured by mapped base phase with its compatible phase points; options
//       "base_phase_turns" and "digits" in the document's "display" object.
//   dynsyslab.research-figure/v1 {"figure": kind, ...}: the research figures of
//       ResearchFigurePayload.cpp (finite-cycle spectra, cocycles, coordinate reconstruction,
//       clock changes).
//   dynsyslab.resolvent-plot/v1: finite normal spectrum, plotted at two scales on the complex plane.
//   dynsyslab.interval-map-orbit/v1, interval-map-diagram/v1, invariant-density/v1: one-dimensional maps and their
//       ergodic theory (IntervalMapPayload.cpp).
//   dynsyslab.transfer-operator/v1: transfer-operator spectra on chosen function spaces (TransferOperatorPayload.cpp).
#include "dynsyslab_viewer/Model.hpp"

#include <dynsyslab/core/Json.hpp>

#include <filesystem>
#include <map>
#include <string>

namespace dsl {

[[nodiscard]] bool isDocumentPayload(const dynsyslab::core::json::Value& document);
[[nodiscard]] bool isDocumentPayloadFile(const std::filesystem::path& path);
[[nodiscard]] Payload buildDocumentPayload(const std::filesystem::path& source, const std::string& view);
[[nodiscard]] Payload buildDocumentPayload(const dynsyslab::core::json::Value& document, const std::string& view,
                                           const std::string& source = {});
// Resolve a sweep's registered model without inferring it from the job label.
std::map<std::string, std::string> sweepSystemsBySettings(const std::filesystem::path& root);
// The system parameters each settings group of the sweep catalogue holds fixed.
std::map<std::string, std::map<std::string, double>> sweepParametersBySettings(const std::filesystem::path& root);
std::string sweepSystemIdentifier(const dynsyslab::core::json::Value& status, const std::filesystem::path& source,
    const std::map<std::string, std::string>* systems = nullptr);
// Adds a document or selects its existing system entry. Returns its index, or -1 if unsupported.
int addDocument(Catalog& catalog, const std::filesystem::path& path);
// dynsyslab.research-figure/v1 documents (ResearchFigurePayload.cpp).
[[nodiscard]] Payload buildResearchFigurePayload(const dynsyslab::core::json::Value& document);

}  // namespace dsl
