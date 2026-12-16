#pragma once
// Teaching figures: a gallery entry (a small JSON specification) becomes a Viewer payload document
// (dynsyslab.viewer.payload/v1). Each figure of the entry names a generator and its parameters; maps and
// vector fields are given as formulas (AnalyticExpression), so a generator works across systems.
// docs/architecture/TEACHING_GALLERY.md lists the generators, their parameters and the references.
#include <dynsyslab/core/Json.hpp>

#include <string>
#include <vector>

namespace dynsyslab::core {

// Entry {"key","title","group","explanation":[paragraphs],"figures":[{"generator":NAME, ...}]}.
// Throws std::invalid_argument for an unknown generator or a bad parameter.
[[nodiscard]] json::Value buildTeachingEntry(const json::Value& entry);

// The generator names, sorted.
[[nodiscard]] std::vector<std::string> teachingGenerators();

}  // namespace dynsyslab::core
