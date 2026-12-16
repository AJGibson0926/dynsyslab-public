#pragma once
// What a spectrum plot's radio buttons choose (Payload::eigenpairView) and how a real measure of an eigenfunction's
// gradient (dynsyslab/core/EigenfunctionMeasures.hpp) is drawn: shared by the K-ROM workspace and the spectrum view.
#include "EigenfunctionFields.hpp"
#include "dynsyslab_viewer/KromWorkspace.hpp"
#include "dynsyslab_viewer/Model.hpp"

#include <dynsyslab/core/EigenfunctionMeasures.hpp>

#include <string>
#include <vector>

namespace dsl {

// The buttons' state: every measure with whether this K-ROM can give it, and the one shown (psi when the one asked for
// cannot be given).
void describeMeasures(const dynsyslab::core::EigenfunctionMeasures& measures, const std::string& asked, Payload::EigenpairView& view);
// None available but psi, for the reason given.
void describeMeasures(const std::string& reason, Payload::EigenpairView& view);

struct EigenfunctionMember { std::string name, color; dynsyslab::core::EigenfunctionFactors factors; };

// Several domain colourings share one key (beneath the spectrum) instead of a bar each.
void shareColorKey(Payload& payload);

// One heat map per member. Large values are cut at the 2nd and 98th percentile of the colour scale; a signed measure is blue
// below zero and red above, with the zero line drawn.
std::vector<Figure> measurePanels(EigenfunctionFields& fields, const std::string& id, const std::vector<EigenfunctionMember>& members,
                                  const std::string& xLabel, const std::string& yLabel);

}  // namespace dsl
