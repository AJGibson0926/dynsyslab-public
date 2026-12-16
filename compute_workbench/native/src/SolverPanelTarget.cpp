// The Solver's Target and Stability tabs: what TargetEditor.hpp asks of the rest of the form, and the loop analysis of the
// controller as it is set (a controller_loops job on the edited system, shown by the Viewer's LoopPanel).
#include "dynsyslab_compute/SolverPanel.hpp"

#include "TargetEditor.hpp"
#include "dynsyslab_compute/PanelCommon.hpp"

#include <dynsyslab/core/ControlDefaults.hpp>

#include <algorithm>
#include <stdexcept>

namespace dsl::compute {
using J = dsl::json::Value;

bool SolverPanel::createTargetEditor(const dsl::theme::Fonts& fonts) {
    TargetEditor::Context context;
    context.system = [this] { return systemConfiguration(); };
    context.board = [this] { return startingPoints(); };
    context.moveStarts = [this](const dsl::PointSet& points) { savePhaseInitialStates(points); };
    context.drawn = [this] { updatePhaseSlices(); };
    context.span = [this] { return modelSpan(); };
    context.trajectories = [this] {
        std::vector<std::pair<std::string, std::string>> out;
        for (const auto i : visibleTargetTrajectories_) out.emplace_back(registry_->trajectories[i].label, registry_->trajectories[i].source);
        return out;
    };
    return target_->create(parent_, fonts, std::move(context));
}

bool SolverPanel::targetShown() const {
    return editorVisible_ && !libraryOpen_ && page_ == EditorPage::control && hasControl() && controlTab_ == ControlTab::target
        && isTargeted(selectedText(controller_));
}

// Another system: its own target for the law in use, else a point at the origin.
void SolverPanel::resetTarget() {
    const auto& system = registry_->systems.at(systemIndex());
    target_->setSystem(system.stateLabels, std::size_t(std::max(1, system.stateDimension)),
        system.name == "rpe" ? registry_->targets : std::vector<std::string>{});
    if (const auto law = selectedText(controller_); isTargeted(law)) try {
        target_->load(dynsyslab::core::controlDefaults(law, systemConfiguration()).at("target"));
    } catch (const std::exception&) {}   // a system without a known rest state
}

std::string SolverPanel::targetSettings() const {
    return isTargeted(selectedText(controller_)) ? dsl::json::dump(target_->target()) : "null";
}

void SolverPanel::updateStability() {
    const auto law = selectedText(controller_);
    if (isKoopman(law) && selectedKrom().empty()) {
        loopPanel_.setMessage(L"Stability of the loop", L"Choose the K-ROM of this controller first, in the Controller tab");
        return;
    }
    try {
        const auto system = systemConfiguration();
        J::Object parameters;
        for (const auto& [name, value] : system.parameters) parameters[name] = value;
        J::Array start;
        for (const double x : firstInitialState()) start.emplace_back(x);
        const auto [from, to] = modelSpan();
        J::Object settings{
            {"controller", J(J::Object{{"kind", law}, {"settings", dsl::json::parse(controlSettings())}, {"target", dsl::json::parse(targetSettings())}})},
            {"solver", dsl::json::parse(solverSettings())},
            {"times", J(J::Object{{"start", from}, {"stop", std::max(to, from + 1e-9)}})},
            {"initial_state", J(std::move(start))}};
        loopPanel_.show(J(J::Object{{"schema", "dynsyslab.compute-job/v1"}, {"kind", "postprocess"}, {"label", "Controller loop"},
            {"system", J(J::Object{{"name", system.identifier}, {"preset", system.preset}, {"parameters", J(std::move(parameters))}})},
            {"methods", J(J::Array{J(J::Object{{"name", "controller_loops"}, {"settings", J(std::move(settings))}})})}}));
    } catch (const std::exception& error) {
        loopPanel_.setMessage(L"This loop cannot be analysed", dsl::wide(error.what()));
    }
}

}  // namespace dsl::compute
