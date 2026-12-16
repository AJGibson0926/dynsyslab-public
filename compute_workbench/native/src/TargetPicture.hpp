#pragma once
// A target drawn before any run: its path in state space for the point board, its states against time and their spectrum as
// Viewer plots, and what it asks of the system (workflow/TargetMotion.hpp) as text.
#include "dynsyslab_compute/InlineSettings.hpp"
#include "dynsyslab_viewer/Json.hpp"
#include "dynsyslab_viewer/Model.hpp"
#include "dynsyslab_viewer/PointBoard.hpp"

#include <dynsyslab/core/System.hpp>

#include <memory>
#include <string>
#include <vector>

namespace dsl::compute {

struct TargetView {
    dsl::json::Value target;
    dynsyslab::core::SystemConfiguration system;
    std::vector<std::string> labels;       // the states' names
    double start = 0, stop = 10;           // model time
    std::string key() const;
};
struct TargetPicture {
    std::string key;
    std::shared_ptr<dsl::Payload> payload;   // none: `error` says why
    std::wstring error;
    dsl::PointBoardCurve curve;              // its path, and the middle of its motion without a ramp
    std::vector<InlineSettingGroup> facts;
};
TargetPicture targetPicture(const TargetView& view);
std::wstring stateSymbol(const std::vector<std::string>& labels, std::size_t state);   // LaTeX

}  // namespace dsl::compute
