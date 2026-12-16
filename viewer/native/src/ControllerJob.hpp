#pragma once
// What the Viewer's controller windows ask of the pipeline, without any window: the laws a K-ROM can be closed with, the
// values each one reads, and the jobs made from them. Every number comes from the workflow's own methods (controller_loops
// for the analysis, solve for the run); nothing is computed here.
#include "dynsyslab_viewer/Model.hpp"

#include <dynsyslab/core/Json.hpp>

#include <filesystem>
#include <map>
#include <string>
#include <vector>

namespace dsl {

struct ControllerKind { std::string id, title, summary; };
const std::vector<ControllerKind>& controllerKinds();

// One value of a controller, entered as text. `choices` makes it a list, "yes" / "no" a switch.
struct ControllerField {
    std::string key, label, value, help;
    std::vector<std::string> choices;
    std::string section;
};
using ControllerValues = std::map<std::string, std::string>;

// What the windows need to know of a K-ROM: its plant and its input maps.
struct ControllerPlant {
    std::filesystem::path krom;
    std::string system;
    std::map<std::string, double> parameters;
    std::vector<std::string> states;
    std::vector<double> rest;                 // the system's own initial state
    std::vector<std::string> representations; // input maps, the first is the default
    std::vector<std::string> readouts;
    double historyClock = 0;                  // > 0: coordinates are a window of measurements on this clock
    std::size_t modes = 0;
    std::map<std::string, json::Value> defaults;   // by law (klqr, kpid, kmpc): core/ControlDefaults.hpp
};
ControllerPlant controllerPlant(const std::filesystem::path& krom);

// The values of a law of this kind with the target and analysis settings, at their defaults.
std::vector<ControllerField> controllerFields(const std::string& kind, const ControllerPlant& plant);
// Fields that apply to the entered target kind (the others are hidden).
bool controllerFieldShown(const ControllerField& field, const ControllerValues& values);

// Jobs for dsl_workflow_run_json. A value that does not read as a number throws, naming its field.
json::Value controllerLoopsJob(const std::string& kind, const ControllerPlant& plant, const ControllerValues& values);
json::Value controllerRunJob(const std::string& kind, const ControllerPlant& plant, const ControllerValues& values);

// The job extracting the selected eigenvalues as a K-ROM. `choices` index payload.spectralChoices; every one must come from
// the same archive.
json::Value kromExtractJob(const Payload& payload);
// The job fitting to the K-ROM the readouts its system's estimator needs and it lacks (core::estimatorReadouts: the echo and
// the state), by krom_readout kind "fit" over free runs of the system; null when it has them all.
json::Value kromEstimatorReadoutJob(const std::filesystem::path& krom);

// One line for the window: how many frozen loops are stable and the worst margins with their times.
std::string loopSummary(const json::Value& metadata);

}  // namespace dsl
