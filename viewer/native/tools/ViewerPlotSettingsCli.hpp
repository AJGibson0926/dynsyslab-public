#pragma once
// The command line's side of a plot's display settings (PlotSettings.hpp).
#include "dynsyslab_viewer/Json.hpp"
#include "dynsyslab_viewer/Model.hpp"

#include <filesystem>
#include <string>

// --settings file.json: a window's saved settings, to each plot those of its kind.
void applyPlotSettingsFile(dsl::Payload& payload, const std::filesystem::path& file);
// --set "key=value;key=value": to every figure that has the setting; at least one must.
void applyPlotSettingsText(dsl::Payload& payload, const std::string& text);
// plot-settings: every figure's settings with their values and choices.
dsl::json::Value plotSettingsList(const dsl::Payload& payload);
