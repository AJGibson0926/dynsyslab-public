#pragma once
// The display settings of a plot as named values: what its right-click menu and settings window offer, what
// `DynSysLabViewerCli render --set key=value` takes and what a settings file holds. A plot is asked which settings it has
// (they depend on its kind); each is then set by name. The archived data are never changed.
#include "dynsyslab_viewer/Model.hpp"

#include <filesystem>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace dsl {

enum class PlotSettingKind { text, number, choice, flag, color };
struct PlotSetting {
    std::string key, section, label;
    PlotSettingKind kind = PlotSettingKind::text;
    std::string value;                                          // flags: "on" or "off"; colours: "#RRGGBB"
    std::vector<std::pair<std::string, std::string>> choices;   // value, what it is called
    std::string help;
    std::string curve;                                          // the curve it belongs to; empty: the whole plot
};
using PlotSettingValues = std::map<std::string, std::string>;

// spectrum, complex_field, heatmap, phase_portrait, time_series, three_d, sweep, table or curves.
std::string plotKind(const Figure& figure);
// Every display setting of figure `index` with its present value.
std::vector<PlotSetting> plotSettings(const Payload& payload, std::size_t index);
// Sets one; throws std::invalid_argument naming the setting when it or the value is unknown. True: the plot has to be built
// again from its source with the payload's new choices (a spectrum's plane, its lattice or its pseudospectrum).
bool setPlotSetting(Payload& payload, std::size_t index, const std::string& key, const std::string& value);
// Puts back what the plot had before its settings were changed.
void resetPlotSettings(Payload& payload, std::size_t index);
// The figure's name for remembering its settings while its data are loaded again.
std::string plotSettingsName(Figure& figure);
// Whether a setting makes sense for other plots of the same kind (a title, a range or one curve's colour does not).
bool sharedPlotSetting(const std::string& key);
// Sets those of `values` that the figure has and ignores the rest. True: as setPlotSetting.
bool applyPlotSettings(Payload& payload, std::size_t index, const PlotSettingValues& values);

// The settings the user keeps for every plot of a kind. They are read from and written to `file` once the application names
// one; until then, and always in the command line, the built-in defaults hold.
void usePlotSettingsFile(const std::filesystem::path& file);
const PlotSettingValues& savedPlotSettings(const std::string& kind);
void savePlotSettings(const std::string& kind, PlotSettingValues values);   // empty: the built-in defaults again
// A settings file: {"version": 1, "plots": {kind: {key: value}}}.
std::map<std::string, PlotSettingValues> readPlotSettings(const std::filesystem::path& file);

}  // namespace dsl
