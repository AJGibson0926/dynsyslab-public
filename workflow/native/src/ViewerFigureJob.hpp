#pragma once

#include <dynsyslab/workflow/Run.hpp>

#include <filesystem>
#include <string>
#include <vector>

namespace dynsyslab::workflow::detail {

// {"kind":"viewer_figure","source":"${inputs.table}","output":"name.png",
//  "axis_limits":{"reference":{"source":"${inputs.other}","axis":0,"figure":{...}}},
//  "figure":{"view":"time-series","width":1400,"height":800,"columns":1,
//            "style":{"font_scale":1.8,"line_width_scale":1.8,"default_line_width":3.6},
//            "start":0,"stop":20,"x_range":[a,b],"y_range":[a,b],"title":"...","time_label":"...",
//            "x_label":"...","value_label":"...","axes":["..."],
//            "legend":"auto"|"top", "inset":"auto"|"off", "stack_axes":false, "spectrum":false, "frequency_scale":1,
//            "right_axis":{"label":"..."},
//            "curves":[{"series":"r,v","label":"...","color":"#202020","line_width":5.4,
//                       "line_style":"solid","axis":"left"|"right"}]}}
// "spectrum": each curve becomes its one-sided Hann amplitude spectrum over [start, stop] (frequency
// in cycles per clock unit x frequency_scale). "axis":"right" curves get their own fitted right
// ordinate (labelled by right_axis.label); "stack_axes" puts them in a band below the left curves.
// "legend":"top" sets the legend in one row under the title; "inset":"off" draws no detail inset.
// Any other "view" is a Viewer archive route rendered from the source itself (DynSysLabViewerCli
// render --view), for example "koopman_spectrum" (eigenvalues over the pseudospectrum),
// "spectral_measures" (a krom's atoms and band densities), "mode_weights": "figure":{"view":"...",
// "page":0 | "figure":0, "panel", "title", "scale", "font_scale", "legend", "inset", "coordinates", "modes", "complex_display",
// "window_length", "overlap", "window", "component" (spectrograms),
// "width", "height", "x_range", "y_range"}; it takes no curves.
[[nodiscard]] std::vector<std::string> viewerFigureArguments(const json::Value& job,
                                                             const std::filesystem::path& output);
// Curves with their own "source" and "clock", and "figure.clock" (ViewerFigureSources.cpp):
//   "curves":[{"series":"values","source":"${inputs.other}","clock":"estimator_time",
//               "interpolation":"linear"}], "clock":{"source":"${inputs.table}","array":"time"}
// Every curve is resampled onto the figure clock into one scratch archive before rendering.
[[nodiscard]] bool hasCurveSources(const json::Value& job);
[[nodiscard]] json::Value assembleCurveSources(const json::Value& job, const std::filesystem::path& scratch);
// "figure.fit_y_to":[curve indices]: the ordinate range of a model-scale page (ViewerFigureSources.cpp).
[[nodiscard]] json::Value fitOrdinate(const json::Value& job);
[[nodiscard]] json::Value planViewerFigure(const json::Value& job);
[[nodiscard]] RunResult executeViewerFigure(const json::Value& job, const std::filesystem::path& archiveRoot);

}  // namespace dynsyslab::workflow::detail
