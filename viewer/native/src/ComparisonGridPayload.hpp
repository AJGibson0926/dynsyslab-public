#pragma once
// The "comparison_grid" view of a figure_dataset archive: a grid of panels that compares signals
// (rows) across time windows or runs (columns). The archive's comparison_grid_json holds:
//
//   {"title":"...","x_label":"...","share_y":"none"|"row",
//    "columns":[{"title":"...","start":t,"stop":t,"spectrum":false,"frequency_scale":1,
//                "arrays":{"echo":"echo_b","time":"time_b"},
//                "spans":[{"start":t,"stop":t,"label":"...","color":"#2E8B57"}]}],
//    "rows":[{"label":"...","curves":[{"series":"echo","clock":"time","label":"...",
//             "color":"#1F5FBF","line_style":"solid","line_width":0}]}]}
//
// A column's "arrays" replaces array names (series or clocks) for that column, so a column can be
// another run; "spectrum" shows its one-sided amplitude spectra over the window instead. "spans"
// shades time intervals of its time panels. Every cell is named "column title / row label"
// (Figure::identity) and keeps its place when others are closed. Every panel fits its own ordinate unless share_y is "row".
#include "dynsyslab_viewer/Model.hpp"

#include <dynsyslab/core/Archive.hpp>

#include <filesystem>

namespace dsl {

inline constexpr const char* comparisonGridKey = "comparison_grid_json";
inline constexpr double comparisonGridFontScale = 1.5;  // many small panels
[[nodiscard]] Payload buildComparisonGridPayload(const std::filesystem::path& source,
                                                 const dynsyslab::core::NpzRecord& record);

}  // namespace dsl
