#pragma once
// Legends outside the plot, laid out to leave the plot as large as possible (PlotLegendPlan.cpp).
//   automatic   when no corner of the plot is clear of data: every arrangement of the entries in a band above the plot and a
//               column beside it (all above, all beside, or the widest entries above and the rest beside), each with entries
//               kept on one line or wrapped after their colon, and the one that leaves the largest plot;
//   explicit    Figure::legends (or one Figure::legendPlacement of top, bottom, right or left): each block where it is asked.
// An entry's label may break onto lines at "\n".
#include "dynsyslab_viewer/Model.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <gdiplus.h>

#include <optional>
#include <vector>

namespace dsl {

struct LegendBlock {
    enum class Kind { rows, column, inside } kind = Kind::column;
    Gdiplus::RectF area;
    std::vector<std::size_t> entries;  // trace indices
    bool wrap = false;                 // break labels after their colon
};
struct LegendPlan {
    Gdiplus::RectF plot;
    std::vector<LegendBlock> blocks;
};

// `frame`: where the plot would be with no legend outside it (margins only, before any square constraint).
// nullopt: the legend is not planned here (none, inside, or a figure without one).
std::optional<LegendPlan> planLegends(const Figure& figure, const Gdiplus::RectF& card, const Gdiplus::RectF& frame,
                                      float colorbarReserve, const theme::Fonts& fonts);
void drawLegendBlock(Gdiplus::Graphics& graphics, const Figure& figure, const LegendBlock& block, const theme::Fonts& fonts);

}  // namespace dsl
