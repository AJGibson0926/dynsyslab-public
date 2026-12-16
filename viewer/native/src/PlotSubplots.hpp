#pragma once
// Subplots that share one card, its title and one legend (Figure::subplots), laid out inside a cell of the panel grid.
#include "dynsyslab_viewer/Model.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <gdiplus.h>

#include <utility>
#include <vector>

namespace dsl {
// The figures of a page by the card they are drawn in: each alone, or all the subplots of one card. Positions in `figures`.
[[nodiscard]] std::vector<std::vector<std::size_t>> panelCells(const std::vector<std::pair<std::size_t, const Figure*>>& figures);
// Draws the card with the title above and the legend below, and returns the space of each subplot.
std::vector<Gdiplus::RectF> drawSubplotCard(Gdiplus::Graphics& graphics, const std::vector<const Figure*>& subplots,
    const Gdiplus::RectF& card, const theme::Fonts& fonts);
}  // namespace dsl
