#include "SystemLibraryLayout.hpp"

#include <algorithm>
#include <limits>

namespace dsl::compute {
namespace {

int columnsFor(std::size_t cards, int rows) {
    return static_cast<int>((cards + static_cast<std::size_t>(rows) - 1) / static_cast<std::size_t>(rows));
}

// The fewest rows in which blocks [first, last) fit side by side; 0 when they do not at any height.
int bandRows(const std::vector<SystemLibraryBlock>& blocks, std::size_t first, std::size_t last, const SystemLibraryMetrics& m) {
    std::size_t tallest = 1;
    for (std::size_t k = first; k < last; ++k) tallest = std::max(tallest, blocks[k].items.size());
    const int gaps = static_cast<int>(last - first - 1) * m.blockGap;
    for (int rows = 1; rows <= static_cast<int>(tallest); ++rows) {
        int columns = 0;
        for (std::size_t k = first; k < last; ++k) columns += columnsFor(blocks[k].items.size(), rows);
        if (columns * m.cellWidth + gaps <= m.width) return rows;
    }
    return last - first == 1 ? static_cast<int>(tallest) : 0;   // one block always has a band: a single column at worst
}

}  // namespace

SystemLibraryPlacement placeSystemLibrary(const std::vector<SystemLibrarySectionCards>& sections, const SystemLibraryMetrics& m) {
    SystemLibraryPlacement out;
    int y = 0;
    for (const auto& section : sections) {
        const auto& blocks = section.blocks;
        const std::size_t n = blocks.size();
        if (!n) continue;
        out.headers.push_back({section.title, 0, y, m.width, m.headerHeight});
        y += m.headerHeight;
        // The split of the blocks, in order, into bands with the fewest rows of cards in all; a band's titles cost a little.
        constexpr double kBandCost = 0.3;
        std::vector<double> best(n + 1, std::numeric_limits<double>::infinity());
        std::vector<std::size_t> cut(n + 1, 0);
        best[0] = 0;
        for (std::size_t last = 1; last <= n; ++last)
            for (std::size_t first = 0; first < last; ++first) {
                const int rows = bandRows(blocks, first, last, m);
                if (rows && best[first] + rows + kBandCost < best[last]) { best[last] = best[first] + rows + kBandCost; cut[last] = first; }
            }
        std::vector<std::size_t> starts;
        for (std::size_t k = n; k > 0; k = cut[k]) starts.insert(starts.begin(), cut[k]);
        for (std::size_t b = 0; b < starts.size(); ++b) {
            const std::size_t first = starts[b], last = b + 1 < starts.size() ? starts[b + 1] : n;
            const int rows = bandRows(blocks, first, last, m);
            std::vector<int> columns;
            int captions = 0;
            for (std::size_t k = first; k < last; ++k) {
                columns.push_back(columnsFor(blocks[k].items.size(), rows));
                if (!blocks[k].title.empty()) captions = std::max(captions, m.captionHeight(blocks[k].title, columns.back() * m.cellWidth));
            }
            const int bottom = y + captions + rows * m.cellHeight;
            int x = 0;
            for (std::size_t k = first; k < last; ++k) {
                const int across = columns[k - first], width = across * m.cellWidth;
                if (k > first) out.separators.push_back({x - m.blockGap / 2, y, bottom});
                if (!blocks[k].title.empty()) out.captions.push_back({blocks[k].title, x, y, width, captions});
                for (std::size_t i = 0; i < blocks[k].items.size(); ++i)
                    out.cells.push_back({blocks[k].items[i], x + static_cast<int>(i) % across * m.cellWidth,
                        y + captions + static_cast<int>(i) / across * m.cellHeight});
                x += width + m.blockGap;
            }
            y = bottom + (b + 1 < starts.size() ? m.bandGap : 0);
        }
        y += m.sectionGap;
    }
    out.height = y;
    return out;
}

}  // namespace dsl::compute
