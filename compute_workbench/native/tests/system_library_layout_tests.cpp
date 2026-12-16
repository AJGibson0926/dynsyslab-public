// The system library's layout: one section per family, its classes side by side with separators, nothing overlapping.
#include "../src/SystemLibraryEntries.hpp"
#include "../src/SystemLibraryLayout.hpp"
#include "../src/SystemLibraryStore.hpp"

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <stdexcept>

using namespace dsl::compute;

namespace {
void require(bool condition, const char* message) { if (!condition) throw std::runtime_error(message); }

std::vector<int> items(int first, int count) {
    std::vector<int> out;
    for (int k = 0; k < count; ++k) out.push_back(first + k);
    return out;
}
}  // namespace

int main() {
    try {
        setSystemLibraryDirectory(DYNSYSLAB_SYSTEM_LIBRARY_SOURCE);
        SystemLibraryMetrics m;
        m.cellWidth = 200; m.cellHeight = 170; m.blockGap = 30; m.bandGap = 10; m.sectionGap = 12; m.headerHeight = 30;
        m.captionHeight = [](const std::wstring& text, int width) { return 20 * (1 + static_cast<int>(text.size()) * 8 / width); };
        const std::vector<SystemLibrarySectionCards> sections{
            {L"Lattice", {{L"", items(0, 3)}}},
            {L"ODEs", {{L"Integrable", items(3, 10)}, {L"Chaotic", items(13, 5)}, {L"Oscillators", items(18, 3)}, {L"Bubbles", items(21, 4)}}},
            {L"DDEs", {{L"", items(25, 1)}}}};
        for (const int width : {90, 420, 900, 1100, 1700, 2600}) {
            m.width = width;
            const auto p = placeSystemLibrary(sections, m);
            require(p.headers.size() == 3 && p.captions.size() == 4 && p.cells.size() == 26, "every family, class and card is placed once");
            for (std::size_t k = 1; k < p.headers.size(); ++k) require(p.headers[k].y > p.headers[k - 1].y && p.headers[k].x == 0, "families are stacked");
            for (std::size_t a = 0; a < p.cells.size(); ++a) {
                const auto& cell = p.cells[a];
                require(cell.x == 0 || cell.x + m.cellWidth <= width, "a card stays inside the width");
                require(cell.y + m.cellHeight <= p.height, "a card stays inside the height");
                for (std::size_t b = 0; b < a; ++b)
                    require(std::abs(cell.x - p.cells[b].x) >= m.cellWidth || std::abs(cell.y - p.cells[b].y) >= m.cellHeight, "cards do not overlap");
                for (const auto& line : p.separators)
                    require(cell.y >= line.bottom || cell.y + m.cellHeight <= line.top || line.x <= cell.x || line.x >= cell.x + m.cellWidth,
                        "a separator runs between blocks");
            }
            require(width < 1100 || !p.separators.empty(), "classes share a band when there is room");
        }
        require(systemLibrarySectionOf("rpe", "ode") == systemLibrarySectionOf("liu", "ode"), "bubble models share a class");
        for (const char* other : {"reddy_szeri", "marmottant", "liu"})
            require(systemLibraryRank("rpe") < systemLibraryRank(other), "the RPE leads the bubble models");
        require(systemLibraryRank("unlisted") > systemLibraryRank("liu"), "a system without a place comes last");
        std::cout << "system library layout: ok\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
