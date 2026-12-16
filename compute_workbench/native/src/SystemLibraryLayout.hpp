#pragma once

#include <cstddef>
#include <functional>
#include <string>
#include <vector>

namespace dsl::compute {

// Where the library draws its cards: one full-width section per family of equations, and inside it one block of cards per
// class of systems, the blocks side by side in bands. Pure geometry, in pixels from the top left of the content.
struct SystemLibraryMetrics {
    int width = 0;                       // the content's width
    int cellWidth = 0, cellHeight = 0;   // a card with its spacing
    int blockGap = 0;                    // between two blocks, with the separator in the middle
    int bandGap = 0, sectionGap = 0;
    int headerHeight = 0;                // a section's title and its rule
    std::function<int(const std::wstring&, int)> captionHeight;   // of a block's title wrapped to a width
};
struct SystemLibraryBlock { std::wstring title; std::vector<int> items; };
struct SystemLibrarySectionCards { std::wstring title; std::vector<SystemLibraryBlock> blocks; };

struct SystemLibraryPlacement {
    struct Cell { int item, x, y; };
    struct Text { std::wstring text; int x, y, width, height; };
    struct Separator { int x, top, bottom; };
    std::vector<Cell> cells;
    std::vector<Text> headers, captions;
    std::vector<Separator> separators;
    int height = 0;
};

SystemLibraryPlacement placeSystemLibrary(const std::vector<SystemLibrarySectionCards>& sections, const SystemLibraryMetrics& metrics);

}  // namespace dsl::compute
