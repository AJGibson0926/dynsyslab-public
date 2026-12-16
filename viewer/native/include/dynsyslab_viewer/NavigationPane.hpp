#pragma once

#include "dynsyslab_viewer/Model.hpp"
#include "dynsyslab_viewer/CatalogTreeSort.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <windows.h>
#include <commctrl.h>

#include <string>
#include <unordered_map>
#include <vector>

namespace dsl {

// The archive tree. The rows exist as plain records; the Windows tree receives the children of a row when
// it is first opened, because it slows with every row it holds and an archive has tens of thousands.
// A group with very many rows is shown in pages.
class NavigationPane {
public:
    ~NavigationPane();
    bool create(HWND parent, int controlId, const theme::Fonts& fonts);
    void setCatalog(const Catalog* catalog);
    void setFilter(std::wstring filter);
    void setSort(CatalogTreeSort sort);
    int selectedIndex() const;
    void selectIndex(int index);
    void resetHorizontalScroll();
    std::size_t nodeCount() const { return nodes_.size(); }
    HWND handle() const { return window_; }

private:
    HWND window_ = nullptr;
    const Catalog* catalog_ = nullptr;
    std::wstring filter_;
    CatalogTreeSort sort_ = CatalogTreeSort::date;
    struct Node {
        std::wstring label;
        int index = -1;       // of the catalog item; -1 for a group
        int parent = -1;
        bool bold = false, filled = false;
        std::vector<int> children;
        HTREEITEM item = nullptr;
    };
    std::vector<Node> nodes_;
    std::vector<int> roots_;
    std::unordered_map<int, int> nodeOf_;   // of each catalog item
    void rebuild();
    int addNode(int parent, std::wstring label, int index, bool bold);
    void insertRows(HTREEITEM owner, const std::vector<int>& rows);
    void fill(int node);
    void expand(int node);
    void expandAll(int node);
    void addPages();
    static LRESULT CALLBACK parentMessage(HWND window, UINT message, WPARAM wparam, LPARAM lparam,
        UINT_PTR id, DWORD_PTR data);
};

}  // namespace dsl
