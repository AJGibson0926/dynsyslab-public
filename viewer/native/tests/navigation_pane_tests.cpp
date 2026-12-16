#include "dynsyslab_viewer/NavigationPane.hpp"

#include <commctrl.h>

#include <chrono>
#include <exception>
#include <iostream>
#include <stdexcept>

namespace {

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

dsl::CatalogItem record(int number) {
    dsl::CatalogItem item;
    item.id = "record-" + std::to_string(number);
    item.label = "Record " + std::to_string(number);
    item.system = "Duffing";
    item.category = "Data";
    item.kind = "solution";
    item.source = item.id + ".npz";
    item.views = {"states"};
    return item;
}

void run() {
    INITCOMMONCONTROLSEX controls{sizeof(controls), ICC_TREEVIEW_CLASSES};
    InitCommonControlsEx(&controls);
    const HWND parent = CreateWindowExW(0, L"STATIC", L"", WS_OVERLAPPEDWINDOW, 0, 0, 600, 800,
        nullptr, nullptr, GetModuleHandleW(nullptr), nullptr);
    dsl::theme::Fonts fonts;
    {
        constexpr int count = 60000;
        dsl::Catalog catalog;
        for (int number = 0; number < count; ++number) catalog.items.push_back(record(number));
        dsl::NavigationPane pane;
        require(pane.create(parent, 1, fonts), "The archive tree was not created");
        const auto started = std::chrono::steady_clock::now();
        pane.setCatalog(&catalog);
        const HWND tree = pane.handle();
        require(pane.nodeCount() > count, "Rows are missing from the archive tree");
        require(TreeView_GetCount(tree) < 10, "Rows of closed groups were put in the window");

        pane.selectIndex(count / 2);   // opens the groups above it
        require(pane.selectedIndex() == count / 2, "A row inside a closed group was not selected");
        require(TreeView_GetCount(tree) < 1000, "More than the page of the selected row was put in the window");
        const auto seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
        std::cout << count << " records: " << seconds << " s\n";
        require(seconds < 2, "A large archive blocks the window");

        pane.setFilter(L"record 5999");   // 5999 and 59990 to 59999
        require(pane.nodeCount() == 13, "The search shows the wrong rows");
        require(TreeView_GetCount(tree) == 13, "The matches of a search are not open");
        pane.selectIndex(59990);
        require(pane.selectedIndex() == 59990, "A match was not selected");
        pane.setFilter(L"");

        const auto open = [&](HTREEITEM item) {   // a group by hand
            require(!TreeView_GetChild(tree, item), "A closed group already has rows");
            TreeView_Expand(tree, item, TVE_EXPAND);
            require(TreeView_GetChild(tree, item) != nullptr, "Opening a group did not show its rows");
            return TreeView_GetChild(tree, item);
        };
        const HTREEITEM first = open(open(open(TreeView_GetRoot(tree))));   // the category, its system, its first page
        TreeView_SelectItem(tree, first);
        const int top = pane.selectedIndex();
        TreeView_SelectItem(tree, TreeView_GetNextSibling(tree, first));
        const auto order = dsl::orderedCatalogTree(catalog, dsl::CatalogTreeSort::date).roots;
        require(top == order.at(0) && pane.selectedIndex() == order.at(1), "Rows are out of order");
    }
    DestroyWindow(parent);
}

}  // namespace

int main() {
    try { run(); }
    catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
    return 0;
}
