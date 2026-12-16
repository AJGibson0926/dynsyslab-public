#include "dynsyslab_viewer/NavigationPane.hpp"

#include <commctrl.h>

#include <algorithm>
#include <cwctype>
#include <functional>
#include <map>
#include <utility>

namespace dsl {
namespace {

std::wstring lowered(std::wstring value) {
    std::transform(value.begin(), value.end(), value.begin(),
                   [](wchar_t item) { return std::towlower(item); });
    return value;
}

// A search opens every match when there are at most this many rows.
constexpr std::size_t kExpandedSearchRows = 2000;
// A longer group is shown as pages of this many rows.
constexpr std::size_t kPageRows = 500;

}  // namespace

NavigationPane::~NavigationPane() {
    if (window_ && IsWindow(window_))
        RemoveWindowSubclass(GetParent(window_), parentMessage, reinterpret_cast<UINT_PTR>(this));
}

LRESULT CALLBACK NavigationPane::parentMessage(HWND window, UINT message, WPARAM wparam, LPARAM lparam,
    UINT_PTR id, DWORD_PTR data) {
    auto& pane = *reinterpret_cast<NavigationPane*>(data);
    if (message == WM_NCDESTROY) RemoveWindowSubclass(window, parentMessage, id);
    if (message == WM_NOTIFY && reinterpret_cast<const NMHDR*>(lparam)->hwndFrom == pane.window_
        && reinterpret_cast<const NMHDR*>(lparam)->code == TVN_ITEMEXPANDINGW) {
        const auto& note = *reinterpret_cast<const NMTREEVIEWW*>(lparam);
        if (note.action & TVE_EXPAND) pane.fill(static_cast<int>(note.itemNew.lParam));
    }
    return DefSubclassProc(window, message, wparam, lparam);
}

int NavigationPane::addNode(int parent, std::wstring label, int index, bool bold) {
    const int node = static_cast<int>(nodes_.size());
    nodes_.push_back({std::move(label), index, parent, bold});
    (parent < 0 ? roots_ : nodes_[static_cast<std::size_t>(parent)].children).push_back(node);
    if (index >= 0) nodeOf_.emplace(index, node);
    return node;
}

void NavigationPane::insertRows(HTREEITEM owner, const std::vector<int>& rows) {
    // Last to first: adding after the last row would walk all the rows before it every time.
    for (auto row = rows.rbegin(); row != rows.rend(); ++row) {
        auto& node = nodes_[static_cast<std::size_t>(*row)];
        TVINSERTSTRUCTW item{};
        item.hParent = owner;
        item.hInsertAfter = TVI_FIRST;
        item.item.mask = TVIF_TEXT | TVIF_PARAM | TVIF_STATE | TVIF_CHILDREN;
        item.item.pszText = node.label.data();
        item.item.lParam = *row;
        item.item.stateMask = TVIS_BOLD;
        item.item.state = node.bold ? TVIS_BOLD : 0;
        item.item.cChildren = node.children.empty() ? 0 : 1;
        node.item = TreeView_InsertItem(window_, &item);
    }
}

void NavigationPane::fill(int row) {
    if (row < 0 || static_cast<std::size_t>(row) >= nodes_.size()) return;
    auto& node = nodes_[static_cast<std::size_t>(row)];
    if (node.filled || !node.item) return;
    node.filled = true;
    insertRows(node.item, node.children);
}

void NavigationPane::addPages() {
    for (std::size_t owner = 0, count = nodes_.size(); owner < count; ++owner) {
        if (nodes_[owner].children.size() <= kPageRows) continue;
        const auto rows = std::exchange(nodes_[owner].children, {});
        for (std::size_t first = 0; first < rows.size(); first += kPageRows) {
            const auto last = std::min(first + kPageRows, rows.size());
            const int page = addNode(static_cast<int>(owner),
                std::to_wstring(first + 1) + L"–" + std::to_wstring(last), -1, false);
            nodes_[static_cast<std::size_t>(page)].children.assign(rows.begin() + first, rows.begin() + last);
            for (std::size_t row = first; row < last; ++row) nodes_[static_cast<std::size_t>(rows[row])].parent = page;
        }
    }
}

void NavigationPane::expandAll(int row) {
    if (nodes_[static_cast<std::size_t>(row)].children.empty()) return;
    expand(row);
    for (const int child : nodes_[static_cast<std::size_t>(row)].children) expandAll(child);
}

void NavigationPane::expand(int row) {
    fill(row);
    TreeView_Expand(window_, nodes_[static_cast<std::size_t>(row)].item, TVE_EXPAND);
}

bool NavigationPane::create(HWND parent, int controlId, const theme::Fonts& fonts) {
    window_ = CreateWindowExW(0, WC_TREEVIEWW, L"", WS_CHILD | WS_VISIBLE |
        WS_TABSTOP |
        WS_CLIPSIBLINGS |
        TVS_HASBUTTONS | TVS_HASLINES | TVS_LINESATROOT | TVS_SHOWSELALWAYS |
        TVS_FULLROWSELECT, 0, 0, 0, 0, parent,
        reinterpret_cast<HMENU>(static_cast<INT_PTR>(controlId)),
        GetModuleHandleW(nullptr), nullptr);
    if (!window_ || !SetWindowSubclass(parent, parentMessage, reinterpret_cast<UINT_PTR>(this),
            reinterpret_cast<DWORD_PTR>(this))) return false;
    theme::styleControl(window_, fonts.body);
    TreeView_SetBkColor(window_, theme::panel);
    TreeView_SetTextColor(window_, theme::text);
    TreeView_SetLineColor(window_, theme::border);
    TreeView_SetItemHeight(window_, theme::scalePixels(parent, 28));
    return true;
}

void NavigationPane::setCatalog(const Catalog* catalog) {
    catalog_ = catalog;
    rebuild();
}

void NavigationPane::setFilter(std::wstring filter) {
    filter_ = lowered(std::move(filter));
    rebuild();
}

void NavigationPane::setSort(CatalogTreeSort sort) {
    if (sort_ == sort) return;
    sort_ = sort;
    rebuild();
}

void NavigationPane::rebuild() {
    if (!window_) return;
    TreeView_DeleteAllItems(window_);
    nodes_.clear();
    roots_.clear();
    nodeOf_.clear();
    if (!catalog_) return;
    const auto orderedTree = orderedCatalogTree(*catalog_, sort_);
    const auto& children = orderedTree.children;
    const auto& roots = orderedTree.roots;

    const auto selfMatches = [&](const CatalogItem& item) {
        std::string text = item.label + " " + item.system + " " + item.category + " " +
            item.role + " " + item.source;
        for (const std::string& tag : item.tags) text += " " + tag;
        for (const auto& property : item.properties)
            text += " " + property.first + " " + property.second;
        return lowered(wide(text)).find(filter_) != std::wstring::npos;
    };
    // For every item: the rows and the records of its subtree that match the search.
    std::vector<int> visibleMembers(catalog_->items.size()), visibleRecords(catalog_->items.size());
    std::function<void(int)> count = [&](int index) {
        const auto at = static_cast<std::size_t>(index);
        const auto& item = catalog_->items[at];
        int members = 0, records = 0;
        for (int child : children[at]) {
            count(child);
            members += visibleMembers[static_cast<std::size_t>(child)];
            records += visibleRecords[static_cast<std::size_t>(child)];
        }
        if (!members && !filter_.empty() && !selfMatches(item)) return;
        visibleMembers[at] = members + 1;
        visibleRecords[at] = records + (item.kind == "presentation_group" ? 0 : 1);
    };
    for (int index : roots) count(index);
    const auto subtreeMatches = [&](int index) { return visibleMembers[static_cast<std::size_t>(index)] > 0; };

    std::map<std::wstring, std::vector<int>> categories;
    for (int index : roots) {
        if (subtreeMatches(index))
            categories[wide(catalog_->items[static_cast<std::size_t>(index)].category)].push_back(index);
    }
    std::vector<int> opened;
    for (const auto& category : categories) {
        int members = 0;
        for (int index : category.second) members += visibleMembers[static_cast<std::size_t>(index)];
        std::wstring label;
        if (category.first == L"Bifurcations") label = category.first;
        else if (category.first == L"Data") {
            int records = 0;
            for (int index : category.second) records += visibleRecords[static_cast<std::size_t>(index)];
            label = L"Data  ·  " + std::to_wstring(records) + L" records";
        } else if (category.first == L"Archived solves") {
            label = category.first + L"  " + std::to_wstring(category.second.size()) +
                (category.second.size() == 1 ? L" batch" : L" batches") + L"  ·  " +
                std::to_wstring(members - static_cast<int>(category.second.size())) +
                L" archived objects";
        } else if (category.first == L"Live Solves") {
            label = category.first;
        } else if (category.first == L"Systems") {
            label = category.first + L"  " + std::to_wstring(category.second.size()) +
                L" physical realizations  ·  " + std::to_wstring(members -
                static_cast<int>(category.second.size())) + L" linked objects";
        } else if (category.first == L"Training data") {
            int datasets = 0;
            for (int index : category.second) {
                const auto found = catalog_->items[static_cast<std::size_t>(index)].properties.find("dataset count");
                if (found != catalog_->items[static_cast<std::size_t>(index)].properties.end())
                    try { datasets += std::stoi(found->second); } catch (...) {}
            }
            label = category.first + L"  " + std::to_wstring(category.second.size()) +
                L" parameter sets  ·  " + std::to_wstring(datasets) + L" datasets";
        } else {
            label = category.first + L"  " + std::to_wstring(category.second.size());
            if (members > static_cast<int>(category.second.size()))
                label += L" models  ·  " + std::to_wstring(members - category.second.size()) + L" variants";
        }
        const int root = addNode(-1, label, -1, true);
        std::function<void(int, int)> addItem = [&](int owner, int index) {
            const CatalogItem& item = catalog_->items[static_cast<std::size_t>(index)];
            std::wstring itemLabel = wide(item.label);
            const auto workflowCount = item.properties.find("workflow object count");
            const auto datasetCount = item.properties.find("dataset count");
            const auto itemCount = item.properties.find("item count");
            if (item.kind == "presentation_group" && itemCount != item.properties.end())
                itemLabel += L"  ·  " + wide(itemCount->second);
            else if (workflowCount != item.properties.end())
                itemLabel += L"  ·  " + wide(workflowCount->second) + L" objects";
            else if (datasetCount != item.properties.end())
                itemLabel += L"  ·  " + wide(datasetCount->second) + L" datasets";
            else if (item.variantCount > 0)
                itemLabel += L"  ·  " + std::to_wstring(item.variantCount) +
                    (item.variantCount == 1 ? L" variant" : L" variants");
            const bool group = item.kind == "presentation_group";
            const int node = addNode(owner, std::move(itemLabel), group ? -1 : index, group || item.primary);
            for (int child : children[static_cast<std::size_t>(index)])
                if (subtreeMatches(child)) addItem(node, child);
        };
        if (category.first == L"Archived solves" || category.first == L"Live Solves" || category.first == L"Bifurcations") {
            for (int index : category.second) addItem(root, index);
            opened.push_back(root);
            continue;
        }
        std::map<std::wstring, std::vector<int>> systems;
        for (int index : category.second) {
            const std::wstring system = wide(catalog_->items[static_cast<std::size_t>(index)].system);
            systems[system.empty() ? L"Other" : system].push_back(index);
        }
        for (const auto& system : systems) {
            int parent = root;
            if (systems.size() > 1 || system.first != L"Other") {
                parent = addNode(root, system.first, -1, true);
            }
            for (int index : system.second) {
                addItem(parent, index);
            }
        }
    }
    addPages();
    insertRows(TVI_ROOT, roots_);
    if (!filter_.empty() && nodes_.size() <= kExpandedSearchRows) {
        for (const int root : roots_) expandAll(root);
    } else for (const int root : opened) expand(root);
}

int NavigationPane::selectedIndex() const {
    if (!window_) return -1;
    const HTREEITEM selected = TreeView_GetSelection(window_);
    if (!selected) return -1;
    TVITEMW item{};
    item.mask = TVIF_PARAM;
    item.hItem = selected;
    TreeView_GetItem(window_, &item);
    const auto node = static_cast<std::size_t>(item.lParam);
    return node < nodes_.size() ? nodes_[node].index : -1;
}

void NavigationPane::selectIndex(int index) {
    if (!window_ || index < 0) return;
    const auto found = nodeOf_.find(index);
    if (found == nodeOf_.end()) return;
    std::vector<int> path;   // the rows above it, which have to be filled from the top
    for (int node = nodes_[static_cast<std::size_t>(found->second)].parent; node >= 0;
         node = nodes_[static_cast<std::size_t>(node)].parent) path.push_back(node);
    for (auto node = path.rbegin(); node != path.rend(); ++node) fill(*node);
    if (const HTREEITEM item = nodes_[static_cast<std::size_t>(found->second)].item) {
        // A job that was just solved shows its systems, clusters and trajectories, as it did in the Solver.
        if (catalog_->items[static_cast<std::size_t>(index)].category == "Live Solves" && nodes_.size() <= kExpandedSearchRows) expandAll(found->second);
        TreeView_SelectItem(window_, item);
        TreeView_EnsureVisible(window_, item);
    }
}

void NavigationPane::resetHorizontalScroll() {
    if (!window_) return;
    SetScrollPos(window_, SB_HORZ, 0, TRUE);
    SendMessageW(window_, WM_HSCROLL, MAKEWPARAM(SB_LEFT, 0), 0);
}

}  // namespace dsl
