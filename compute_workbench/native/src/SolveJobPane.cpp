#include "dynsyslab_compute/SolveJobPane.hpp"

#include "dynsyslab_compute/PanelCommon.hpp"
#include "dynsyslab_viewer/Json.hpp"
#include "dynsyslab_viewer/Model.hpp"
#include <dynsyslab/workflow/CurveCluster.hpp>

#include <commctrl.h>

#include <algorithm>
#include <limits>
#include <stdexcept>

namespace dsl::compute {
namespace {

HTREEITEM insertNode(HWND tree, HTREEITEM parent, const std::wstring& label,
                     LPARAM data, bool bold, HTREEITEM after, bool expandable = false) {
    TVINSERTSTRUCTW item{};
    item.hParent = parent;
    item.hInsertAfter = after;
    item.item.mask = TVIF_TEXT | TVIF_PARAM | TVIF_STATE;
    if (expandable) {
        item.item.mask |= TVIF_CHILDREN;
        item.item.cChildren = 1;
    }
    item.item.pszText = const_cast<wchar_t*>(label.c_str());
    item.item.lParam = data;
    item.item.stateMask = TVIS_BOLD;
    item.item.state = bold ? TVIS_BOLD : 0;
    return TreeView_InsertItem(tree, &item);
}

bool sameNode(const SolveNodeAddress& left, const SolveNodeAddress& right) {
    return left.kind == right.kind && left.batch == right.batch
        && left.system == right.system && left.cluster == right.cluster
        && left.trajectory == right.trajectory;
}

std::size_t count(const dsl::json::Value& value, const char* key) {
    return static_cast<std::size_t>(std::max(1.0, value.at(key).number(1.0)));
}

std::wstring counted(std::size_t n, const std::wstring& one, const std::wstring& many = {}) {
    return std::to_wstring(n) + L" " + (n == 1 ? one : many.empty() ? one + L"s" : many);
}
}  // namespace

bool SolveJobPane::create(HWND parent, const dsl::theme::Fonts& fonts,
                          int campaignCommandId) {
    parent_ = parent;
    jobCaption_ = makeLabel(parent, L"Job name", fonts.caption);
    jobName_ = makeEdit(parent, kSolveJobNameId, L"New Job", fonts.body);
    tree_ = CreateWindowExW(0, WC_TREEVIEWW, L"", WS_CHILD | WS_VISIBLE
        | TVS_HASBUTTONS | TVS_HASLINES | TVS_LINESATROOT | TVS_SHOWSELALWAYS
        | TVS_FULLROWSELECT, 0, 0, 0, 0, parent,
        reinterpret_cast<HMENU>(static_cast<INT_PTR>(kSolveTreeId)),
        GetModuleHandleW(nullptr), nullptr);
    campaignCommand_ = campaignCommandId;
    tabFont_ = fonts.body;
    addBatch_ = makeButton(parent, kAddBatchId, L"Batch+", fonts.body);
    if (!tree_ || !addBatch_) return false;
    dsl::theme::styleControl(tree_, fonts.body);
    TreeView_SetBkColor(tree_, dsl::theme::panel);
    TreeView_SetTextColor(tree_, dsl::theme::text);
    TreeView_SetLineColor(tree_, dsl::theme::border);
    return true;
}

void SolveJobPane::show(bool visible) {
    const int command = visible ? SW_SHOW : SW_HIDE;
    for (HWND window : {jobCaption_, jobName_, tree_, addBatch_})
        ShowWindow(window, command);
    for (HWND tab : tabs_) ShowWindow(tab, command);
}

void SolveJobPane::layout(int x, int y, int width, int height) {
    x_ = x; y_ = y; width_ = width; height_ = height;
    const int gap = scalePixels(parent_, 6);
    const int captionHeight = scalePixels(parent_, 15);
    const int editHeight = scalePixels(parent_, 27);
    MoveWindow(jobCaption_, x, y, width, captionHeight, TRUE);
    MoveWindow(jobName_, x, y + captionHeight, width, editHeight, TRUE);
    // The batches' tabs and "Batch+", in as many rows as they need.
    const int tall = scalePixels(parent_, 28), space = scalePixels(parent_, 2), add = scalePixels(parent_, 66), least = scalePixels(parent_, 36);
    const int room = std::max(1, width - add), count = static_cast<int>(tabs_.size());
    const int perRow = std::max(1, room / (least + space)), rows = std::max(1, (count + perRow - 1) / perRow);
    const int wide = std::clamp(room / std::max(1, std::min(count, perRow)) - space, least, scalePixels(parent_, 84));
    int treeY = y + captionHeight + editHeight + gap;
    for (int k = 0; k < count; ++k) {
        const auto label = dsl::wide(model_.batches()[static_cast<std::size_t>(k)].label);
        const auto text = wide < scalePixels(parent_, 64) && label.rfind(L"Batch ", 0) == 0 ? label.substr(6) : label;
        if (windowText(tabs_[k]) != text) SetWindowTextW(tabs_[k], text.c_str());
        MoveWindow(tabs_[k], x + k % perRow * (wide + space), treeY + k / perRow * tall, wide, tall, TRUE);
    }
    MoveWindow(addBatch_, x + std::min(count, perRow) * (wide + space), treeY, add, tall, TRUE);
    treeY += rows * tall;
    MoveWindow(tree_, x, treeY, width, std::max(scalePixels(parent_, 60), y + height - treeY), TRUE);
}

void SolveJobPane::select(const SolveNodeAddress& node) {
    const auto current = selectedNode();
    if (!current || !sameNode(*current, node)) rebuild(node);
}

// A tab for each batch, and the one shown in front.
void SolveJobPane::updateTabs() {
    const auto wanted = std::min(model_.batches().size(), kBatchTabLimit);
    const bool visible = (GetWindowLongPtrW(tree_, GWL_STYLE) & WS_VISIBLE) != 0;
    while (tabs_.size() > wanted) { DestroyWindow(tabs_.back()); tabs_.pop_back(); }
    while (tabs_.size() < wanted) {
        tabs_.push_back(makeButton(parent_, kBatchTabFirstId + static_cast<int>(tabs_.size()), L"", tabFont_));
        ShowWindow(tabs_.back(), visible ? SW_SHOWNA : SW_HIDE);
    }
    if (width_) layout(x_, y_, width_, height_);
    for (HWND tab : tabs_) InvalidateRect(tab, nullptr, FALSE);
}

void SolveJobPane::showBatch(std::size_t index) {
    if (index < model_.batches().size()) rebuild(SolveNodeAddress{SolveNodeKind::system, index, 0, 0, 0});
}

bool SolveJobPane::showBatchMenu(HWND tab, POINT screen) {
    const auto found = std::find(tabs_.begin(), tabs_.end(), tab);
    if (found == tabs_.end()) return false;
    const auto index = static_cast<std::size_t>(found - tabs_.begin());
    const HMENU menu = CreatePopupMenu();
    AppendMenuW(menu, MF_STRING | (model_.batches().size() > 1 ? 0 : MF_GRAYED), 1, L"Remove batch");
    const int chosen = TrackPopupMenu(menu, TPM_RETURNCMD | TPM_NONOTIFY, screen.x, screen.y, 0, parent_, nullptr);
    DestroyMenu(menu);
    if (chosen) SendMessageW(parent_, WM_COMMAND, MAKEWPARAM(kRemoveBatchId, index), 0);
    return true;
}

void SolveJobPane::removeBatch(std::size_t index) {
    if (!model_.remove({SolveNodeKind::batch, index, 0, 0, 0})) return;
    if (batch_ > index) --batch_;
    rebuild();
}

// The one shown stays; when it is the one removed, the next takes its place, or the one before it.
void SolveJobPane::removeSystem(const SolveSystemAddress& address) {
    auto shown = selectedNode();
    if (!model_.remove({SolveNodeKind::system, address.batch, address.system, 0, 0})) return;
    if (shown && shown->kind != SolveNodeKind::batch && shown->batch == address.batch && shown->system >= address.system) {
        const auto left = model_.batches()[address.batch].systems.size();
        if (shown->system > address.system) --shown->system;
        else shown = SolveNodeAddress{SolveNodeKind::system, address.batch, std::min(address.system, left ? left - 1 : 0), 0, 0};
    }
    rebuild(shown);
}

void SolveJobPane::rememberTray(const SolveSystemAddress& address, bool bifurcations) {
    if (auto* draft = model_.system(address)) draft->bifurcations = bifurcations;
}

// Systems never chosen go, and a batch left without any.
void SolveJobPane::dropUnconfigured() {
    auto selected = selectedNode();
    auto& batches = model_.batches();
    bool changed = false;
    for (std::size_t b = 0; b < batches.size(); ++b)
        for (std::size_t s = batches[b].systems.size(); s-- > 0;) {
            const bool own = selected && selected->kind != SolveNodeKind::batch && selected->batch == b && selected->system == s;
            if (own || !batches[b].systems[s].jobJson.empty()) continue;
            batches[b].systems.erase(batches[b].systems.begin() + static_cast<std::ptrdiff_t>(s));
            if (selected && selected->kind != SolveNodeKind::batch && selected->batch == b && selected->system > s) --selected->system;
            changed = true;
        }
    for (std::size_t b = batches.size(); b-- > 0 && batches.size() > 1;) {
        if (!batches[b].systems.empty() || (selected && selected->batch == b)) continue;
        batches.erase(batches.begin() + static_cast<std::ptrdiff_t>(b));
        if (selected && selected->batch > b) --selected->batch;
        changed = true;
    }
    if (changed) rebuild(selected);
}

void SolveJobPane::showMenu(POINT screen) {
    TVHITTESTINFO hit{};
    hit.pt = screen;
    ScreenToClient(tree_, &hit.pt);
    if (const auto item = TreeView_HitTest(tree_, &hit)) TreeView_SelectItem(tree_, item);
    const HMENU menu = CreatePopupMenu();
    AppendMenuW(menu, MF_STRING | (selectedSystem() ? 0 : MF_GRAYED), kAddTrajectoryId, L"Add trajectory");
    AppendMenuW(menu, MF_STRING | (selectedNode() ? 0 : MF_GRAYED), kRemoveSolveNodeId, L"Remove\tDel");
    AppendMenuW(menu, MF_SEPARATOR, 0, nullptr);
    AppendMenuW(menu, MF_STRING | (selectedSystem() ? 0 : MF_GRAYED), static_cast<UINT_PTR>(campaignCommand_), L"Build campaign…");
    const int chosen = TrackPopupMenu(menu, TPM_RETURNCMD | TPM_NONOTIFY, screen.x, screen.y, 0, parent_, nullptr);
    DestroyMenu(menu);
    if (chosen) SendMessageW(parent_, WM_COMMAND, MAKEWPARAM(chosen, BN_CLICKED), 0);
}

void SolveJobPane::reset(const std::string& systemLabel, const std::string& jobJson) {
    model_.reset(systemLabel, jobJson);
    SetWindowTextW(jobName_, L"New Job");
    rebuild(SolveNodeAddress{SolveNodeKind::system, 0, 0, 0, 0});
}

std::string SolveJobPane::jobName() const { return utf8Text(jobName_); }

const SolveSystemDraft* SolveJobPane::system(const SolveSystemAddress& address) const {
    return model_.system(address);
}

const SolveBatchDraft* SolveJobPane::batch(std::size_t index) const {
    return model_.batch(index);
}

std::optional<SolveSystemAddress> SolveJobPane::firstSystem() const {
    return model_.firstSystem();
}

void SolveJobPane::updateSystem(const SolveSystemAddress& address, std::string label,
                                std::string jobJson, std::size_t trajectories,
                                std::size_t clusters, std::vector<std::size_t> sizes) {
    auto* draft = model_.system(address);
    if (!draft) return;
    trajectories = std::max<std::size_t>(1, trajectories);
    clusters = std::clamp<std::size_t>(clusters, 1, trajectories);
    const bool hierarchyChanged = draft->label != label || draft->jobJson.empty() != jobJson.empty()
        || draft->trajectories != trajectories || draft->clusters != clusters || draft->sizes != sizes;
    draft->label = std::move(label);
    draft->jobJson = std::move(jobJson);
    draft->trajectories = trajectories;
    draft->clusters = clusters;
    draft->sizes = std::move(sizes);
    if (hierarchyChanged) rebuild(selectedNode());
}

SolveSystemAddress SolveJobPane::appendBatch(std::string batchLabel,
    std::string systemLabel, std::string jobJson,
    std::size_t trajectories, std::size_t clusters, std::vector<std::size_t> sizes) {
    const std::size_t batch = model_.addBatch();
    model_.batches()[batch].label = std::move(batchLabel);
    const auto address = model_.addSystem(batch, std::move(systemLabel));
    auto* draft = model_.system(address);
    draft->jobJson = std::move(jobJson);
    draft->trajectories = std::max<std::size_t>(1, trajectories);
    draft->clusters = std::clamp<std::size_t>(clusters, 1, draft->trajectories);
    draft->sizes = std::move(sizes);
    rebuild(SolveNodeAddress{SolveNodeKind::system, address.batch,
        address.system, 0, 0});
    return address;
}

HTREEITEM SolveJobPane::addTreeNode(HTREEITEM parent, HTREEITEM& previous,
    const std::wstring& label, const SolveNodeAddress& address, bool bold,
    bool expandable) {
    visibleNodes_.push_back(address);
    HTREEITEM item = insertNode(tree_, parent, label,
        static_cast<LPARAM>(visibleNodes_.size()), bold, previous, expandable);
    if (item) previous = item;
    return item;
}

namespace {

constexpr std::size_t kTreePageSize = 96;

}  // namespace

HTREEITEM SolveJobPane::appendTreeRange(HTREEITEM parent, const TreeRange& range,
    const std::optional<SolveNodeAddress>& selection, bool eager) {
    const auto* draft = model_.system(range.system);
    if (!draft) return nullptr;
    const auto selectedIndex = [&]() -> std::optional<std::size_t> {
        if (!selection || selection->batch != range.system.batch
            || selection->system != range.system.system) return {};
        if (range.cluster) {
            if (selection->kind == SolveNodeKind::trajectory
                && selection->cluster == *range.cluster) return selection->trajectory;
        } else if (selection->kind == SolveNodeKind::cluster
            || selection->kind == SolveNodeKind::trajectory) return selection->cluster;
        return {};
    }();
    HTREEITEM selected = nullptr, previous = TVI_FIRST;
    std::size_t pageSize = 1;
    const auto count = range.end - range.first;
    if (!count) return nullptr;
    while (1 + (count - 1) / pageSize > kTreePageSize) pageSize *= kTreePageSize;
    for (std::size_t index = range.first; index < range.end;) {
        const auto end = index + std::min(pageSize, range.end - index);
        const auto matching = selectedIndex && *selectedIndex >= index && *selectedIndex < end;
        if (pageSize > 1) {
            const auto label = std::wstring(range.cluster ? L"Trajectories " : L"Clusters ")
                + std::to_wstring(index + 1) + L"–" + std::to_wstring(end);
            const auto item = insertNode(tree_, parent, label, 0, false, previous, true);
            if (item) {
                previous = item;
                const TreeRange page{range.system, range.cluster, index, end};
                if (matching) {
                    selected = appendTreeRange(item, page, selection, eager);
                    TreeView_Expand(tree_, item, TVE_EXPAND);
                } else pendingRanges_.emplace(item, page);
            }
        } else if (range.cluster) {
            const auto item = addTreeNode(parent, previous, L"Trajectory " + std::to_wstring(index + 1),
                {SolveNodeKind::trajectory, range.system.batch, range.system.system, *range.cluster, index});
            if (matching) selected = item;
        } else {
            const auto first = firstClusterTrajectory(*draft, index);
            const auto last = firstClusterTrajectory(*draft, index + 1);
            const auto item = addTreeNode(parent, previous,
                L"Cluster " + std::to_wstring(index + 1) + L"  ·  "
                    + counted(last - first, L"trajectory", L"trajectories"),
                {SolveNodeKind::cluster, range.system.batch, range.system.system, index, 0}, false, true);
            if (item) {
                const TreeRange trajectories{range.system, index, first, last};
                if (eager || (matching && selection->kind == SolveNodeKind::trajectory)) {
                    const auto descendant = appendTreeRange(item, trajectories, selection, eager);
                    if (descendant) selected = descendant;
                    TreeView_Expand(tree_, item, TVE_EXPAND);
                } else pendingRanges_.emplace(item, trajectories);
                if (matching && selection->kind == SolveNodeKind::cluster) selected = item;
            }
        }
        index = end;
    }
    return selected;
}

void SolveJobPane::expandTreeItem(HTREEITEM item) {
    const auto found = pendingRanges_.find(item);
    if (found == pendingRanges_.end()) return;
    const TreeRange range = found->second;
    pendingRanges_.erase(found);
    appendTreeRange(item, range);
}

// A system that has not been chosen yet is one line: its clusters and trajectories follow the choice.
void SolveJobPane::rebuild(const std::optional<SolveNodeAddress>& selection) {
    rebuilding_ = true;
    const bool visible = (GetWindowLongPtrW(tree_, GWL_STYLE) & WS_VISIBLE) != 0;
    if (visible) SendMessageW(tree_, WM_SETREDRAW, FALSE, 0);
    TreeView_DeleteAllItems(tree_);
    visibleNodes_.clear();
    pendingRanges_.clear();
    HTREEITEM selectedItem = nullptr, firstSystem = nullptr, previousSystem = TVI_FIRST;
    if (selection) batch_ = selection->batch;
    batch_ = std::min(batch_, model_.batches().empty() ? 0 : model_.batches().size() - 1);
    if (model_.batches().empty() || model_.batches()[batch_].systems.empty()) (void)model_.addSystem(batch_);   // there is always one to choose
    const auto& batch = model_.batches()[batch_];
    for (std::size_t systemIndex = 0; systemIndex < batch.systems.size(); ++systemIndex) {
        const auto& system = batch.systems[systemIndex];
        const SolveNodeAddress systemAddress{SolveNodeKind::system, batch_, systemIndex, 0, 0};
        const bool chosen = !system.jobJson.empty();   // clusters and trajectories belong to a chosen system
        const auto systemItem = addTreeNode(TVI_ROOT, previousSystem,
            dsl::wide(system.label) + (chosen ? L"  ·  " + counted(system.clusters, L"cluster")
                + L"  ·  " + counted(system.trajectories, L"trajectory", L"trajectories") : std::wstring{}),
            systemAddress, true);
        if (!firstSystem) firstSystem = systemItem;
        if (selection && sameNode(*selection, systemAddress)) selectedItem = systemItem;
        if (!chosen) continue;
        const bool eager = system.trajectories <= kTreePageSize;
        const auto descendant = appendTreeRange(systemItem,
            {{batch_, systemIndex}, std::nullopt, 0, system.clusters}, selection, eager);
        if (descendant) selectedItem = descendant;
        TreeView_Expand(tree_, systemItem, TVE_EXPAND);
    }
    if (!selectedItem) selectedItem = firstSystem ? firstSystem : TreeView_GetRoot(tree_);
    if (selectedItem) TreeView_SelectItem(tree_, selectedItem);
    if (visible) {
        SendMessageW(tree_, WM_SETREDRAW, TRUE, 0);
        RedrawWindow(tree_, nullptr, nullptr, RDW_INVALIDATE | RDW_FRAME | RDW_ALLCHILDREN);
    }
    rebuilding_ = false;
    updateTabs();
}

std::optional<SolveNodeAddress> SolveJobPane::selectedNode() const {
    const HTREEITEM item = TreeView_GetSelection(tree_);
    if (!item) return std::nullopt;
    TVITEMW value{}; value.mask = TVIF_PARAM; value.hItem = item;
    if (!TreeView_GetItem(tree_, &value) || value.lParam <= 0
        || static_cast<std::size_t>(value.lParam) > visibleNodes_.size()) return std::nullopt;
    return visibleNodes_[static_cast<std::size_t>(value.lParam - 1)];
}

std::optional<SolveSystemAddress> SolveJobPane::selectedSystem() const {
    const auto node = selectedNode();
    return node ? model_.owningSystem(*node) : std::nullopt;
}

bool SolveJobPane::command(int id) {
    if (id == kAddBatchId) {
        const auto address = model_.addSystem(model_.addBatch());
        rebuild(SolveNodeAddress{SolveNodeKind::system, address.batch, address.system, 0, 0});
        dropUnconfigured();                      // one new batch at a time
        return true;
    }
    if (id == kAddSystemId) {
        const auto address = model_.addSystem(batch_);
        rebuild(SolveNodeAddress{SolveNodeKind::system, address.batch, address.system, 0, 0});
        return true;
    }
    const auto systemAddress = selectedSystem();
    if (id == kAddClusterId && systemAddress && model_.addCluster(*systemAddress)) {
        const auto* draft = model_.system(*systemAddress);
        rebuild(SolveNodeAddress{SolveNodeKind::cluster, systemAddress->batch,
            systemAddress->system, draft->clusters - 1, 0});
        return true;
    }
    const auto chosen = selectedNode();
    const std::size_t into = chosen && (chosen->kind == SolveNodeKind::cluster || chosen->kind == SolveNodeKind::trajectory)
        ? chosen->cluster : std::numeric_limits<std::size_t>::max();
    if (id == kAddTrajectoryId && systemAddress && model_.addTrajectory(*systemAddress, into)) {
        const auto* draft = model_.system(*systemAddress);
        const std::size_t trajectory = draft->sizes.empty() ? draft->trajectories - 1
            : firstClusterTrajectory(*draft, std::min(into, draft->clusters - 1) + 1) - 1;
        const std::size_t cluster = clusterOfTrajectory(*draft, trajectory);
        rebuild(SolveNodeAddress{SolveNodeKind::trajectory, systemAddress->batch,
            systemAddress->system, cluster, trajectory});
        return true;
    }
    if (id == kRemoveSolveNodeId) {
        const auto node = selectedNode();
        if (node && model_.remove(*node)) { rebuild(); return true; }
    }
    return false;
}

namespace {
std::vector<std::size_t> ownSizes(const dsl::json::Value& initial) {
    return initial.at("cluster_sizes").array().empty() ? std::vector<std::size_t>{}
        : dynsyslab::workflow::clusterSizes(initial, std::size_t(std::max(1.0, initial.at("count").number(1))));
}
}  // namespace

void SolveJobPane::loadJobJson(const std::string& jobJson) {
    const auto root = dsl::json::parse(jobJson);
    const std::string kind = root.at("kind").string();
    model_.batches().clear();
    SetWindowTextW(jobName_, dsl::wide(root.at("label").string("New Job")).c_str());
    if (kind == "solve") {
        SolveBatchDraft batch{"Batch 1", {}};
        const auto& initial = root.at("initial_conditions");
        batch.systems.push_back({root.at("ui_system_label").string(
            root.at("system").at("name").string("System")), jobJson,
            count(initial, "count"), count(initial, "clusters"), ownSizes(initial)});
        model_.batches().push_back(std::move(batch));
    } else if (kind == "solve_set") {
        for (const auto& batchValue : root.at("batches").array()) {
            SolveBatchDraft batch;
            batch.label = batchValue.at("label").string(
                "Batch " + std::to_string(model_.batches().size() + 1));
            for (const auto& child : batchValue.at("systems").array()) {
                const auto& initial = child.at("initial_conditions");
                batch.systems.push_back({child.at("ui_system_label").string(
                    child.at("system").at("name").string("System")),
                    dsl::json::dump(child), count(initial, "count"),
                    count(initial, "clusters"), ownSizes(initial)});
            }
            model_.batches().push_back(std::move(batch));
        }
    } else throw std::invalid_argument("Solver tree requires a solve or solve_set job");
    if (model_.batches().empty()) model_.batches().push_back({"Batch 1", {}});
    batch_ = 0;
    rebuild();
}

std::string SolveJobPane::jobJson() const {
    dsl::json::Value::Object root;
    root["schema"] = "dynsyslab.compute-job/v1";
    root["kind"] = "solve_set";
    root["label"] = jobName().empty() ? "New Job" : jobName();
    dsl::json::Value::Array batches;
    for (const auto& batch : model_.batches()) {
        dsl::json::Value::Object encoded;
        encoded["label"] = batch.label;
        dsl::json::Value::Array systems;
        for (const auto& draft : batch.systems) {
            if (draft.jobJson.empty()) continue;   // still being chosen
            auto child = dsl::json::parse(draft.jobJson);
            child.at("schema") = "dynsyslab.compute-job/v1";
            child.at("kind") = "solve";
            child.at("label") = jobName() + " / " + batch.label + " / " + draft.label;
            child.at("ui_system_label") = draft.label;
            child.at("initial_conditions").at("count") = static_cast<double>(draft.trajectories);
            child.at("initial_conditions").at("clusters") = static_cast<double>(draft.clusters);
            if (draft.sizes.empty()) child.at("initial_conditions").object().erase("cluster_sizes");
            systems.push_back(std::move(child));
        }
        if (systems.empty()) continue;
        encoded["systems"] = dsl::json::Value(std::move(systems));
        batches.emplace_back(std::move(encoded));
    }
    if (batches.empty()) throw std::invalid_argument("Choose a system before planning");
    root["batches"] = dsl::json::Value(std::move(batches));
    return dsl::json::dump(dsl::json::Value(std::move(root)));
}

}  // namespace dsl::compute
