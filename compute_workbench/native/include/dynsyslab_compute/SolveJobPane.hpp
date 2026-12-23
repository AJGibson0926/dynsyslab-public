#pragma once

#include "dynsyslab_compute/SolveJobModel.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <windows.h>
#include <commctrl.h>

#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

namespace dsl::compute {

constexpr int kSolveTreeId = 5100;
constexpr int kAddBatchId = 5101;
constexpr int kAddSystemId = 5102;
constexpr int kAddClusterId = 5103;
constexpr int kAddTrajectoryId = 5104;
constexpr int kRemoveSolveNodeId = 5105;
constexpr int kSolveJobNameId = 5106;
constexpr int kRemoveBatchId = 5107;         // the notification is its index
constexpr int kBatchTabFirstId = 5120;       // one for each batch, above the tree; then "Batch+" (kAddBatchId)
constexpr std::size_t kBatchTabLimit = 64;

class SolveJobPane {
public:
    bool create(HWND parent, const dsl::theme::Fonts& fonts,
                int campaignCommandId);
    void show(bool visible);
    void layout(int x, int y, int width, int height);
    void reset(const std::string& systemLabel, const std::string& jobJson);
    void loadJobJson(const std::string& jobJson);
    std::string jobJson() const;
    std::string jobName() const;
    std::optional<SolveSystemAddress> selectedSystem() const;
    std::optional<SolveNodeAddress> selectedNode() const;
    std::optional<SolveSystemAddress> firstSystem() const;
    const SolveSystemDraft* system(const SolveSystemAddress& address) const;
    const SolveBatchDraft* batch(std::size_t index) const;
    void updateSystem(const SolveSystemAddress& address, std::string label,
                      std::string jobJson, std::size_t trajectories,
                      std::size_t clusters, std::vector<std::size_t> sizes = {});
    SolveSystemAddress appendBatch(std::string batchLabel,
        std::string systemLabel, std::string jobJson,
        std::size_t trajectories, std::size_t clusters, std::vector<std::size_t> sizes = {});
    bool command(int id);
    void select(const SolveNodeAddress& node);
    // Removes systems that were never chosen from the library, except the selected one.
    void dropUnconfigured();
    // The right-click menu of the tree; sends the chosen command to the parent.
    void showMenu(POINT screen);
    // Of a batch's tab; false when the click was elsewhere.
    bool showBatchMenu(HWND tab, POINT screen);
    void showBatch(std::size_t index);           // its first system is selected
    void removeBatch(std::size_t index);
    void removeSystem(const SolveSystemAddress& address);
    void rememberTray(const SolveSystemAddress& address, bool bifurcations);
    bool batchTabActive(int id) const { return id == kBatchTabFirstId + static_cast<int>(batch_); }
    const std::vector<SolveBatchDraft>& batches() const { return model_.batches(); }
    HWND treeHandle() const { return tree_; }
    bool rebuilding() const { return rebuilding_; }
    void expandTreeItem(HTREEITEM item);

private:
    HWND parent_ = nullptr;
    HWND jobCaption_ = nullptr;
    HWND jobName_ = nullptr;
    HWND tree_ = nullptr;
    HWND addBatch_ = nullptr;
    std::vector<HWND> tabs_;
    HFONT tabFont_ = nullptr;
    std::size_t batch_ = 0;                      // the one the tree shows
    int x_ = 0, y_ = 0, width_ = 0, height_ = 0;
    void updateTabs();
    int campaignCommand_ = 0;
    SolveJobModel model_;
    struct TreeRange {
        SolveSystemAddress system;
        std::optional<std::size_t> cluster;
        std::size_t first{}, end{};
    };
    std::vector<SolveNodeAddress> visibleNodes_;
    std::unordered_map<HTREEITEM, TreeRange> pendingRanges_;
    bool rebuilding_ = false;
    void rebuild(const std::optional<SolveNodeAddress>& selection = std::nullopt);
    HTREEITEM addTreeNode(HTREEITEM parent, HTREEITEM& previous,
        const std::wstring& label, const SolveNodeAddress& address,
        bool bold = false, bool expandable = false);
    HTREEITEM appendTreeRange(HTREEITEM parent, const TreeRange& range,
        const std::optional<SolveNodeAddress>& selection = std::nullopt,
        bool eager = false);
};

}  // namespace dsl::compute
