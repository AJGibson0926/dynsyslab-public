#pragma once
// The two rows of toggles a cluster is drawn with, and three more for what the board shows of the system (docs/architecture/CLUSTER_DRAWING.md): the shape, the probability law along it,
// how many points it gets, and what the mouse does next. The drawing itself is the board's (dynsyslab_viewer/ClusterDrawing.hpp).
#include "dynsyslab_viewer/ClusterDrawing.hpp"
#include "dynsyslab_viewer/PointBoardStructures.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <windows.h>

#include <array>
#include <functional>

namespace dsl::compute {

class ClusterToolStrip {
public:
    struct Events {
        std::function<void(dsl::ClusterTool)> changed;
        std::function<void()> cancel;
        std::function<void()> structures;   // one of the structure toggles was pressed
    };
    bool create(HWND parent, const dsl::theme::Fonts& fonts, int firstId, Events events);   // uses nine ids
    void show(bool visible);
    // Two rows of icons from (x, y); "+ Cluster", the points and the hint fill the first row to `width`, the second is left to its owner.
    void layout(int x, int y, int width, int rowHeight, int rowGap);
    [[nodiscard]] int iconWidth() const;
    bool command(int id, int notification);
    bool draw(const DRAWITEMSTRUCT& item) const;          // these and "+ Cluster", as the bifurcation board's buttons; false: another

    [[nodiscard]] dsl::ClusterTool tool() const noexcept { return tool_; }
    [[nodiscard]] std::size_t points() const;
    // The toggles after the points: equilibria, the separatrices of saddles, and the field of arrows (docs/architecture/PLANE_STRUCTURES.md).
    [[nodiscard]] dsl::PointBoardStructures structures() const noexcept { return {on_[0], on_[1], on_[2]}; }
    [[nodiscard]] bool drawing() const noexcept { return stage_ != dsl::ClusterStage::none; }
    void setStage(dsl::ClusterStage stage);               // of the drawing; none when there is none
    void cancel() { if (drawing()) events_.cancel(); }

private:
    void hint();
    bool drawToggle(const DRAWITEMSTRUCT& item) const;

    HWND parent_{};
    int firstId_{};
    Events events_;
    std::array<HWND, 8> icons_{};
    std::array<HWND, 3> toggles_{};
    std::array<bool, 3> on_{true, true, true};
    HWND caption_{}, points_{}, hint_{}, tips_{};
    dsl::ClusterTool tool_;
    dsl::ClusterStage stage_{dsl::ClusterStage::none};
};

}  // namespace dsl::compute
