#pragma once
// The state of one drawing (ClusterDrawing.hpp), without its window: what the pointer does to it and the figures that show it.
#include "PlotFigureDrawing.hpp"
#include "dynsyslab_viewer/ClusterDrawing.hpp"
#include "dynsyslab_viewer/PointGroup.hpp"

#include <optional>

namespace dsl {

class ClusterSketch {
public:
    ClusterSketch(ClusterTool tool, ClusterDrawingEvents events) : tool_(tool), events_(std::move(events)) {}

    [[nodiscard]] ClusterStage stage() const noexcept { return stage_; }
    [[nodiscard]] std::optional<std::size_t> tile() const noexcept { return tile_; }   // the plot drawn in, once the centre is down
    [[nodiscard]] bool tilted() const noexcept { return stage_ == ClusterStage::place || stage_ == ClusterStage::spread; }
    [[nodiscard]] const ClusterDrawingEvents& events() const noexcept { return events_; }
    [[nodiscard]] std::pair<std::size_t, std::size_t> axes() const noexcept { return axes_; }
    [[nodiscard]] const dynsyslab::core::CurveSpecification& curve() const noexcept { return curve_; }

    void setTool(ClusterTool tool);
    // `plot` is the tile's flat plot as it is now. A press returns true when the drawing is complete.
    bool press(POINT pointer, bool align, std::size_t tile, std::pair<std::size_t, std::size_t> axes, const PlotTransform& plot);
    void move(POINT pointer, bool align, const PlotTransform& plot);
    bool wheel(double notches);       // whether it changed the curve
    bool tilt();                      // one frame of the turn into three dimensions; false when it is there

    void addTo(Figure& figure) const;                                  // the flat preview
    // The plane with the density above the curve, in the same frame; `points` are the states already on the board.
    void paint(Gdiplus::Graphics& graphics, const Gdiplus::RectF& card, const PlotTransform& plot, const Figure& frame,
               const PointSet& points, const theme::Fonts& fonts) const;

private:
    void enter(ClusterStage stage);
    void follow(POINT pointer, const PlotTransform& plot);             // the curve's place nearest the pointer, in the tilted plot
    [[nodiscard]] Figure landscape(const PlotTransform& plot, const Figure& frame) const;
    [[nodiscard]] Plot3DCamera camera() const;

    ClusterTool tool_;
    ClusterDrawingEvents events_;
    ClusterStage stage_{ClusterStage::centre};
    std::optional<std::size_t> tile_;
    std::pair<std::size_t, std::size_t> axes_{};
    dynsyslab::core::CurveSpecification curve_;
    bool sized_{};
    int frames_{};
};

}  // namespace dsl
