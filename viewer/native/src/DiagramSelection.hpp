#pragma once
// Components of a bifurcation diagram picked with the mouse (docs/architecture/DIAGRAM_COMPONENTS.md). A click takes the connected
// component under the pointer, with Ctrl only the piece of it that can be told apart at the present zoom (a branch between two
// flips, a window, an unbroken region); Shift adds and Alt removes. The torus and the Poincare section then show the selected
// ones alone. The graph is the core's (core/AttractorGraph.hpp), computed in the background from the ordinates on screen.
#include "SweepLod.hpp"

#include <dynsyslab/core/AttractorGraph.hpp>

#include <windows.h>
#include <objidl.h>
#include <gdiplus.h>

#include <atomic>
#include <functional>
#include <future>
#include <memory>
#include <optional>
#include <vector>

namespace dsl {

class DiagramSelection {
public:
    // How the diagram is drawn: the axes, the plot's rectangle and a parameter's place on the shown (perhaps logarithmic) axis.
    struct View {
        SweepView axes;
        Gdiplus::RectF plot;
        double period{};
        float scale{1};
        bool logarithmic{};
        std::function<double(double)> shown;
        [[nodiscard]] float x(double parameter) const { return plot.X + float((shown(parameter) - axes.x0) / (axes.x1 - axes.x0)) * plot.Width; }
        [[nodiscard]] float y(double ordinate) const;
    };
    ~DiagramSelection();
    // The data shown now. Its graph is computed when `prepare` first asks for it; a selection carries over to it.
    void setData(std::shared_ptr<const SweepLodData> data, double period);
    void prepare();
    [[nodiscard]] bool busy() const { return task_.valid(); }
    bool poll();                                             // true when the graph has just become ready

    [[nodiscard]] std::optional<std::uint32_t> at(POINT point, const View& view) const;   // the attractor under the pointer
    enum class Change { replace, add, remove };
    void change(std::uint32_t node, bool piece, Change how, const View& view);
    bool clear();
    [[nodiscard]] bool empty() const { return count_ == 0; }
    [[nodiscard]] std::size_t revision() const { return revision_; }   // of the selection
    void draw(Gdiplus::Graphics& g, const View& view);

    // Whether the attractor with these section ordinates belongs to the selection.
    [[nodiscard]] bool contains(double parameter, const std::vector<double>& ordinates) const;
    // The selected attractors at the parameter (or where the diagram has values nearest to it): an ordinate of each, the one nearest
    // to `ordinate` first. Empty: none there.
    [[nodiscard]] std::vector<double> picks(double parameter, double ordinate) const;
    // The cascades a log axis is about, the widest first: those of the selection, or without one there those that end between the two
    // values; of them the outermost tier.
    [[nodiscard]] std::vector<dynsyslab::core::DiagramCascade> cascades(double first, double last) const;
    [[nodiscard]] const dynsyslab::core::AttractorGraph* graph() const { return graph_.get(); }

private:
    using Graph = dynsyslab::core::AttractorGraph;
    [[nodiscard]] std::pair<std::size_t, std::size_t> between(double first, double last) const;   // nodes, by parameter
    [[nodiscard]] double distance(const std::vector<double>& ordinates, const Graph::Node& node) const;
    [[nodiscard]] double wrapped(double difference) const;
    void adopt(std::shared_ptr<const Graph> graph);
    void changed();
    std::shared_ptr<const SweepLodData> data_;
    std::uint64_t signature_{};                              // of the data the graph (or the running task) is for
    double period_{}, spacing_{};                            // spacing: how far apart the diagram's values may be
    std::shared_ptr<const Graph> graph_;
    std::vector<dynsyslab::core::DiagramCascade> cascades_;  // the widest first
    std::future<std::shared_ptr<const Graph>> task_;
    std::shared_ptr<std::atomic<bool>> cancel_;
    std::vector<char> selected_;                             // of the graph's nodes
    std::size_t count_{}, revision_{};
    std::unique_ptr<Gdiplus::Bitmap> picture_;               // the selection as last drawn
    std::vector<double> pictureOf_;
};

}  // namespace dsl
