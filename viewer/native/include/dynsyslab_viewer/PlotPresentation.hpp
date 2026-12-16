#pragma once
#include "Model.hpp"
#include "PlotScale.hpp"
namespace dsl {
struct AxisLimits { double xMin = -1, xMax = 1, yMin = -1, yMax = 1; };
struct PhaseSpaceDomain {
    AxisLimits bounds;
    std::string coordinates;
    bool operator==(const PhaseSpaceDomain& other) const {
        return coordinates == other.coordinates && bounds.xMin == other.bounds.xMin
            && bounds.xMax == other.bounds.xMax && bounds.yMin == other.bounds.yMin
            && bounds.yMax == other.bounds.yMax;
    }
    bool operator!=(const PhaseSpaceDomain& other) const { return !(*this == other); }
};
bool plotReferenceVisible(const Figure& figure, const Figure::ReferencePoint& reference);
AxisLimits automaticAxisLimits(const Figure& figure);
// The figure's shared ordinate (Figure::ordinateLimits) with its margin, in plotted (value-scale)
// coordinates; nothing when there is none or the scale cannot show it.
std::optional<std::pair<double, double>> sharedOrdinate(const Figure& figure, const ValueScale& scale);
// The figure's detail inset: its own, or the automatic one of a linear time panel.
std::optional<DetailInset> plotDetailInset(const Figure& figure);
// While in scope, the automatic limits and detail inset of this (unchanging) figure are computed once.
class PlotAnalysisScope {
public:
    explicit PlotAnalysisScope(const Figure& figure);
    ~PlotAnalysisScope();
    PlotAnalysisScope(const PlotAnalysisScope&) = delete;
    PlotAnalysisScope& operator=(const PlotAnalysisScope&) = delete;
    const Figure* figure;
    std::optional<AxisLimits> limits;
    std::optional<std::optional<DetailInset>> inset;
private:
    PlotAnalysisScope* previous_;
};
// Cell boundaries of a heat-map axis: midway between its sample coordinates (half a cell beyond the
// first and last). Coordinates that do not match the cell count span the cells evenly.
std::vector<double> heatmapEdges(const std::vector<double>& coordinates, std::size_t cells);
// The traces a legend names, in order (an eigenvalue plot names its selected modes).
// `pointLabels`: the renderer writes annotations, so a K-ROM's selected modes are named at their points, not in the legend.
std::vector<std::size_t> legendTraces(const Figure& figure, bool pointLabels = true);

bool canDisplayCoordinates(const Figure&,const std::string& coordinates);
void changeDisplayCoordinates(Figure&,const std::string& coordinates);
}
