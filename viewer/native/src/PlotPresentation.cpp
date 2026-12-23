#include "dynsyslab_viewer/SweepFigure.hpp"
#include "dynsyslab_viewer/PlotPresentation.hpp"
#include "dynsyslab_viewer/PlotScale.hpp"
#include "SweepLod.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
namespace dsl {
namespace {
struct Range {
    double low = std::numeric_limits<double>::infinity();
    double high = -std::numeric_limits<double>::infinity();
    void include(double value) {
        if (std::isfinite(value)) { low = std::min(low, value); high = std::max(high, value); }
    }
    void normalize(bool padding = true) {
        if (!std::isfinite(low) || !std::isfinite(high)) { low = -1; high = 1; }
        if (std::abs(high - low) < 1e-14) { low -= 0.5; high += 0.5; }
        const double margin = padding ? (high - low) * 0.045 : 0;
        low -= margin; high += margin;
    }
};
}
bool plotReferenceVisible(const Figure& figure, const Figure::ReferencePoint& reference) {
    if (std::any_of(figure.traces.begin(),figure.traces.end(),
        [](const auto& trace) { return trace.heatmap; })) return false;
    return figure.kind == "phase" || (figure.kind == "three_d" && !reference.equilibrium);
}
namespace { thread_local PlotAnalysisScope* analysis = nullptr; }
PlotAnalysisScope::PlotAnalysisScope(const Figure& value) : figure(&value), previous_(analysis) { analysis = this; }
PlotAnalysisScope::~PlotAnalysisScope() { analysis = previous_; }

std::optional<DetailInset> plotDetailInset(const Figure& figure) {
    if (figure.inset) return figure.inset;
    const bool memo = analysis && analysis->figure == &figure;
    if (memo && analysis->inset) return *analysis->inset;
    auto result = ordinateScale(figure).kind == ValueScaleKind::linear ? automaticDetailInset(figure) : std::nullopt;
    if (memo) analysis->inset = result;
    return result;
}

std::optional<std::pair<double, double>> sharedOrdinate(const Figure& figure, const ValueScale& scale) {
    if (!figure.ordinateLimits) return std::nullopt;
    Range range;
    range.low = scale.forward(figure.ordinateLimits->first); range.high = scale.forward(figure.ordinateLimits->second);
    if (!std::isfinite(range.low) || !std::isfinite(range.high) || range.high < range.low) return std::nullopt;
    range.normalize(!scalesColorValues(figure));  // a map fills its panel
    return std::make_pair(range.low, range.high);
}

std::vector<double> heatmapEdges(const std::vector<double>& c, std::size_t cells) {
    std::vector<double> edges(cells + 1);
    if (cells >= 2 && c.size() == cells) {
        edges.front() = c[0] - 0.5 * (c[1] - c[0]);
        for (std::size_t k = 1; k < cells; ++k) edges[k] = 0.5 * (c[k - 1] + c[k]);
        edges.back() = c[cells - 1] + 0.5 * (c[cells - 1] - c[cells - 2]);
        return edges;
    }
    const double first = c.size() >= 2 ? c.front() : c.size() == 1 ? c[0] - 0.5 * double(cells) : -0.5;
    const double last = c.size() >= 2 ? c.back() : first + double(cells);
    for (std::size_t k = 0; k <= cells; ++k)
        edges[k] = cells ? first + (last - first) * double(k) / double(cells) : first;
    return edges;
}

bool spectrumPanel(const Figure& figure) { return figure.kind == "krom_spectrum" || figure.kind == "spectrum"; }

std::vector<std::size_t> legendTraces(const Figure& figure, bool pointLabels) {
    std::vector<std::size_t> result;
    for (std::size_t i = 0; i < figure.traces.size(); ++i) {
        const auto& trace = figure.traces[i];
        if (!trace.label.empty() && !trace.heatmap && (figure.kind != "krom_spectrum" || trace.role == "parent" || (trace.selected && !pointLabels))) result.push_back(i);
    }
    return result;
}

static AxisLimits computedAxisLimits(const Figure& figure) {
    Range xr, yr;
    if (figure.sweep().sweepData && figure.sweep().sweepData->count) {
        const auto b = figure.sweep().sweepData->bounds;
        xr.include(b.x0); xr.include(b.x1); yr.include(b.y0); yr.include(b.y1);
        xr.normalize(); yr.normalize();
        return {xr.low, xr.high, yr.low, yr.high};
    }
    const auto scale = ordinateScale(figure);
    for (const Trace& trace : figure.traces) {
        if (trace.role.rfind("phase_",0)==0) continue;
        if (trace.heatmap) {
            if (scalesColorValues(figure) || trace.zShape.size() < 2) {  // the figure's domain, filled edge to edge
                for (double value : trace.x) xr.include(value);
                for (double value : trace.y) yr.include(value);
            } else {  // a matrix: whole cells about its sample coordinates
                for (double value : heatmapEdges(trace.x, std::size_t(std::max(0, trace.zShape.back())))) xr.include(value);
                for (double value : heatmapEdges(trace.y, std::size_t(std::max(0, trace.zShape[trace.zShape.size() - 2])))) yr.include(value);
            }
            continue;
        }
        const std::size_t count = std::min(trace.x.size(), trace.y.size());
        for (std::size_t index = 0; index < count; ++index) {
            double x = trace.x[index], y = trace.y[index];
            if (!trace.z.empty() && index < trace.z.size()) {
                x -= 0.32 * trace.z[index];
                y += 0.20 * trace.z[index];
            }
            xr.include(x); yr.include(scale.forward(y));
        }
    }
    for (const auto& point : figure.references) {
        if (!plotReferenceVisible(figure,point) || point.equilibrium) continue;
        if (figure.kind == "phase" || !point.equilibrium) xr.include(point.x);
        yr.include(scale.forward(point.y));
    }
    const bool padding = figure.kind == "krom_spectrum" || !std::any_of(figure.traces.begin(),figure.traces.end(),[](const auto& t) { return t.heatmap; });
    xr.normalize(padding); yr.normalize(padding);
    if (const auto shared = sharedOrdinate(figure, scale))
        return {xr.low, xr.high, scale.inverse(shared->first), scale.inverse(shared->second)};
    // A short off-scale burst moves to the automatic detail inset; the main panel then
    // keeps the meaningful ordinate range (see automaticDetailInset).
    if (!figure.inset && scale.kind == ValueScaleKind::linear)
        if (const auto detail = plotDetailInset(figure); detail && detail->transientWindow)
            return {xr.low, xr.high, detail->mainYMin, detail->mainYMax};
    return {xr.low, xr.high, scale.inverse(yr.low), scale.inverse(yr.high)};
}
AxisLimits automaticAxisLimits(const Figure& figure) {
    const bool memo = analysis && analysis->figure == &figure;
    if (memo && analysis->limits) return *analysis->limits;
    const auto result = computedAxisLimits(figure);
    if (memo) analysis->limits = result;
    return result;
}


bool canDisplayCoordinates(const Figure& figure,const std::string& coordinates) {
    return figure.coordinates==coordinates ||
        (figure.alternateCoordinates&&figure.alternateCoordinates->name==coordinates);
}
void changeDisplayCoordinates(Figure& figure,const std::string& coordinates) {
    if(figure.coordinates==coordinates||!canDisplayCoordinates(figure,coordinates)) return;
    const auto target=*figure.alternateCoordinates;
    Figure::CoordinateAxes previous{figure.coordinates,figure.xLabel,figure.yLabel,
        1/target.xScale,1/target.yScale,1/target.zScale,1/target.timeScale};
    previous.colorLabel = figure.colorLabel;
    previous.zLabel = figure.zLabel;
    const bool scaledColors = figure.kind == "observable_heatmap" || figure.kind == "spectrogram" || figure.kind == "control_spectrogram";
    for(std::size_t i=0;i<figure.traces.size();++i) {
        auto& trace=figure.traces[i]; previous.traceLabels.push_back(trace.label);
        for(auto& x:trace.x) x*=target.xScale;
        for(auto& y:trace.y) y*=target.yScale;
        if(!trace.heatmap || scaledColors) for(auto& z:trace.z) z*=target.zScale;
        if(trace.encoding=="time") for(auto& t:trace.colorValues) t*=target.timeScale;
        if (trace.colorLimits && scaledColors)
            trace.colorLimits=std::make_pair(trace.colorLimits->first*target.zScale,trace.colorLimits->second*target.zScale);
        if(i<target.traceLabels.size()) trace.label=target.traceLabels[i];
    }
    for(auto& point:figure.references) { point.x*=target.xScale;point.y*=target.yScale; }
    if(figure.inset) {
        figure.inset->xMin*=target.xScale;figure.inset->xMax*=target.xScale;
        figure.inset->yMin*=target.yScale;figure.inset->yMax*=target.yScale;
        figure.inset->mainYMin*=target.yScale;figure.inset->mainYMax*=target.yScale;
        figure.inset->linearThreshold*=std::abs(target.yScale);
    }
    const auto scaled=[](std::optional<std::pair<double,double>>& range,double scale) {
        if(range) range=std::minmax({range->first*scale,range->second*scale});
    };
    scaled(figure.focusX,target.xScale); scaled(figure.ordinateLimits,target.yScale);
    for(auto& span:figure.spans) { span.start*=target.xScale; span.stop*=target.xScale; }
    if(figure.rightAxis) {  // right-hand values keep their own units: value = (plotted - offset) / scale
        figure.rightAxis->scale*=target.yScale; figure.rightAxis->offset*=target.yScale;
        scaled(figure.rightAxis->leftBand,target.yScale); scaled(figure.rightAxis->rightBand,target.yScale);
    }
    if (figure.title == figure.yLabel + " versus time")
        figure.title = target.yLabel + " versus time";
    figure.xLabel=target.xLabel;figure.yLabel=target.yLabel;
    if (!target.zLabel.empty()) figure.zLabel=target.zLabel;
    figure.coordinates=coordinates;
    if (!target.colorLabel.empty()) figure.colorLabel = target.colorLabel;
    else if (figure.kind == "phase" && !figure.colorLabel.empty())
        figure.colorLabel = coordinates == "dimensionless" ? "\\tau" : "t\\; (s)";
    figure.alternateCoordinates=previous;
}
}
