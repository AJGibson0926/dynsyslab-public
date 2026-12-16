#include "dynsyslab_viewer/ViewerSession.hpp"
#include "dynsyslab_viewer/MathText.hpp"
#include "dynsyslab_viewer/PlotPresentation.hpp"
#include "dynsyslab_viewer/PlotScale.hpp"
#include "dynsyslab_viewer/Plot3D.hpp"
#include "PlotSeries.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
namespace dsl {
namespace {
using Value = json::Value;
Value strings(const std::vector<std::string>& values) {
    Value::Array result; for (const auto& value : values) result.emplace_back(value);
    return result;
}
Value numbers(const std::vector<double>& values) {
    Value::Array result; result.reserve(values.size());
    for (const auto value : values) result.push_back(std::isfinite(value) ? Value(value) : Value());
    return result;
}
Value range(const std::vector<double>& values) {
    double low = std::numeric_limits<double>::infinity(), high = -low;
    for (const auto value : values) if (std::isfinite(value)) {
        low = std::min(low, value); high = std::max(high, value);
    }
    return std::isfinite(low) ? numbers({low, high}) : Value();
}
Value figureValue(const Figure& figure, bool samples) {
    Value::Object result{{"kind",figure.kind},{"title",scientificMathLabel(figure.title)},
        {"x_label",scientificMathLabel(figure.xLabel)},{"y_label",scientificMathLabel(figure.yLabel)},
        {"coordinates",figure.coordinates},{"square",figure.square},{"color_label",figure.colorLabel},
        {"z_label",scientificMathLabel(figure.zLabel)},
        {"title_color",figure.titleColor},
        {"dashboard_page",static_cast<double>(figure.dashboardPage)},
        {"grid_span",static_cast<double>(figure.gridSpan)},{"row_span",static_cast<double>(figure.rowSpan)}};
    if (figure.focusX) result["focus_x"] = numbers({figure.focusX->first, figure.focusX->second});
    if (figure.focusY) result["focus_y"] = numbers({figure.focusY->first, figure.focusY->second});
    if (!figure.caption.empty()) result["caption"] = scientificMathLabel(figure.caption);
    if (!figure.identity.empty()) result["identity"] = figure.identity;
    if (!figure.legendPlacement.empty()) result["legend"] = figure.legendPlacement;
    if (figure.legendColumns > 0) result["legend_columns"] = static_cast<double>(figure.legendColumns);
    if (!figure.legends.empty()) {
        Value::Array legends;
        for (const auto& spec : figure.legends) {
            Value::Array entries;
            for (const auto e : spec.entries) entries.emplace_back(static_cast<double>(e));
            legends.emplace_back(Value::Object{{"placement", spec.placement}, {"entries", std::move(entries)}, {"wrap", spec.wrap}});
        }
        result["legends"] = std::move(legends);
    }
    if (figure.integerXTicks) result["integer_x_ticks"] = true;
    if (figure.gridRow >= 0) result["grid_cell"] = numbers({double(figure.gridRow), double(figure.gridColumn)});
    if (!figure.yColor.empty()) result["y_color"] = figure.yColor;
    if (figure.rightAxis) {
        const auto& axis = *figure.rightAxis;
        Value::Object right{{"label",axis.label},{"scale",axis.scale},{"offset",axis.offset}};
        if (axis.leftBand) right["left_band"] = numbers({axis.leftBand->first, axis.leftBand->second});
        if (axis.rightBand) right["right_band"] = numbers({axis.rightBand->first, axis.rightBand->second});
        if (!axis.color.empty()) right["color"] = axis.color;
        result["right_axis"] = std::move(right);
    }
    if (!figure.table.empty()) {
        Value::Array rows;
        for (const auto& [name, value] : figure.table) rows.push_back(strings({name, value}));
        result["table"] = std::move(rows);
    }
    if (!figure.automaticInset) result["automatic_inset"] = false;
    if (figure.ordinateLimits) result["ordinate_limits"] = numbers({figure.ordinateLimits->first, figure.ordinateLimits->second});
    if (!figure.spans.empty()) {
        Value::Array spans;
        for (const auto& span : figure.spans)
            spans.emplace_back(Value::Object{{"start",span.start},{"stop",span.stop},{"label",span.label},{"color",span.color}});
        result["spans"] = std::move(spans);
    }
    const auto scale = resolveValueScale(figure);
    if (figure.cameraAzimuthDegrees || figure.cameraElevationDegrees)
        result["camera"] = Value::Object{
            {"azimuth_degrees",figure.cameraAzimuthDegrees.value_or(42.0)},
            {"elevation_degrees",figure.cameraElevationDegrees.value_or(24.0)}};
    if (figure.boxAxes3D) result["box_axes"] = true;
    if (figure.equalHorizontalAxes3D) result["equal_horizontal_axes"] = true;
    if (figure.heightFloor3D) result["height_floor"] = *figure.heightFloor3D;
    result["value_scale"] = figure.valueScale;
    result["observable_identity"] = figure.observableIdentity;
    if (figure.kind == "three_d" && figure.boxAxes3D) {
        const auto heights = plot3DHeightScale(figure);
        result["effective_value_scale"] = Value::Object{{"kind",heights.logarithmic ? "log" : "linear"},
            {"target","z"},{"floor",heights.logarithmic ? std::pow(10.0,heights.floorExponent) : 0.0},
            {"reason",heights.logarithmic ? "Logarithmic stem heights" : "Linear stem heights"}};
    } else
    result["effective_value_scale"] = Value::Object{{"kind",scale.name()},
        {"target",supportsValueScale(figure) ? scalesColorValues(figure) ? "color" : "y" : "none"},
        {"linear_threshold",scale.linearThreshold},{"reason",scale.reason}};
    const auto limits = automaticAxisLimits(figure);
    result["axis_limits"] = Value::Object{{"x",numbers({limits.xMin,limits.xMax})},
        {"y",numbers({limits.yMin,limits.yMax})}};
    Value::Array traces;
    for (const auto& trace : figure.traces) {
        Value::Object entry{{"label",scientificMathLabel(trace.label)},{"role",trace.role},
            {"color",trace.color},{"line_style",trace.lineStyle},{"encoding",trace.encoding},
            {"opacity",trace.opacity},
            {"marker",trace.marker},{"heatmap",trace.heatmap},
            {"line_width_points",static_cast<double>(plotSeriesWidthPoints(trace))},
            {"selection_id",static_cast<double>(trace.selectionId)},{"selected",trace.selected},
            {"sample_count",static_cast<double>(std::min(trace.x.size(),trace.y.size()))},
            {"z_range",range(trace.z)},{"x_range",range(trace.x)},{"y_range",range(trace.y)},{"time_range",
                trace.encoding == "time" ? range(trace.colorValues) : Value()}};
        if (!trace.markerShape.empty()) entry["marker_shape"] = trace.markerShape;
        if (!trace.colorMap.empty()) entry["color_map"] = trace.colorMap;
        if (trace.rightAxis) entry["right_axis"] = true;
        if (trace.colorLimits) entry["color_limits"] = numbers({trace.colorLimits->first, trace.colorLimits->second});
        if (samples) {
            if (!trace.complexValues.empty()) {
                std::vector<double> real, imaginary;
                for (const auto& value : trace.complexValues) { real.push_back(value.real()); imaginary.push_back(value.imag()); }
                entry["complex_real"] = numbers(real); entry["complex_imaginary"] = numbers(imaginary);
                entry["complex_part"] = static_cast<double>(trace.complexPart);
                entry["complex_name"] = trace.complexName;
            }
            entry["x"] = numbers(trace.x); entry["y"] = numbers(trace.y); entry["z"] = numbers(trace.z);
            entry["color_values"] = numbers(trace.colorValues); entry["magnitudes"] = numbers(trace.magnitudes);
            entry["magnitude_scale"] = trace.magnitudeScale;
            Value::Array shape; for (int n : trace.zShape) shape.emplace_back(static_cast<double>(n));
            entry["z_shape"] = std::move(shape);
        }
        traces.emplace_back(std::move(entry));
    }
    result["traces"] = std::move(traces);
    Value::Array references;
    for (const auto& ref : figure.references) if (plotReferenceVisible(figure,ref))
        references.emplace_back(Value::Object{{"x",ref.x},{"y",ref.y},{"label",ref.label},
            {"equilibrium",ref.equilibrium},{"color","#ff0000"},
            {"marker",ref.equilibrium ? "filled-circle" : "open-circle"}});
    result["references"] = std::move(references);
    if (!figure.annotations.empty()) {
        Value::Array notes;
        for (const auto& a : figure.annotations) {
            Value::Object mark{{"x", a.x}, {"y", a.y}, {"label", a.label}};
            if (a.z) mark["z"] = *a.z;
            if (!a.color.empty()) mark["color"] = a.color;
            notes.emplace_back(std::move(mark));
        }
        result["annotations"] = std::move(notes);
    }
    if (figure.alternateCoordinates) {
        const auto& alt = *figure.alternateCoordinates;
        result["alternate_coordinates"] = Value::Object{{"name",alt.name},{"x_label",alt.xLabel},
            {"y_label",alt.yLabel},{"x_scale",alt.xScale},{"y_scale",alt.yScale},
            {"color_label",alt.colorLabel},{"z_label",scientificMathLabel(alt.zLabel)},
            {"z_scale",alt.zScale},{"time_scale",alt.timeScale},{"trace_labels",strings(alt.traceLabels)}};
    }
    if (figure.inset) {
        const auto& inset = *figure.inset; Value::Array indices;
        for (const auto i : inset.traceIndices) indices.emplace_back(static_cast<double>(i));
        result["detail_inset"] = Value::Object{{"xlim",numbers({inset.xMin,inset.xMax})},
            {"ylim",numbers({inset.yMin,inset.yMax})},{"trace_indices",std::move(indices)},
            {"automatic",inset.automatic},{"transient",inset.transientWindow},
            {"main_y_min",inset.mainYMin},{"main_y_max",inset.mainYMax},{"symmetric_log",inset.symmetricLog},
            {"linear_threshold",inset.linearThreshold},{"decade_weight",inset.decadeWeight}};
    }
    return result;
}
}
json::Value inspectPlot(const Payload& payload, bool includeSamples) {
    Value::Array modes; for (const auto i : payload.selectedModes) modes.emplace_back(static_cast<double>(i));
    Value::Array figures;
    for (const auto& figure : payload.figures) figures.push_back(figureValue(figure,includeSamples));
    Value result = Value::Object{{"schema",includeSamples?"dynsyslab.viewer.payload/v1":"dynsyslab.viewer.plot-inspection/v1"},
        {"source",payload.source},{"view",payload.view},
        {"layout",payload.layout},{"complex_display",payload.complexDisplay},
        {"per_page",static_cast<double>(payload.perPage)},{"layout_columns",static_cast<double>(payload.layoutColumns)},{"selected_modes",std::move(modes)},
        {"tile",Value::Object{{"name",payload.tileName},{"columns",static_cast<double>(payload.columns)}}},
        {"page_labels",strings(payload.pageLabels)},
        {"warnings",strings(payload.warnings)},{"figures",std::move(figures)},
        {"rendering",Value::Object{{"sampling","published archive samples; no spline interpolation"},
            {"plot_background","#ffffff"},{"antialias",true},{"supersampling",2.0},{"phase_colormap","jet"},{"scalar_colormap","jet"},
            {"phase_linewidth_points",static_cast<double>(phaseLineWidthPoints)},
            {"curve_linewidth_points",static_cast<double>(curveLineWidthPoints)},
            {"target_linewidth_points",static_cast<double>(targetLineWidthPoints)},
            {"target_dash_pattern",numbers({targetDashPattern[0],targetDashPattern[1]})},
            {"target_dash_units","stroke widths"},{"phase_time","start of each saved segment"}}}};
    result.object()["default_font_scale"] = payload.defaultFontScale;
    if (payload.fontScale) result.object()["font_scale"] = *payload.fontScale;
    if (payload.animation) result.object()["animation"] = Value::Object{{"frame_seconds",payload.animation->frameSeconds},
        {"loop",payload.animation->loop},{"autoplay",payload.animation->autoplay}};
    if (payload.fourier) result.object()["fourier"] = Value::Object{{"window_length",payload.fourier->windowLength},
        {"overlap",payload.fourier->overlap},{"window",payload.fourier->window},{"component",static_cast<double>(payload.fourier->component)}};
    result.object().at("rendering").object()["three_d"] = Value::Object{
        {"renderer","native camera"},{"default_projection","perspective"},
        {"depth_sorted",true},{"interactive",true}};
    return result;
}
}
