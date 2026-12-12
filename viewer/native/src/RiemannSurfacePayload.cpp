#include "RiemannSurfacePayload.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <limits>
#include <string>

namespace dsl {
namespace c = dynsyslab::core;

namespace {
// A coordinate that is zero to rounding is drawn as zero, so a real path does not set an axis of 1e-14.
double tidy(double v) { return std::abs(v) < 1e-9 ? 0.0 : v; }
}  // namespace

void appendLiftedSurface(Payload& payload, const c::GridFieldSeries& series) {
    const auto& report = series.metadata.at("lift");
    const auto& field = series.frames.front();
    const auto& grid = field.grid;
    const std::size_t na = grid.axes[0].points, nb = grid.axes[1].points;
    // Long state and observable names read as words; short ones (xi_1, y_2) keep their subscript.
    const auto words = [](std::string text) {
        const auto underscore = text.find('_');
        if (underscore != std::string::npos && text.size() - underscore > 2) std::replace(text.begin(), text.end(), '_', ' ');
        return text;
    };
    const auto name = [&](std::size_t d) { return words(report.at("names").array()[d].string()); };
    const double nan = std::numeric_limits<double>::quiet_NaN();
    Figure surface{"three_d", "psi on the lifted state plane (height: " + name(2) + ")", name(0), name(1), false};
    surface.zLabel = name(2);
    surface.boxAxes3D = true;
    surface.colorLabel = "arg psi";
    surface.cameraAzimuthDegrees = -60;
    surface.cameraElevationDegrees = 24;
    Trace mesh;
    mesh.label = "psi on the lifted state plane";
    mesh.encoding = "surface-domain-color";
    mesh.zShape = {static_cast<int>(nb), static_cast<int>(na)};
    Trace fold;
    fold.label = "orientation of d(y_1, y_2)/dx";
    fold.heatmap = true;
    fold.encoding = "scalar";
    fold.x = grid.axisValues(0);
    fold.y = grid.axisValues(1);
    fold.zShape = {static_cast<int>(nb), static_cast<int>(na)};
    for (std::size_t k = 0; k < grid.size(); ++k) {
        const bool valid = field.status[k] == c::GridStatus::valid;
        mesh.x.push_back(valid ? field.value(k, 1).real() : nan);
        mesh.y.push_back(valid ? field.value(k, 2).real() : nan);
        mesh.z.push_back(valid ? field.value(k, 3).real() : nan);
        mesh.colorValues.push_back(valid ? std::arg(field.value(k, 0)) : nan);
        fold.z.push_back(field.value(k, 4).real());
    }
    surface.traces.push_back(std::move(mesh));
    const auto& names = grid.domain.names;
    Figure plane{"domain_field", "fold lines: where the orientation changes sign",
                 names.size() > 0 ? words(names[0]) : "x_1", names.size() > 1 ? words(names[1]) : "x_2", false};
    plane.colorLabel = "sign";
    plane.traces.push_back(std::move(fold));
    payload.figures.push_back(std::move(surface));
    payload.figures.push_back(std::move(plane));
    char text[200];
    std::snprintf(text, sizeof text, "Covered by another sheet over two coordinates: %.1f%% of states. Lifted surface crossing itself: %.1f%% of cells.",
                  100 * report.at("overlap_2d").number(), 100 * report.at("crossing_3d").number());
    payload.warnings.push_back(text);
    payload.pageLabels.push_back("Lifted surface");
}

void appendRiemannSurface(Payload& payload, const c::GridFieldSeries& series, const c::NpzRecord& record) {
    const auto& meta = series.metadata.at("riemann");
    const auto& field = series.frames.front();
    const auto& grid = field.grid;
    const std::size_t na = grid.axes[0].points, nb = grid.axes[1].points;
    const bool polar = meta.at("chart").string() == "polar";
    const bool imaginary = meta.at("height").string() == "im_z";
    const auto z = [&](double a, double b) { return polar ? std::polar(a, b) : std::complex<double>(a, b); };
    const auto height = [&](std::complex<double> q) { return imaginary ? q.imag() : q.real(); };
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const auto map = meta.at("map").string(), g = meta.at("function").string();
    const auto heightName = std::string(imaginary ? "Im z" : "Re z");

    Figure surface{"three_d", "surface of w = " + map + ", coloured by arg " + g, "Re w", "Im w", false};
    surface.zLabel = heightName;
    surface.boxAxes3D = true;
    surface.colorLabel = "arg " + g;
    surface.cameraAzimuthDegrees = -60;
    surface.cameraElevationDegrees = 22;
    Trace mesh;
    mesh.label = "w = " + map;
    mesh.encoding = "surface-domain-color";
    mesh.zShape = {static_cast<int>(nb), static_cast<int>(na)};
    const auto as = grid.axisValues(0), bs = grid.axisValues(1);
    for (std::size_t j = 0; j < nb; ++j)
        for (std::size_t i = 0; i < na; ++i) {
            const auto k = i + na * j;
            const bool valid = field.status[k] == c::GridStatus::valid;
            const auto w = field.value(k, 0), value = field.value(k, 1);
            mesh.x.push_back(valid ? w.real() : nan);
            mesh.y.push_back(valid ? w.imag() : nan);
            mesh.z.push_back(valid ? height(z(as[i], bs[j])) : nan);
            mesh.colorValues.push_back(valid ? std::arg(value) : nan);
        }
    surface.traces.push_back(std::move(mesh));

    // The archive holds each lift in z. On the surface a loop's lift lies over the loop itself, at its z's height;
    // segment lifts are drawn in the z-plane.
    Figure plane{"domain_field_line", "z-plane: lifted paths and critical points", "Re z", "Im z", false};
    plane.square = true;
    const char* colours[] = {"#111111", "#d62728", "#1f77b4", "#2ca02c", "#9467bd", "#ff7f0e", "#8c564b", "#17becf"};
    const auto add = [&](const c::json::Value& groups, bool loop) {
        if (groups.isNull()) return;
        for (const auto& group : groups.array()) {
            std::size_t sheet = 0;
            for (const auto& index : group.at("lifts").array()) {
                const auto name = "riemann_lift_" + std::to_string(std::size_t(index.number()));
                const auto values = record.arrays.at(name).doubles();
                Trace flat, lifted;
                flat.label = lifted.label = std::string(loop ? "loop" : "segment") + " lift from preimage " + std::to_string(sheet);
                flat.color = lifted.color = colours[sheet % 8];
                const std::size_t count = values.size() / 2;
                for (std::size_t k = 0; k < count; ++k) {
                    const std::complex<double> q{values[2 * k], values[2 * k + 1]};
                    flat.x.push_back(tidy(q.real()));
                    flat.y.push_back(tidy(q.imag()));
                    std::complex<double> w;
                    if (loop) {
                        const auto& centre = group.at("centre").array();
                        w = std::complex<double>(centre[0].number(), centre[1].number())
                          + std::polar(group.at("radius").number(), 2 * 3.14159265358979323846 * double(k) / double(count - 1));
                        lifted.x.push_back(w.real());
                        lifted.y.push_back(w.imag());
                        lifted.z.push_back(height(q));
                    }
                }
                plane.traces.push_back(std::move(flat));
                if (loop) surface.traces.push_back(std::move(lifted));
                ++sheet;
            }
        }
    };
    add(meta.at("loops"), true);
    add(meta.at("segments"), false);
    Trace critical;
    critical.label = "critical points (f' = 0)";
    critical.marker = true;
    critical.lineStyle = "none";
    critical.markerShape = "diamond";
    critical.color = "#D2691E";
    if (!meta.at("critical_points").isNull())
        for (const auto& p : meta.at("critical_points").array()) {
            critical.x.push_back(tidy(p.array()[0].number()));
            critical.y.push_back(tidy(p.array()[1].number()));
        }
    if (!critical.x.empty()) plane.traces.push_back(std::move(critical));
    payload.figures.push_back(std::move(surface));
    if (!plane.traces.empty()) payload.figures.push_back(std::move(plane));
    if (!meta.at("loops").isNull())
        for (const auto& loop : meta.at("loops").array()) {
            std::string text = "Monodromy of the loop: preimage k goes to";
            for (const auto& p : loop.at("permutation").array())
                text += " " + (p.number() < 0 ? std::string("(leaves the chart)") : std::to_string(int(p.number())));
            payload.warnings.push_back(text);
        }
    payload.pageLabels.push_back("Riemann surface");
}

}  // namespace dsl
