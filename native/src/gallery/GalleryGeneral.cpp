// General teaching figures: curves from formulas, scalar fields with level sets, drawings given point by
// point, tables, and the level sets and period function of one-degree-of-freedom Hamiltonians.
#include "GalleryCommon.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core::gallery {
namespace {

Plot plotOf(const Spec& s, const std::string& title, const std::string& x, const std::string& y,
            const std::string& kind = "phase") {
    Plot p(s.text("title", title), s.text("x_label", x), s.text("y_label", y), kind);
    if (s.flag("square", false)) p.square();
    if (s.has("x_range")) p.xRange(s.pair("x_range", 0, 1).first, s.pair("x_range", 0, 1).second);
    if (s.has("y_range") && s.has("x_range"))
        p.object["focus_y"] = values(s.list("y_range"));
    if (s.has("value_scale")) {   // only value axes of the "time" kind take a log scale
        p.object["value_scale"] = s.text("value_scale");
        if (kind == "phase" && s.text("value_scale") != "linear") p.object["kind"] = "time";
    }
    if (s.has("legend")) p.object["legend"] = s.text("legend");
    return p;
}

void styled(Line& line, const Spec& s) {
    if (s.has("style")) line.style(s.text("style"));
    if (s.has("width")) line.width(s.number("width", 1.6));
    if (s.flag("points", false)) line.points(s.text("shape"));
    if (s.has("opacity")) line.opacity(s.number("opacity", 1));
    if (s.flag("fill", false)) line.fill(s.number("opacity", 0.3), s.flag("hatched", false));
}

// {"curves":[{"label","y":formula in x, "x_range":[a,b]} | {"x":formula in t,"y":formula in t,"t_range"} |
//   {"data_x":[],"data_y":[]}], "constants":{}, "samples":800}
Figures curves(const Spec& s) {
    auto p = plotOf(s, "Curves", "x", "y");
    const int samples = s.bounded("samples", 800, 2, 20000);
    const auto common = s.constants();
    std::size_t index = 0;
    for (const auto& item : s.at("curves").array()) {
        const Spec c(item);
        auto constants = common;
        for (const auto& [name, value] : c.constants()) constants[name] = value;
        Numbers x, y;
        if (c.has("data_x")) {
            x = c.list("data_x"); y = c.list("data_y");
            if (x.size() != y.size()) throw std::invalid_argument("data_x and data_y differ in length");
        } else if (c.has("t_range")) {
            const auto [a, b] = c.pair("t_range", 0, 1);
            const auto f = field({c.text("x"), c.text("y")}, {"t"}, constants);
            for (const double t : linspace(a, b, samples)) {
                double v[2]; f.evaluate(&t, v); x.push_back(v[0]); y.push_back(v[1]);
            }
        } else {
            const auto range = c.has("x_range") ? c.pair("x_range", 0, 1) : s.pair("domain", -1, 1);
            const auto f = field({c.text("y")}, {"x"}, constants);
            for (const double t : linspace(range.first, range.second, samples)) {
                double v; f.evaluate(&t, &v); x.push_back(t); y.push_back(v);
            }
        }
        Line line(c.text("label"), x, y, c.text("color", cycleColor(index++)));
        styled(line, c);
        p.add(line);
    }
    for (const auto& item : s.has("labels") ? s.at("labels").array() : Array{}) {
        const Spec a(item);
        p.label(a.number("x", 0), a.number("y", 0), a.text("text"), a.text("color", kInk));
    }
    return {p};
}

// {"field": formula in x,y, "x_range","y_range", "n", "levels":[...] | "level_count", "separatrix":[levels]}
Figures heatField(const Spec& s) {
    auto p = plotOf(s, "Field", "x", "y");
    p.object.erase("focus_x"); p.object.erase("focus_y");
    const int n = s.bounded("n", 201, 11, 801);
    const auto [a, b] = s.pair("x_range", -1, 1);
    const auto [c, d] = s.pair("y_range", -1, 1);
    const auto x = linspace(a, b, n), y = linspace(c, d, n);
    const auto f = field({s.text("field")}, {"x", "y"}, s.constants());
    Numbers z; z.reserve(x.size() * y.size());
    double low = std::numeric_limits<double>::infinity(), high = -low;
    for (const double yy : y)
        for (const double xx : x) {
            const double state[2]{xx, yy}; double v; f.evaluate(state, &v);
            if (s.has("clip")) v = std::min(v, s.number("clip", v));
            z.push_back(v);
            if (std::isfinite(v)) { low = std::min(low, v); high = std::max(high, v); }
        }
    p.heat(x, y, z, s.text("color_label", "value"), s.text("color_map", "viridis"), s.integer("bands", 0));
    Numbers levels = s.list("levels");
    if (levels.empty() && s.has("level_count"))
        levels = linspace(low, high, s.bounded("level_count", 12, 2, 60) + 2);
    if (!levels.empty()) p.contours(levels);
    for (const auto& item : s.has("labels") ? s.at("labels").array() : Array{}) {
        const Spec label(item);
        p.label(label.number("x", 0), label.number("y", 0), label.text("text"), label.text("color", "#FFFFFF"));
    }
    return {p};
}

// A diagram given point by point: {"shapes":[{"points":[[x,y],...], "label","color","fill","style","arrow"}],
//  "texts":[{"x","y","text"}]}. Arrows are drawn at the end of a shape.
Figures schematic(const Spec& s) {
    auto p = plotOf(s, "Diagram", "", "", "schematic");
    const auto [a, b] = s.pair("x_range", 0, 10);
    const auto [c, d] = s.pair("y_range", 0, 10);
    p.range(a, b, c, d);
    for (const auto& item : s.at("shapes").array()) {
        const Spec shape(item);
        Numbers x, y;
        for (const auto& point : shape.at("points").array()) {
            x.push_back(point.array().at(0).number()); y.push_back(point.array().at(1).number());
        }
        if (x.size() < 1) throw std::invalid_argument("a shape needs points");
        const auto color = shape.text("color", kInk);
        Line line(shape.text("label"), x, y, color);
        styled(line, shape);
        p.add(line);
        if (shape.flag("arrow", false) && x.size() > 1) {
            const std::size_t n = x.size() - 1;
            const double sx = (b - a) / 100, sy = (d - c) / 100;
            double ux = (x[n] - x[n - 1]) / sx, uy = (y[n] - y[n - 1]) / sy;
            const double length = std::hypot(ux, uy);
            if (length > 0) {
                ux /= length; uy /= length;
                p.add(Line("", {x[n] - sx * (2.4 * ux - 1.2 * uy), x[n], x[n] - sx * (2.4 * ux + 1.2 * uy)},
                           {y[n] - sy * (2.4 * uy + 1.2 * ux), y[n], y[n] - sy * (2.4 * uy - 1.2 * ux)}, color));
            }
        }
    }
    for (const auto& item : s.has("texts") ? s.at("texts").array() : Array{}) {
        const Spec t(item);
        p.label(t.number("x", 0), t.number("y", 0), t.text("text"), t.text("color", kInk));
    }
    return {p};
}

// {"rows":[["name","value"],...]}
Figures table(const Spec& s) {
    std::vector<std::pair<std::string, std::string>> rows;
    for (const auto& row : s.at("rows").array())
        rows.emplace_back(row.array().at(0).string(), row.array().at(1).string());
    Plot p(s.text("title", "Table"), "", "");
    p.table(rows);
    return {p};
}

// H = y^2/2 + V(x). {"potential": formula in x, "x_range", "energies":[...]} -> phase portrait with level
// sets, and the period T(E) = 2 int dx / sqrt(2(E - V)) of the orbit around the well at "centre".
Figures hamiltonian(const Spec& s) {
    const auto v = field({s.text("potential")}, {"x"}, s.constants());
    const auto V = [&](double x) { double out; v.evaluate(&x, &out); return out; };
    const auto [a, b] = s.pair("x_range", -2, 2);
    const double centre = s.number("centre", 0);
    const auto x = linspace(a, b, 1601);
    Plot portrait(s.text("title", "Level sets of the energy"), "x", "y = dx/dt");
    Plot well("Potential and energy levels", "x", "V(x)");
    Numbers potential;
    for (const double xx : x) potential.push_back(V(xx));
    well.add(Line("V(x)", x, potential, kInk));
    std::size_t index = 0;
    for (const double energy : s.list("energies")) {
        Numbers upper, lower;
        for (const double xx : x) {
            const double k = 2 * (energy - V(xx));
            upper.push_back(k >= 0 ? std::sqrt(k) : std::nan(""));
            lower.push_back(k >= 0 ? -std::sqrt(k) : std::nan(""));
        }
        const auto color = cycleColor(index++);
        portrait.add(Line("E = " + num(energy, 4), x, upper, color));
        portrait.add(Line("", x, lower, color));
        well.add(Line("E = " + num(energy, 4), {a, b}, {energy, energy}, color).style("dash"));
    }
    Figures out{portrait, well};
    if (s.has("period_range")) {
        const auto [e0, e1] = s.pair("period_range", 0.01, 1);
        Numbers energy = linspace(e0, e1, s.bounded("period_samples", 240, 2, 2000)), period;
        for (const double E : energy) {
            // Turning points by marching from the centre of the well, then bisection.
            double ends[2];
            bool closed = V(centre) < E;
            for (int side = 0; side < 2 && closed; ++side) {
                const double step = (side ? 1.0 : -1.0) * (b - a) / 4000;
                double inside = centre, outside = centre;
                int i = 0;
                while (V(outside) < E && ++i < 8000) { inside = outside; outside += step; }
                if (i >= 8000) closed = false;
                for (int j = 0; j < 60; ++j) {
                    const double mid = 0.5 * (inside + outside);
                    (V(mid) < E ? inside : outside) = mid;
                }
                ends[side] = inside;
            }
            if (!closed) { period.push_back(std::nan("")); continue; }
            // x = m + h sin(theta) removes the inverse square roots at the turning points.
            const double m = 0.5 * (ends[0] + ends[1]), h = 0.5 * (ends[1] - ends[0]);
            const int n = 2000;
            double sum = 0;
            for (int j = 0; j < n; ++j) {
                const double theta = -kPi / 2 + kPi * (j + 0.5) / n;
                const double k = 2 * (E - V(m + h * std::sin(theta)));
                if (k > 0) sum += h * std::cos(theta) / std::sqrt(k);
            }
            period.push_back(2 * sum * kPi / n);
        }
        Plot t("Period of the orbit at energy E", "E", "T(E)", "time");
        t.add(Line("T(E)", energy, period, kBlue));
        out.push_back(t);
    }
    return out;
}

}  // namespace

void registerGeneralGenerators(Registry& r) {
    r["curves"] = curves;
    r["field"] = heatField;
    r["schematic"] = schematic;
    r["table"] = table;
    r["hamiltonian"] = hamiltonian;
}

}  // namespace dynsyslab::core::gallery
