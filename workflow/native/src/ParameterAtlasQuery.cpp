// Analytic query operation "parameter_atlas": the adaptive attractor atlas of a driven system over two parameters
// (core/ParameterAtlas.hpp), with optional overlaid bifurcation curves (BifurcationCurveQuery.cpp) and a Viewer presentation.
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"parameter_atlas",
//  "system":{...,"driver":{...}}, "angle_components":[0], "taylor_order":10, "steps_per_period":20,   (OrbitCensusCommon.hpp)
//  "parameters":{"p0":{"name":"damping_n_m_s","scale":1,"label":"beta"},"p1":{"name":"amplitude","scale":2.25,"label":"gamma"}},
//  "reflection":[-1,-1], "box":{"p0":[lo,hi],"p1":[lo,hi]}, "base":[n0,n1], "max_depth":3,
//  "starts":[[0,0],[3,0]], "extra_starts":[[...],...], "chunk":50, "min_settle":100, "max_settle":1500, "max_period":32,
//  "newton_radius":0.02, "lyapunov_periods":600, "chaos_threshold":0.005, "mirror_twins":true, "threads":2,
//  "include_cells":false, "title":"...", "legend":{"min_fraction":0.002,"max_classes":16},
//  "overlay":{bifurcation_curve request fields: "curves":[...]}       (run with this request's system and parameters), or
//  "overlay":<a dynsyslab.bifurcation-curves/v1 result>}
// With "atlas":<a finished parameter-atlas result, its analytic-result record, or the path of either (${stage.result})> nothing is recomputed: the classes, overlay
// and Viewer payload are rebuilt with this request's legend, title and overlay (the atlas's own overlay when none is given).
// Returns dynsyslab.parameter-atlas/v1: the final label grid (rows along p1), the classes with their pixel fractions, the
// cells evaluated per level, the periods integrated, the overlay's polylines and tips, and "viewer_payload", a
// dynsyslab.viewer.payload/v1 document (heat map of the classes with the curves on top) that the Viewer presents when it opens
// the result (viewer/native/src/DocumentPayload.cpp). Numerical evidence, not a certificate.
#include "OrbitCensusCommon.hpp"
#include "JobDefaults.hpp"

#include <dynsyslab/core/ParameterAtlas.hpp>

#include <algorithm>
#include <array>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::workflow {
json::Value evaluateBifurcationCurveQuery(const json::Value& request);  // BifurcationCurveQuery.cpp
using namespace census;

namespace {
// A rank for colouring: periods in order, then rotating cycles, coexistence, chaos and unresolved last.
double classRank(const std::string& name) {
    if (name == "U") return 1e6;
    if (name.find('C') != std::string::npos) return name == "C" ? 9e5 : 8e5;
    if (name.find('+') != std::string::npos) return 5e5 + double(name.size());
    if (name.find('r') != std::string::npos) return 3e5 + std::atof(name.c_str() + 1);
    return std::atof(name.c_str() + 1);
}
constexpr const char* kCurveColors[] = {"#000000", "#D81B60", "#1E88E5", "#FFB000", "#004D40", "#7A3E9D", "#D55E00", "#56B4E9"};
// Class colours: Paul Tol's "muted" qualitative scheme (Tol 2021, Colour Schemes, SRON/EPS/TN/09-002), distinct for colour-blind
// readers; the largest class is drawn pale, chaos dark grey and the shared "other" band light grey, so the curves stand out.
constexpr const char* kClassColors[] = {"#88CCEE", "#44AA99", "#117733", "#DDCC77", "#CC6677", "#AA4499", "#882255", "#332288",
                                        "#999933", "#6699CC", "#661100", "#E69F00"};

struct Presentation { json::Value::Array classes; json::Value overlay; json::Value payload; };

// The overlay: inline curves run as a bifurcation_curve request with this request's system, or a finished result.
json::Value overlayOf(const json::Value& request) {
    if (request.at("overlay").isNull()) return {};
    const auto& ov = request.at("overlay");
    if (ov.at("schema").string() == "dynsyslab.bifurcation-curves/v1") return ov;
    if (!ov.at("result").isNull() && ov.at("result").at("schema").string() == "dynsyslab.bifurcation-curves/v1") return ov.at("result");
    json::Value q = request;
    q.at("operation") = json::Value("bifurcation_curve");
    q.at("curves") = ov.at("curves");
    for (const char* key : {"taylor_order", "steps_per_period", "threads"}) if (!ov.at(key).isNull()) q.at(key) = ov.at(key);
    if (ov.at("taylor_order").isNull()) q.at("taylor_order") = json::Value(12.0);
    if (ov.at("steps_per_period").isNull()) q.at("steps_per_period") = json::Value(24.0);
    q.at("include_states") = json::Value(false);
    return evaluateBifurcationCurveQuery(q);
}

// Classes with pixel fractions and colours, the overlay and the Viewer payload. "legend":{"min_fraction":0.002,
// "max_classes":16} keeps a band of its own for the largest classes; the rest share one "other" band, so the figure stays
// readable when an atlas finds hundreds of rare classes.
Presentation present(const json::Value& request, const std::vector<int>& labelGrid, const std::vector<std::string>& names,
                     std::size_t n0, std::size_t n1, std::array<double, 4> box, const std::string& l0, const std::string& l1) {
    Presentation out;
    const double minFraction = request.at("legend").at("min_fraction").number(jobDefault("parameter-atlas.min_fraction"));
    const std::size_t maxClasses = std::size_t(std::max(1.0, request.at("legend").at("max_classes").number(jobDefault("parameter-atlas.max_classes"))));
    std::vector<std::size_t> pixels(names.size(), 0);
    for (const int l : labelGrid) if (l >= 0) ++pixels[std::size_t(l)];
    const double total = double(std::max<std::size_t>(1, labelGrid.size()));
    std::vector<std::size_t> bySize(names.size());
    for (std::size_t i = 0; i < bySize.size(); ++i) bySize[i] = i;
    std::sort(bySize.begin(), bySize.end(), [&](std::size_t a, std::size_t b) { return pixels[a] > pixels[b]; });
    std::vector<int> shown(names.size(), 0);
    for (std::size_t r = 0; r < bySize.size() && r < maxClasses; ++r)
        if (double(pixels[bySize[r]]) / total >= minFraction) shown[bySize[r]] = 1;
    std::vector<std::size_t> order;
    for (std::size_t i = 0; i < names.size(); ++i) if (shown[i]) order.push_back(i);
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return classRank(names[a]) < classRank(names[b]); });
    const std::size_t other = order.size();
    std::size_t otherClasses = 0, otherPixels = 0;
    std::vector<double> colourOf(names.size(), double(other));
    for (std::size_t r = 0; r < order.size(); ++r) colourOf[order[r]] = double(r);
    for (std::size_t i = 0; i < names.size(); ++i) {
        if (!shown[i]) { ++otherClasses; otherPixels += pixels[i]; }
        out.classes.push_back(json::Value::Object{{"index", double(i)}, {"name", names[i]}, {"colour_index", colourOf[i]},
                                                  {"fraction", double(pixels[i]) / total}});
    }
    std::sort(out.classes.begin(), out.classes.end(), [](const json::Value& a, const json::Value& b) {
        return a.at("fraction").number() > b.at("fraction").number(); });
    out.overlay = overlayOf(request);

    json::Value::Array x, y, z;
    for (std::size_t i = 0; i < n0; ++i) x.emplace_back(box[0] + (double(i) + 0.5) * (box[1] - box[0]) / double(n0));
    for (std::size_t j = 0; j < n1; ++j) y.emplace_back(box[2] + (double(j) + 0.5) * (box[3] - box[2]) / double(n1));
    for (const int l : labelGrid) z.emplace_back(l >= 0 ? colourOf[std::size_t(l)] : double(other));
    const std::size_t bands = order.size() + (otherClasses ? 1 : 0);
    json::Value::Array traces;
    traces.push_back(json::Value::Object{{"label", "attractor class"}, {"heatmap", true}, {"x", x}, {"y", y}, {"z", z},
                                         {"z_shape", json::Value::Array{double(n1), double(n0)}},
                                         {"color_map", "viridis"}, {"color_bands", double(std::max<std::size_t>(1, bands))},
                                         {"categorical", true}});
    const auto percent = [&](std::size_t n) {
        const double v = 100.0 * double(n) / total;
        char buf[32];
        std::snprintf(buf, sizeof buf, v >= 1 ? "%.0f%%" : "%.1f%%", v);
        return std::string(buf);
    };
    // The colour bar names the classes; each class has its own colour.
    json::Value::Array categoryLabels, categoryColors;
    const std::size_t largest = bySize.empty() ? 0 : bySize.front();
    std::size_t next = 0;
    for (std::size_t r = 0; r < order.size(); ++r) {
        const auto& n = names[order[r]];
        categoryLabels.emplace_back(n + " (" + percent(pixels[order[r]]) + ")");
        categoryColors.emplace_back(order[r] == largest ? "#ECE7DA" : n == "C" ? "#3A3A3A" : n == "U" ? "#FFFFFF" : kClassColors[next++ % 12]);
    }
    if (otherClasses) {
        categoryLabels.emplace_back(std::to_string(otherClasses) + " other classes (" + percent(otherPixels) + ")");
        categoryColors.emplace_back("#BDBDBD");
    }
    traces.front().at("category_labels") = json::Value(categoryLabels);
    traces.front().at("category_colors") = json::Value(categoryColors);
    if (!out.overlay.isNull()) {
        std::size_t k = 0;
        json::Value::Array tx, ty;   // the tips of every curve, one legend entry
        for (const auto& curve : out.overlay.at("curves").array()) {
            if (curve.at("polyline").isNull()) continue;
            json::Value::Array cx, cy;
            for (const auto& p : curve.at("polyline").array()) { cx.push_back(p.array().at(0)); cy.push_back(p.array().at(1)); }
            const std::string colour = kCurveColors[k++ % 8];
            traces.push_back(json::Value::Object{{"label", curve.at("label").string("curve")}, {"x", cx}, {"y", cy}, {"color", colour},
                                                 {"line_style", curve.at("test").string() == "fold" ? "dash" : "solid"}});
            for (const auto& e : curve.at("extrema").array())
                if (e.at("kind").string().rfind("p0_", 0) == 0) { tx.push_back(e.at("point").at("p0")); ty.push_back(e.at("point").at("p1")); }
        }
        if (!tx.empty())
            traces.push_back(json::Value::Object{{"label", "tips (largest " + l0 + ")"}, {"x", tx}, {"y", ty}, {"color", "#000000"},
                                                 {"marker", true}, {"marker_shape", "open-circle"}, {"line_style", "none"}});
    }
    json::Value::Object figure{{"kind", "heatmap"}, {"title", request.at("title").string("Attractors of the period map")},
                               {"x_label", l0}, {"y_label", l1},
                               {"color_label", "attractor"}, {"traces", traces},
                               {"xlim", json::Value::Array{box[0], box[1]}}, {"ylim", json::Value::Array{box[2], box[3]}}};
    out.payload = json::Value::Object{{"schema", "dynsyslab.viewer.payload/v1"}, {"view", "parameter_atlas"},
                                      {"tile", json::Value::Object{{"name", "Parameter atlas"}, {"columns", 1.0}}},
                                      {"figures", json::Value::Array{figure}}};
    return out;
}

// "atlas": a finished dynsyslab.parameter-atlas/v1 result (or an analytic-result record holding one): rebuild its classes,
// overlay and Viewer payload with this request's "legend", "title" and "overlay", without recomputing the atlas.
json::Value restyle(const json::Value& request) {
    json::Value atlas = request.at("atlas");
    if (const auto* path = std::get_if<std::string>(&atlas.storage())) {   // a result document's path, e.g. ${atlas.result}
        std::ifstream in(std::filesystem::u8path(*path), std::ios::binary);
        if (!in) throw std::invalid_argument("parameter_atlas: cannot read the atlas " + *path);
        std::ostringstream text;
        text << in.rdbuf();
        atlas = json::parse(text.str());
    }
    if (atlas.at("schema").string() != "dynsyslab.parameter-atlas/v1") { json::Value inner = atlas.at("result"); atlas = std::move(inner); }
    if (atlas.at("schema").string() != "dynsyslab.parameter-atlas/v1") throw std::invalid_argument("parameter_atlas: \"atlas\" is not a parameter-atlas result");
    const auto grid = numbers(atlas.at("grid"));
    const auto b0 = numbers(atlas.at("box").at("p0")), b1 = numbers(atlas.at("box").at("p1"));
    std::vector<std::string> names;
    for (const auto& c : atlas.at("classes").array()) {
        const std::size_t i = std::size_t(c.at("index").number());
        if (names.size() <= i) names.resize(i + 1);
        names[i] = c.at("name").string();
    }
    std::vector<int> labelGrid;
    for (const auto& l : atlas.at("labels").array()) labelGrid.push_back(int(l.number()));
    json::Value q = request;
    if (q.at("overlay").isNull() && !atlas.at("overlay").isNull()) q.at("overlay") = atlas.at("overlay");
    const auto& params = atlas.at("parameters");
    const Presentation view = present(q, labelGrid, names, std::size_t(grid.at(0)), std::size_t(grid.at(1)), {b0.at(0), b0.at(1), b1.at(0), b1.at(1)},
                                      params.at("p0").at("label").string("p0"), params.at("p1").at("label").string("p1"));
    json::Value out = atlas;
    out.at("classes") = json::Value(view.classes);
    out.at("viewer_payload") = view.payload;
    if (!view.overlay.isNull()) out.at("overlay") = view.overlay;
    return out;
}
}  // namespace

json::Value evaluateParameterAtlasQuery(const json::Value& request) {
    if (!request.at("atlas").isNull()) return restyle(request);
    const auto& params = request.at("parameters");
    const auto axisOf = [&](const char* key, const char* name, const char* label) {
        const json::Value& v = params.isNull() ? json::Value{} : params.at(key);
        return std::make_tuple(v.isNull() ? std::string(name) : v.at("name").string(name),
                               v.isNull() ? std::string(label) : v.at("label").string(label), v.isNull() ? 1.0 : v.at("scale").number(1.0));
    };
    const auto [n0, l0, s0] = axisOf("p0", "damping_n_m_s", "beta");
    const auto [n1, l1, s1] = axisOf("p1", "amplitude", "gamma");
    json::Value defaults = request;
    if (defaults.at("taylor_order").isNull()) defaults.at("taylor_order") = json::Value(10.0);
    if (defaults.at("steps_per_period").isNull()) defaults.at("steps_per_period") = json::Value(20.0);
    const ForcedSystem fs = forcedSystem(defaults);
    c::TaylorFamily family;
    const auto& sys = request.at("system");
    family.configuration.identifier = sys.at("name").string(sys.at("identifier").string());
    family.configuration.preset = sys.at("preset").string();
    for (const auto& p : sys.at("parameters").object()) family.configuration.parameters[p.first] = p.second.number();
    family.driver = fs.driver;
    family.settings = fs.settings;
    family.p0Name = n0; family.p1Name = n1; family.p0Scale = s0; family.p1Scale = s1;
    family.reflection = numbers(request.at("reflection"));

    c::AtlasOptions o;
    const auto b0 = numbers(request.at("box").at("p0")), b1 = numbers(request.at("box").at("p1"));
    if (b0.size() != 2 || b1.size() != 2 || !(b0[1] > b0[0]) || !(b1[1] > b1[0])) throw std::invalid_argument("parameter_atlas: box.p0 and box.p1 are [lo, hi]");
    o.p0Low = b0[0]; o.p0High = b0[1]; o.p1Low = b1[0]; o.p1High = b1[1];
    const auto base = numbers(request.at("base"));
    if (base.size() == 2) { o.base0 = std::size_t(base[0]); o.base1 = std::size_t(base[1]); }
    o.maxDepth = count(request, "max_depth", double(o.maxDepth), 8);
    if (!request.at("starts").isNull()) o.starts = states(request.at("starts"));
    if (!request.at("extra_starts").isNull()) o.extraStarts = states(request.at("extra_starts"));
    o.chunk = std::max<std::size_t>(1, count(request, "chunk", double(o.chunk)));
    o.minSettle = count(request, "min_settle", double(o.minSettle));
    o.maxSettle = count(request, "max_settle", double(o.maxSettle));
    o.maxPeriod = std::max<std::size_t>(1, count(request, "max_period", double(o.maxPeriod), 4096));
    o.newtonRadius = request.at("newton_radius").number(o.newtonRadius);
    o.sameAttractor = request.at("same_attractor").number(o.sameAttractor);
    o.lyapunovPeriods = count(request, "lyapunov_periods", double(o.lyapunovPeriods));
    o.chaosThreshold = request.at("chaos_threshold").number(o.chaosThreshold);
    o.mirrorTwins = request.at("mirror_twins").boolean(true);
    o.threads = threads(request);
    const auto res = c::parameterAtlas(family, o);

    std::vector<int> labelGrid(res.labels.begin(), res.labels.end());
    const Presentation view = present(request, labelGrid, res.classes, res.n0, res.n1, {o.p0Low, o.p0High, o.p1Low, o.p1High}, l0, l1);
    const auto& classes = view.classes;
    const auto& overlay = view.overlay;
    const auto& payload = view.payload;
    json::Value::Array labels;
    for (const int l : res.labels) labels.emplace_back(double(l));

    json::Value::Array perLevel;
    for (const auto n : res.evaluatedPerLevel) perLevel.emplace_back(double(n));
    json::Value::Object out{{"schema", "dynsyslab.parameter-atlas/v1"},
                            {"parameters", json::Value::Object{{"p0", json::Value::Object{{"name", n0}, {"label", l0}, {"scale", s0}}},
                                                               {"p1", json::Value::Object{{"name", n1}, {"label", l1}, {"scale", s1}}}}},
                            {"box", json::Value::Object{{"p0", array(b0)}, {"p1", array(b1)}}},
                            {"grid", json::Value::Array{double(res.n0), double(res.n1)}}, {"labels", labels}, {"classes", classes},
                            {"evaluated_per_level", perLevel}, {"evaluated", double(res.cells.size())},
                            {"pixels", double(res.labels.size())}, {"periods", double(res.periods)}, {"seconds", res.seconds},
                            {"viewer_payload", payload},
                            {"note", "numerical evidence on the Taylor period map; class names: P<p> cycle of period p (r<w>: w turns "
                                     "per period), C chaotic, U unresolved, + coexisting"}};
    if (!overlay.isNull()) out["overlay"] = overlay;
    if (request.at("include_cells").boolean(false)) {
        json::Value::Array cells;
        for (const auto& cell : res.cells) {
            json::Value::Array atts;
            for (const auto& a : cell.attractors)
                atts.push_back(json::Value::Object{{"kind", a.kind}, {"period", double(a.period)}, {"winding", double(a.winding)},
                                                   {"lyapunov", a.lyapunov}, {"largest_multiplier", a.largestMultiplier}, {"point", array(a.point)}});
            cells.push_back(json::Value::Object{{"p0", cell.p0}, {"p1", cell.p1}, {"level", double(cell.level)}, {"label", double(cell.label)},
                                                {"periods", double(cell.periods)}, {"attractors", atts}});
        }
        out["cells"] = cells;
    }
    return out;
}

}  // namespace dynsyslab::workflow
