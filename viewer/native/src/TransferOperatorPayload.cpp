// Viewer pages of the "transfer_operator" query (workflow TransferOperatorQuery.cpp; docs/architecture/TRANSFER_OPERATORS.md).
// The numbers are the query's; the Viewer only arranges them. Per function space: the eigenvalues against the unit circle
// and the essential radius, on the pseudospectrum in that space's norm (the Spectrum plot style, SpectrumPseudospectrum.hpp),
// with exact and cycle-expansion resonances; the leading densities; and a table of the eigenpairs with their flags.
#include "TransferOperatorPayload.hpp"

#include "SpectrumPseudospectrum.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace dsl {
namespace {
namespace json = dynsyslab::core::json;
constexpr const char* kInk = "#1f2933";
constexpr const char* kBlue = "#0072B2";
constexpr const char* kRed = "#C52B24";
constexpr const char* kGold = "#B57B00";
constexpr const char* kGrey = "#8a8f98";
constexpr double kPi = 3.14159265358979323846;

std::vector<double> numbers(const json::Value& value) {
    std::vector<double> out;
    for (const auto& item : value.array()) out.push_back(item.isNull() ? std::nan("") : item.number());
    return out;
}
std::string text(double value, int digits = 4) {
    if (!std::isfinite(value)) return "-";
    char buffer[64];
    std::snprintf(buffer, sizeof buffer, "%.*g", digits, value);
    return buffer;
}
std::string text(const json::Value& value, int digits = 4) { return value.isNull() ? "-" : text(value.number(), digits); }
Trace points(std::string label, std::vector<double> x, std::vector<double> y, std::string color, std::string shape, double scale = 1.3) {
    Trace t; t.label = std::move(label); t.x = std::move(x); t.y = std::move(y); t.color = std::move(color);
    t.lineStyle = "none"; t.marker = true; t.markerShape = std::move(shape); t.markerScale = scale;
    return t;
}
Trace circle(std::string label, double r, std::string color) {
    Trace t; t.label = std::move(label); t.color = std::move(color); t.lineStyle = "dash";
    for (int k = 0; k <= 360; ++k) { t.x.push_back(r * std::cos(k * kPi / 180)); t.y.push_back(r * std::sin(k * kPi / 180)); }
    return t;
}
Figure figure(std::string kind, std::string title, std::string x, std::string y, bool square = false) {
    Figure f; f.kind = std::move(kind); f.title = std::move(title); f.xLabel = std::move(x); f.yLabel = std::move(y); f.square = square;
    f.legendPlacement = "bottom"; f.automaticInset = false;
    return f;
}

Figure spectrumFigure(const json::Value& d, const json::Value& s, const json::Value& cycles) {
    const auto& space = s.at("space");
    auto f = figure("phase", "Spectrum on " + space.at("label").string(), "Re", "Im", true);
    if (const auto& p = s.at("pseudospectrum"); !p.isNull()) {
        const auto re = numbers(p.at("points").at("real")), im = numbers(p.at("points").at("imag"));
        dynsyslab::core::Pseudospectrum pseudo;
        pseudo.definition = p.at("definition").string(); pseudo.scope = p.at("scope").string();
        for (std::size_t k = 0; k < re.size(); ++k) pseudo.grid.emplace_back(re[k], im[k]);
        pseudo.minimum = numbers(p.at("minimum"));
        auto spectrum = dynsyslab::core::Spectrum::fromDiscreteMultipliers({1.0}, 1.0);
        spectrum.setPseudospectrum(pseudo);
        std::string why;
        if (auto heat = pseudospectrumTrace(spectrum, true, 1.0, why)) {
            f.traces.push_back(std::move(*heat));
            f.colorLabel = "log10 residual";
        } else f.notes.push_back(why);
    }
    f.traces.push_back(circle("unit circle", 1, kGrey));
    const auto& e = s.at("essential");
    const double r = e.at("radius").number();
    if (e.at("status").string() != "none" && r > 0)
        f.traces.push_back(circle("essential radius " + text(r, 3), r, kRed));
    std::vector<double> sx, sy, ux, uy, ax, ay;
    for (const auto& p : s.at("eigenpairs").array()) {
        const double x = p.at("real").number(), y = p.at("imag").number();
        if (p.at("inside_essential").boolean()) { ax.push_back(x); ay.push_back(y); }
        else if (p.at("stable").boolean()) { sx.push_back(x); sy.push_back(y); }
        else { ux.push_back(x); uy.push_back(y); }
    }
    if (!sx.empty()) f.traces.push_back(points("stable", sx, sy, kBlue, "star", 1.5));
    if (!ux.empty()) f.traces.push_back(points("unverified", ux, uy, kGold, "cross"));
    if (!ax.empty()) f.traces.push_back(points("artefact, inside the essential radius", ax, ay, kGrey, "cross"));
    const auto& map = d.at("map");
    const auto& exact = map.at("exact_resonances");
    const auto geometry = map.at("exact_geometry").string();
    if (!exact.isNull() && !exact.at("real").array().empty() && (geometry.empty() || geometry == space.at("geometry").string())) {
        auto ex = numbers(exact.at("real")), ey = numbers(exact.at("imag"));
        f.traces.push_back(points("exact", ex, ey, kRed, "open-circle", 1.6));
    }
    if (!cycles.isNull()) {
        std::vector<double> cx, cy;
        for (const auto& c : cycles.at("cross_check").array()) { cx.push_back(c.at("real").number()); cy.push_back(c.at("imag").number()); }
        if (!cx.empty()) f.traces.push_back(points("cycle expansion", cx, cy, kInk, "diamond", 1.1));
    }
    f.focusX = std::make_pair(-1.15, 1.15);
    f.focusY = std::make_pair(-1.15, 1.15);
    return f;
}

Figure densityFigure(const json::Value& s) {
    const auto gx = numbers(s.at("grid_x")), gy = numbers(s.at("grid_y"));
    const auto& densities = s.at("densities").array();
    if (gy.empty()) {
        auto f = figure("time", "Densities and resonant states (real part)", "x", "density");
        const char* colors[] = {kInk, kBlue, kRed, kGold};
        for (std::size_t k = 0; k < densities.size(); ++k) {
            Trace t; t.label = "eigenvector " + std::to_string(k + 1); t.x = gx; t.y = numbers(densities[k].at("real"));
            t.color = colors[k % 4]; t.lineStyle = "solid";
            f.traces.push_back(std::move(t));
        }
        f.valueScale = "linear";
        return f;
    }
    auto f = figure("heatmap", "Invariant density", "x", "y", true);
    if (!densities.empty()) {
        Trace heat; heat.heatmap = true; heat.label = "density"; heat.colorMap = "viridis";
        const auto re = numbers(densities[0].at("real"));
        // The 2-D Fourier density is a truncated distribution near 1; its deviation from the mean shows the structure.
        double mean = 0;
        for (double v : re) mean += v / double(re.size());
        for (double v : re) heat.z.push_back(v - mean);
        heat.x = gx; heat.y = gy; heat.zShape = {int(gy.size()), int(gx.size())};
        f.traces.push_back(std::move(heat));
        f.colorLabel = "density - mean";
    }
    return f;
}

Figure tableFigure(const json::Value& s) {
    auto f = figure("table", "Eigenpairs on " + s.at("space").at("label").string(), "", "");
    const auto& e = s.at("essential");
    f.table.push_back({"discretization", s.at("discretization").string() + ", " + text(s.at("dimension"), 6) + " functions"});
    f.table.push_back({"essential radius", text(e.at("radius")) + " (" + e.at("status").string() + "): " + e.at("formula").string()
                                               + "; " + e.at("reference").string()});
    if (!s.at("exact_error").isNull()) f.table.push_back({"distance to exact resonances", text(s.at("exact_error"), 3)});
    int k = 1;
    for (const auto& p : s.at("eigenpairs").array()) {
        std::string flags = p.at("inside_essential").boolean() ? "artefact" : p.at("stable").boolean() ? "stable" : "unverified";
        f.table.push_back({"lambda_" + std::to_string(k++), text(p.at("real"), 8) + (p.at("imag").number() < 0 ? " - " : " + ")
                               + text(std::abs(p.at("imag").number()), 8) + "i  |" + text(p.at("modulus"), 6) + "|  drift "
                               + text(p.at("drift"), 2) + ", noise " + text(p.at("noise_shift"), 2) + ", residual "
                               + text(p.at("residual"), 2) + "  " + flags});
    }
    for (const auto& n : s.at("notes").array()) f.table.push_back({"note", n.string()});
    return f;
}
}  // namespace

bool isTransferOperatorDocument(const std::string& schema) { return schema == "dynsyslab.transfer-operator/v1"; }

Payload buildTransferOperatorPayload(const json::Value& d, const std::string& source) {
    const auto& map = d.at("map");
    std::string title = map.at("label").string(map.at("name").string());
    std::string values;
    if (const auto* object = std::get_if<json::Value::Object>(&map.at("parameters").storage()))
        for (const auto& [key, value] : *object) values += (values.empty() ? "" : ", ") + key + " = " + text(value, 6);
    if (!values.empty()) title += " (" + values + ")";
    Payload p{source, "transfer-operator", title, 2};
    for (const auto& s : d.at("spectra").array()) {
        p.figures.push_back(spectrumFigure(d, s, d.at("cycle_expansion")));
        p.figures.push_back(densityFigure(s));
        p.figures.push_back(tableFigure(s));
    }
    if (const auto& r = d.at("resdmd"); !r.isNull()) {
        auto f = figure("phase", "Koopman on L2 by ResDMD (" + r.at("dictionary").string() + ")", "Re", "Im", true);
        f.traces.push_back(circle("unit circle", 1, kGrey));
        f.traces.push_back(points("eigenvalues", numbers(r.at("eigenvalues").at("real")), numbers(r.at("eigenvalues").at("imag")), kBlue, "star"));
        f.notes.push_back(r.at("note").string());
        p.figures.push_back(std::move(f));
    }
    for (auto& f : p.figures) f.settingsName = "transfer_operator." + f.title.substr(0, f.title.find(' '));
    return p;
}

}  // namespace dsl
