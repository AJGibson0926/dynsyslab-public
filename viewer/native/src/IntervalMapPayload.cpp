// Viewer pages of the one-dimensional map queries (workflow IntervalMapQueries.cpp, InvariantDensityQuery.cpp;
// docs/architecture/ERGODIC_THEORY.md). The numbers are the query's; the Viewer only arranges them.
//   dynsyslab.interval-map-orbit/v1    cobweb, orbit, running Birkhoff and Lyapunov averages, recurrence plot
//   dynsyslab.interval-map-diagram/v1  orbit (bifurcation) diagram, Lyapunov exponent and topological entropy against the
//                                      parameter with their exact values, rotation number of circle maps
//   dynsyslab.invariant-density/v1     density (Ulam, orbit histogram, exact), transfer-operator spectrum, correlation
//                                      decay, return times against the exponential law, entropy growth, Pesin table
#include "IntervalMapPayload.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>

namespace dsl {
namespace {
namespace json = dynsyslab::core::json;
constexpr const char* kInk = "#1f2933";
constexpr const char* kBlue = "#0072B2";
constexpr const char* kRed = "#C52B24";
constexpr const char* kGold = "#B57B00";
constexpr const char* kGrey = "#8a8f98";

std::vector<double> numbers(const json::Value& value) {
    std::vector<double> out;
    for (const auto& item : value.array()) out.push_back(item.isNull() ? std::nan("") : item.number());
    return out;
}
Trace line(std::string label, std::vector<double> x, std::vector<double> y, std::string color, std::string style = "solid") {
    Trace t; t.label = std::move(label); t.x = std::move(x); t.y = std::move(y); t.color = std::move(color); t.lineStyle = std::move(style);
    return t;
}
Trace dots(std::string label, std::vector<double> x, std::vector<double> y, std::string color, double scale = 1) {
    auto t = line(std::move(label), std::move(x), std::move(y), std::move(color), "none");
    t.marker = true; t.markerScale = scale;
    return t;
}
Figure figure(std::string kind, std::string title, std::string x, std::string y, bool square = false) {
    Figure f; f.kind = std::move(kind); f.title = std::move(title); f.xLabel = std::move(x); f.yLabel = std::move(y); f.square = square;
    f.legendPlacement = "bottom";
    f.automaticInset = false;
    return f;
}
std::string text(double value, int digits = 6) {
    if (!std::isfinite(value)) return std::isinf(value) ? "infinite" : "-";
    char buffer[64];
    std::snprintf(buffer, sizeof buffer, "%.*g", digits, value);
    return buffer;
}
std::string text(const json::Value& value, int digits = 6) {
    if (value.isNull()) return "-";
    if (const auto* b = std::get_if<bool>(&value.storage())) return *b ? "yes" : "no";
    return text(value.number(), digits);
}
std::string mapTitle(const json::Value& map) {
    std::string title = map.at("label").string(map.at("name").string());
    std::string values;
    if (const auto* object = std::get_if<json::Value::Object>(&map.at("parameters").storage()))
        for (const auto& [key, value] : *object) values += (values.empty() ? "" : ", ") + key + " = " + text(value, 8);
    return values.empty() ? title : title + " (" + values + ")";
}
void addExactLine(Figure& f, const json::Value& value, double x0, double x1, const std::string& label) {
    if (value.isNull()) return;
    f.traces.push_back(line(label + " " + text(value), {x0, x1}, {value.number(), value.number()}, kRed, "dash"));
}
std::pair<double, double> domain(const json::Value& map) {
    const auto d = numbers(map.at("domain"));
    return d.size() == 2 ? std::make_pair(d[0], d[1]) : std::make_pair(0.0, 1.0);
}
// The graph of f with the diagonal.
Figure graphFigure(const json::Value& d, const std::string& title) {
    auto f = figure("phase", title, "x_n", "x_{n+1}", true);
    const auto [lo, hi] = domain(d.at("map"));
    f.traces.push_back(line("diagonal", {lo, hi}, {lo, hi}, kGrey, "dash"));
    f.traces.push_back(line("f", numbers(d.at("graph").at("x")), numbers(d.at("graph").at("y")), kInk));
    f.focusX = std::make_pair(lo, hi);
    f.focusY = std::make_pair(lo, hi);
    return f;
}

void orbitPages(const json::Value& d, Payload& p) {
    const auto& map = d.at("map");
    auto cobweb = graphFigure(d, "Cobweb");
    cobweb.traces.push_back(line("cobweb", numbers(d.at("cobweb").at("x")), numbers(d.at("cobweb").at("y")), kBlue));
    cobweb.traces.back().lineWidthPoints = 0.8;
    cobweb.traces.push_back(dots("x_0", {d.at("start").number()}, {d.at("start").number()}, kRed, 1.4));
    p.figures.push_back(std::move(cobweb));

    const auto orbit = numbers(d.at("orbit"));
    std::vector<double> n(orbit.size());
    for (std::size_t i = 0; i < n.size(); ++i) n[i] = double(i);
    auto series = figure("time", "Orbit", "n", "x_n");
    series.traces.push_back(dots("x_n", n, orbit, kBlue, 0.5));
    if (orbit.size() <= 400) series.traces.push_back(line("", n, orbit, kBlue));
    p.figures.push_back(std::move(series));

    auto averages = figure("time", "Running averages", "n", "average");
    for (const auto& [key, label, color] : {std::tuple{"birkhoff", "Birkhoff average of x", kBlue},
                                            std::tuple{"lyapunov", "Lyapunov exponent", kGold}}) {
        const auto& b = d.at(key);
        averages.traces.push_back(line(label, numbers(b.at("checkpoints")), numbers(b.at("running")), color));
    }
    const auto checkpoints = numbers(d.at("lyapunov").at("checkpoints"));
    if (!checkpoints.empty()) addExactLine(averages, map.at("exact").at("lyapunov"), checkpoints.front(), checkpoints.back(), "exact \\lambda");
    averages.valueScale = "linear";
    averages.notes.push_back("\\lambda = " + text(d.at("lyapunov").at("mean")) + " +/- " + text(d.at("lyapunov").at("standard_error"), 2)
                             + (d.at("lyapunov").at("converged").boolean() ? "" : " (not settled)"));
    if (!d.at("rotation_number").isNull()) averages.notes.push_back("rotation number " + text(d.at("rotation_number"), 10));
    p.figures.push_back(std::move(averages));

    const auto& r = d.at("recurrence");
    const auto cells = static_cast<std::size_t>(r.at("cells").number());
    const double size = r.at("size").number();
    if (cells > 0) {
        Trace heat; heat.heatmap = true; heat.label = "recurrent fraction";
        heat.z = numbers(r.at("image"));
        heat.zShape = {static_cast<int>(cells), static_cast<int>(cells)};
        for (std::size_t i = 0; i < cells; ++i) heat.x.push_back((double(i) + 0.5) * size / double(cells));
        heat.y = heat.x;
        heat.colorMap = "viridis";
        auto f = figure("heatmap", "Recurrence plot", "i", "j", true);
        f.colorLabel = "|x_i - x_j| < " + text(r.at("epsilon"), 3);
        f.traces.push_back(std::move(heat));
        f.notes = {"RR " + text(r.at("recurrence_rate"), 3) + ", DET " + text(r.at("determinism"), 3) + ", L " + text(r.at("mean_diagonal"), 3)
                   + ", L_{max} " + text(r.at("longest_diagonal"), 6) + ", ENTR " + text(r.at("diagonal_entropy"), 3)};
        p.figures.push_back(std::move(f));
    }
}

void diagramPages(const json::Value& d, Payload& p) {
    const auto parameter = d.at("parameter").string();
    const auto values = numbers(d.at("values"));
    const auto& orbits = d.at("orbits").array();
    std::vector<double> x, y;
    for (std::size_t i = 0; i < orbits.size() && i < values.size(); ++i)
        for (const auto& v : orbits[i].array()) if (!v.isNull()) { x.push_back(values[i]); y.push_back(v.number()); }
    auto diagram = figure("phase", "Orbit diagram", parameter, "x");
    diagram.traces.push_back(dots("orbit after the transient", x, y, kInk, 0.3));
    diagram.legendPlacement = "none";
    p.figures.push_back(std::move(diagram));

    auto lyapunov = figure("time", "Lyapunov exponent", parameter, "\\lambda");
    lyapunov.traces.push_back(line("orbit average", values, numbers(d.at("lyapunov")), kBlue));
    lyapunov.traces.push_back(line("exact", values, numbers(d.at("exact_lyapunov")), kRed, "dash"));
    if (!values.empty()) lyapunov.traces.push_back(line("", {values.front(), values.back()}, {0, 0}, kGrey, "dot"));
    lyapunov.valueScale = "linear";
    p.figures.push_back(std::move(lyapunov));

    if (!d.at("topological_entropy").isNull()) {
        auto entropy = figure("time", "Topological entropy (" + d.at("entropy_method").string() + ")", parameter, "h_{top}");
        entropy.traces.push_back(line("computed", values, numbers(d.at("topological_entropy")), kGold));
        entropy.traces.push_back(line("exact", values, numbers(d.at("exact_entropy")), kRed, "dash"));
        entropy.valueScale = "linear";
        if (d.at("entropy_method").string() == "laps")
            entropy.notes.push_back("lap growth ln(l_n / l_{n-1}) after the last iterate; polynomial lap growth (a circle homeomorphism) reads as about 1/n");
        p.figures.push_back(std::move(entropy));
    }
    if (!d.at("rotation_number").isNull()) {
        auto rotation = figure("time", "Rotation number (devil's staircase)", parameter, "\\rho");
        rotation.traces.push_back(line("rho", values, numbers(d.at("rotation_number")), kBlue));
        rotation.valueScale = "linear";
        p.figures.push_back(std::move(rotation));
    }
}

void densityPages(const json::Value& d, Payload& p) {
    const auto& map = d.at("map");
    const auto centres = numbers(d.at("centres"));
    auto density = figure("time", "Invariant density", "x", "density");
    density.traces.push_back(dots("orbit histogram", centres, numbers(d.at("histogram")), kGrey, 0.6));
    density.traces.push_back(line("Ulam", centres, numbers(d.at("ulam_density")), kBlue));
    if (!d.at("exact_density").isNull())
        density.traces.push_back(line("exact: " + map.at("exact").at("density_formula").string(), centres, numbers(d.at("exact_density")), kRed, "dash"));
    density.valueScale = "linear";
    if (!d.at("ulam_l1_error").isNull())
        density.notes.push_back("L1 error: Ulam " + text(d.at("ulam_l1_error"), 3) + ", histogram " + text(d.at("histogram_l1_error"), 3));
    p.figures.push_back(std::move(density));

    auto spectrum = figure("phase", "Transfer operator spectrum (Ulam, " + text(d.at("spectrum").at("bins"), 5) + " bins)", "Re", "Im", true);
    std::vector<double> cx, cy;
    for (int k = 0; k <= 360; ++k) { cx.push_back(std::cos(k * 3.14159265358979 / 180)); cy.push_back(std::sin(k * 3.14159265358979 / 180)); }
    spectrum.traces.push_back(line("unit circle", cx, cy, kGrey, "dash"));
    spectrum.traces.push_back(dots("eigenvalues", numbers(d.at("spectrum").at("real")), numbers(d.at("spectrum").at("imag")), kBlue, 1.3));
    spectrum.notes.push_back("|\\lambda_2| = " + text(d.at("spectrum").at("second_modulus"), 4));
    p.figures.push_back(std::move(spectrum));

    const auto& c = d.at("correlations");
    auto correlations = figure("time", "Decay of correlations of " + c.at("observable").string(), "lag k", "|\\rho(k)|");
    auto lags = numbers(c.at("lags"));
    auto rho = numbers(c.at("values"));
    for (auto& v : rho) v = std::abs(v);
    correlations.traces.push_back(dots("|\\rho(k)|", lags, rho, kBlue, 0.9));
    if (!lags.empty()) {
        correlations.traces.push_back(line("noise 3/\\sqrt{N}", {lags.front(), lags.back()}, {c.at("noise").number(), c.at("noise").number()}, kGrey, "dash"));
        if (!c.at("spectral_rate").isNull()) {
            std::vector<double> predicted;
            for (const double k : lags) predicted.push_back(std::exp(-c.at("spectral_rate").number() * k));
            correlations.traces.push_back(line("|\\lambda_2|^k", lags, predicted, kRed, "dash"));
        }
    }
    correlations.valueScale = "log";
    correlations.notes.push_back(c.at("fitted_lags").number() < 2 ? std::string("correlations fall below the noise at once")
        : "fitted rate " + text(c.at("exponential_rate"), 4) + ", power " + text(c.at("power_exponent"), 4));
    p.figures.push_back(std::move(correlations));

    const auto& r = d.at("returns");
    const auto edges = numbers(r.at("histogram_edges"));
    const auto counts = numbers(r.at("histogram"));
    auto returns = figure("time", "Return times to [" + text(r.at("set").array()[0], 3) + ", " + text(r.at("set").array()[1], 3) + ")",
                          "t\\mu(A)", "density");
    std::vector<double> mids, law;
    for (std::size_t i = 0; i + 1 < edges.size() && i < counts.size(); ++i) {
        mids.push_back(0.5 * (edges[i] + edges[i + 1]));
        law.push_back(std::exp(-mids.back()));
    }
    returns.traces.push_back(dots("returns", mids, std::vector<double>(counts.begin(), counts.begin() + mids.size()), kBlue, 0.9));
    returns.traces.push_back(line("exponential law e^{-s}", mids, law, kRed, "dash"));
    returns.valueScale = "linear";
    returns.notes.push_back("mean return " + text(r.at("mean_return"), 5) + ", Kac 1/\\mu(A) = " + text(r.at("kac_prediction"), 5));
    p.figures.push_back(std::move(returns));

    const auto& e = d.at("entropy");
    auto growth = figure("time", "Entropy growth", "n", "rate");
    const auto blockRates = numbers(e.at("block_rates"));
    std::vector<double> n(blockRates.size());
    for (std::size_t i = 0; i < n.size(); ++i) n[i] = double(i + 1);
    growth.traces.push_back(line("block entropy H_n - H_{n-1}", n, blockRates, kBlue));
    if (!e.at("lap_ratios").isNull()) {
        const auto ratios = numbers(e.at("lap_ratios"));
        std::vector<double> m(ratios.size());
        for (std::size_t i = 0; i < m.size(); ++i) m[i] = double(i + 1);
        growth.traces.push_back(line("lap growth ln(l_n / l_{n-1})", m, ratios, kGold));
    }
    const double last = std::max<double>(n.empty() ? 1 : n.back(), e.at("lap_ratios").isNull() ? 1 : double(e.at("lap_ratios").array().size()));
    addExactLine(growth, e.at("exact_topological"), 1, last, "exact h_{top}");
    growth.valueScale = "linear";
    growth.integerXTicks = true;
    const auto& l = d.at("lyapunov");
    if (!e.at("kneading_itinerary").isNull()) growth.caption = "kneading sequence " + e.at("kneading_itinerary").string().substr(0, 24) + "...";
    p.figures.push_back(std::move(growth));

    auto summary = figure("table", "Pesin, entropy and Kac", "", "");
    summary.table = {{"Lyapunov exponent: orbit", text(l.at("orbit").at("mean"))}, {"Lyapunov exponent: Ulam density", text(l.at("density"))},
                     {"Lyapunov exponent: exact", text(l.at("exact"))}, {"metric entropy (block)", text(e.at("metric_block"))},
                     {"Pesin gap (exponent - metric entropy)", text(l.at("pesin_gap"), 3)}, {"Pesin consistent", text(l.at("pesin_consistent"))},
                     {"topological entropy: kneading", text(e.at("kneading"))}, {"topological entropy: laps", text(e.at("laps"))},
                     {"topological entropy: exact", text(e.at("exact_topological"))},
                     {"set measure (" + r.at("measure_source").string() + ")", text(r.at("measure"), 6)},
                     {"visit fraction", text(r.at("visit_fraction"), 6)}, {"mean return", text(r.at("mean_return"), 6)},
                     {"Kac prediction", text(r.at("kac_prediction"), 6)}, {"KS distance to the exponential law", text(r.at("exponential_distance"), 3)}};
    p.figures.push_back(std::move(summary));
}

}  // namespace

bool isIntervalMapDocument(const std::string& schema) {
    return schema == "dynsyslab.interval-map-orbit/v1" || schema == "dynsyslab.interval-map-diagram/v1"
        || schema == "dynsyslab.invariant-density/v1";
}

Payload buildIntervalMapPayload(const json::Value& document, const std::string& source) {
    const auto schema = document.at("schema").string();
    const auto title = mapTitle(document.at("map"));
    Payload payload{source, schema.substr(10, schema.size() - 13), title, 2};
    if (schema == "dynsyslab.interval-map-orbit/v1") orbitPages(document, payload);
    else if (schema == "dynsyslab.interval-map-diagram/v1") diagramPages(document, payload);
    else if (schema == "dynsyslab.invariant-density/v1") densityPages(document, payload);
    else throw std::invalid_argument("not a one-dimensional map document: " + schema);
    for (auto& f : payload.figures) f.settingsName = "interval_map." + f.title.substr(0, f.title.find(' '));
    return payload;
}

}  // namespace dsl
