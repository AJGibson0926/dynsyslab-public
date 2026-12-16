// What LoopPanel draws, without a window: the analysis's plots by tab, and its margins in words.
#include "dynsyslab_viewer/LoopPanel.hpp"

#include "LinearSystemsLoopPayload.hpp"
#include "LoopAlongTargetPayload.hpp"

#include <dynsyslab/core/Archive.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

namespace dsl {
namespace {
std::string text(double v) { char out[32]; std::snprintf(out, sizeof out, "%.3g", v); return out; }

// The margins of a single loop as a table beside its sensitivities.
Figure marginTable(const json::Value& loop) {
    Figure f;
    f.kind = "table";
    f.title = "Margins";
    const auto row = [&](const char* name, const char* key, const char* unit, const char* unlimited = "unlimited") {
        const double v = loop.at(key).number(std::numeric_limits<double>::infinity());
        f.table.push_back({name, std::isfinite(v) && v != 0 ? text(v) + unit : unlimited});
    };
    f.table.push_back({"Closed loop", loop.at("closed_loop_stable").boolean(false) ? "stable" : "unstable"});
    row("Gain margin (largest factor)", "gain_margin_upper", "x");
    row("Gain margin (smallest factor)", "gain_margin_lower", "x", "none");
    row("Phase margin", "phase_margin_deg", " deg");
    row("Delay margin", "delay_margin", "");
    row("Gain crossover frequency", "gain_crossover", " rad / time", "none");
    row("Phase crossover frequency", "phase_crossover", " rad / time", "none");
    row("Distance to -1, min |1 + L|", "minimum_return_difference", "");
    row("Disk phase margin", "disk_phase_margin_deg", " deg");
    row("Peak sensitivity max |S|", "sensitivity_peak", "");
    row("Peak complementary sensitivity max |T|", "complementary_sensitivity_peak", "");
    row("Delay of the sampled input", "input_delay", "", "none");
    double slowest = -std::numeric_limits<double>::infinity();
    for (const auto& p : loop.at("closed_loop_poles").array()) slowest = std::max(slowest, p.array().at(0).number());
    if (std::isfinite(slowest)) f.table.push_back({"Slowest pole, max Re s", text(slowest)});
    return f;
}
// The poles of one loop, closed and open.
Figure polePlane(const json::Value& loop) {
    Figure f;
    f.kind = "loop_poles";
    f.title = "Poles of the loop";
    f.xLabel = "Re s";
    f.yLabel = "Im s";
    const auto add = [&](const char* key, const char* label, const char* color, const char* shape) {
        Trace t;
        t.label = label; t.color = color; t.lineStyle = "none"; t.marker = true; t.markerShape = shape; t.markerScale = 1.5;
        for (const auto& p : loop.at(key).array()) { t.x.push_back(p.array().at(0).number()); t.y.push_back(p.array().at(1).number()); }
        if (!t.x.empty()) f.traces.push_back(std::move(t));
    };
    add("open_loop_poles", "open loop", "#5A6B7B", "open-circle");
    add("closed_loop_poles", "closed loop", "#0B6FBF", "circle");
    return f;
}

void replaceAll(std::string& text, const std::string& old, const std::string& now) {
    for (auto at = text.find(old); at != std::string::npos; at = text.find(old, at + now.size())) text.replace(at, old.size(), now);
}

// The frequencies that decide the margins, the phase of a single loop on the branch (-360, 0] deg at the gain crossover (an
// unstable open-loop pole or a delay leaves the unwrapped phase whole turns away; loops along a target are already there), and the Nyquist plane with equal scales, so that the circle
// |1 + L| = 1 is one.
void frameFigures(Payload& payload, const json::Value& meta) {
    double crossover = 0, last = 0;
    for (const auto& name : meta.at("loop_names").array()) {
        const auto& loop = meta.at("loop_robustness").at(name.string());
        crossover = std::max(crossover, loop.at("gain_crossover").number(0.0));
        last = std::max({last, loop.at("gain_crossover").number(0.0), loop.at("phase_crossover").number(0.0)});
    }
    const bool along = isAlongTarget(meta);
    for (auto& figure : payload.figures) {
        if (figure.kind == "three_d") continue;
        for (auto* label : {&figure.title, &figure.xLabel, &figure.yLabel}) {
            replaceAll(*label, "log10 omega", "log_{10} \\omega");
            replaceAll(*label, "(j omega)", "(j\\omega)");
        }
        double low = std::numeric_limits<double>::infinity(), high = -low, bottom = low, top = high;
        const bool nyquist = figure.kind.find("nyquist") != std::string::npos && !figure.focusX;
        for (const auto& trace : figure.traces) {
            for (const double x : trace.x) if (std::isfinite(x)) { low = std::min(low, x); high = std::max(high, x); }
            if (nyquist) for (const double y : trace.y) if (std::isfinite(y)) { bottom = std::min(bottom, y); top = std::max(top, y); }
        }
        if (nyquist && high > low && top > bottom) {
            const double half = 0.53 * std::max(high - low, top - bottom), x = (low + high) / 2, y = (bottom + top) / 2;
            figure.square = true;
            figure.focusX = std::pair{x - half, x + half};
            figure.focusY = std::pair{y - half, y + half};
        }
        if (figure.xLabel.find("omega") == std::string::npos || !(last > 0)) continue;
        const double at = std::log10(crossover);
        if (figure.kind.find("phase") != std::string::npos && crossover > 0 && !along) for (auto& trace : figure.traces) {
            if (trace.x.size() < 3) continue;   // a guide line
            const auto nearest = std::min_element(trace.x.begin(), trace.x.end(), [&](double a, double b) { return std::abs(a - at) < std::abs(b - at); });
            const double turns = std::ceil(trace.y[std::size_t(nearest - trace.x.begin())] / 360.0);
            for (double& y : trace.y) y -= 360.0 * turns;
        }
        if (const double end = std::log10(3 * last); end > low && end < high) figure.focusX = std::pair{low, end};
        if (meta.at("loop_names").array().size() == 1 && std::count_if(figure.traces.begin(), figure.traces.end(), [](const Trace& t) { return !t.label.empty(); }) == 1)
            figure.legendPlacement = "none";
        if (figure.kind.rfind("loop_bode", 0) == 0) {   // what the margins are measured from
            Trace guide;
            const double level = figure.kind.find("phase") != std::string::npos ? -180.0 : 0.0;
            guide.x = {low, high}; guide.y = {level, level};
            guide.color = "#8A98A5"; guide.lineStyle = "dash";
            figure.traces.insert(figure.traces.begin(), std::move(guide));
        }
    }
}
}  // namespace

static Payload tabFigures(const dynsyslab::core::NpzRecord& record, const json::Value& meta, LoopTab tab, bool surface) {
    const std::filesystem::path source = "controller loop";
    const bool along = isAlongTarget(meta);
    const auto view = [&](const char* name) {
        const auto sheet = std::string(name) + "_surface";
        if (along && surface && isAlongTargetView(sheet)) try { return buildAlongTargetPayload(source, sheet, record, meta); }
        catch (const std::exception&) {}   // too few times or frequencies in common: the curves
        return along ? buildAlongTargetPayload(source, name, record, meta) : buildClassicalLinearSystemsPayload(source, name, record, meta);
    };
    Payload out;
    switch (tab) {
    case LoopTab::margins:
        if (along) return view("loop_margins");
        out = view("sensitivity");
        out.figures.insert(out.figures.begin(), marginTable(meta.at("loop_robustness").at(meta.at("loop_names").array().at(0).string())));
        out.figures.resize(std::min<std::size_t>(2, out.figures.size()));
        break;
    case LoopTab::bode: out = view("loop_bode"); break;
    case LoopTab::nyquist: return view("nyquist");
    case LoopTab::poles:
        if (along) return view("loop_poles");
        out.figures.push_back(polePlane(meta.at("loop_robustness").at(meta.at("loop_names").array().at(0).string())));
        try { for (auto& figure : view("root_locus").figures) out.figures.push_back(std::move(figure)); }
        catch (const std::exception&) {}   // a sampled loop has a delay, and no root locus
        break;
    case LoopTab::sensitivity: out = view(along ? "sensitivity" : "gang_of_four"); break;
    case LoopTab::overview: {
        out = view("loop_bode");
        out.figures.resize(std::min<std::size_t>(2, out.figures.size()));
        auto nyquist = view("nyquist");
        if (!nyquist.figures.empty()) out.figures.push_back(std::move(nyquist.figures.front()));
        if (!along) out.figures.push_back(polePlane(meta.at("loop_robustness").at(meta.at("loop_names").array().at(0).string())));
        else try {   // a loop on a window of measurements has delays, and no poles to list
            auto poles = view("loop_poles");
            for (std::size_t k = 0; k < poles.figures.size() && (k == 0 || poles.figures[k].subplots); ++k) {   // every region of the plane
                poles.figures[k].gridSpan = 1;
                out.figures.push_back(poles.figures[k]);
            }
        } catch (const std::exception&) {}
        for (auto& figure : out.figures) figure.dashboardPage = 0;
        out.pageLabels.clear();
        break;
    }
    }
    out.columns = 2;
    return out;
}

Payload loopTabPayload(const dynsyslab::core::NpzRecord& record, const json::Value& meta, LoopTab tab, bool surface) {
    auto out = tabFigures(record, meta, tab, surface);
    frameFigures(out, meta);
    return out;
}

bool loopTabHasSurface(const json::Value& meta, LoopTab tab) {
    return isAlongTarget(meta) && tab != LoopTab::margins && tab != LoopTab::poles;
}

// Whether errors decay along the moving target, which decides; empty when the target does not move.
static std::string movingText(const json::Value& meta) {
    const auto& moving = meta.at("moving_loop");
    if (moving.isNull()) return {};
    if (moving.at("rate").isNull()) return "Along the moving target: not known (" + moving.at("reason").string() + ").  ";
    const double rate = moving.at("rate").number();
    const std::string over = moving.at("periodic").boolean(false) ? " (Floquet, over a period of " + text(moving.at("span").number()) + ")"
        : " on average from t = " + text(moving.at("start").number()) + " to " + text(moving.at("start").number() + moving.at("span").number());
    return (rate < 0 ? "Stable along the moving target: small errors decay at the rate " : "Unstable along the moving target: errors grow at the rate ")
        + text(std::abs(rate)) + over + ".  ";
}

std::string loopMarginsText(const json::Value& meta) {
    struct Worst { double value = std::numeric_limits<double>::infinity(), time = 0; } phase, gain, delay, distance;
    std::size_t total = 0, stable = 0;
    double slowest = -std::numeric_limits<double>::infinity();
    for (const auto& name : meta.at("loop_names").array()) {
        const auto& loop = meta.at("loop_robustness").at(name.string());
        ++total;
        stable += loop.at("closed_loop_stable").boolean(false) ? 1 : 0;
        const double t = loop.at("time").number(0.0);
        const auto take = [&](Worst& worst, const char* key) {
            if (const double v = loop.at(key).number(std::numeric_limits<double>::infinity()); v < worst.value) worst = {v, t};
        };
        take(phase, "phase_margin_deg"); take(gain, "gain_margin_upper"); take(delay, "delay_margin"); take(distance, "minimum_return_difference");
        for (const auto& p : loop.at("closed_loop_poles").array()) slowest = std::max(slowest, p.array().at(0).number());
    }
    const bool one = total == 1;
    const auto show = [&](const char* label, const Worst& w, const char* unit) {
        return std::string(";  ") + label + " " + (!std::isfinite(w.value) ? std::string("unlimited")
            : text(w.value) + unit + (one ? "" : " at t = " + text(w.time)));
    };
    const auto moving = movingText(meta);
    std::string out = one ? (stable ? "Stable" : "Unstable")
        : (moving.empty() ? "" : "Frozen at one time: ") + std::string(stable == total ? (moving.empty() ? "Stable" : "stable") + std::string(" at all ") + std::to_string(total)
            : (moving.empty() ? "Unstable" : "unstable") + std::string(" at ") + std::to_string(total - stable) + " of " + std::to_string(total)) + " times along the target";
    if (!one) out += ".  Smallest margins";
    out += show("gain margin", gain, "x") + show("phase margin", phase, " deg") + show("delay margin", delay, "") + show("min |1 + L|", distance, "");
    if (std::isfinite(slowest)) out += ";  slowest pole Re s = " + text(slowest);
    if (const auto at = out.find("margins;  "); at != std::string::npos) out.replace(at, 10, "margins: ");
    return moving + out;
}

}  // namespace dsl
