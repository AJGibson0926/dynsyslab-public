#include "LoopAlongTargetPayload.hpp"

#include "dynsyslab_viewer/CurveSeparation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <functional>
#include <limits>
#include <stdexcept>

namespace dsl {
namespace {

using dynsyslab::core::NpzRecord;
namespace json = dynsyslab::core::json;
using Cx = std::complex<double>;

constexpr const char* kClosed = "#004DB8";
constexpr const char* kOpen = "#5B6270";
constexpr const char* kRed = "#D8242A";
constexpr double kPi = 3.14159265358979323846;
constexpr double kNyquistRadius = 3.0;  // |L| beyond this is not drawn: stability is decided near -1
const double kNaN = std::numeric_limits<double>::quiet_NaN();

struct Loop {
    double time{}, input{};
    std::vector<double> state, w;
    std::vector<Cx> l, closed, open;
    const json::Value* summary{};
    double value(const char* key) const { return summary->at(key).number(kNaN); }
    bool stable() const { return summary->at("closed_loop_stable").boolean(false); }
};

std::string fmt(double v) { char text[32]; std::snprintf(text, sizeof text, "%.4g", v); return text; }
double db(double v) { return 20.0 * std::log10(std::max(v, 1e-300)); }

std::vector<Cx> poles(const json::Value& list) {
    std::vector<Cx> out;
    for (const auto& p : list.array()) if (p.array().size() == 2) out.emplace_back(p.array()[0].number(), p.array()[1].number());
    return out;
}

std::vector<Loop> loops(const NpzRecord& record, const json::Value& meta) {
    std::vector<Loop> out;
    for (const auto& n : meta.at("loop_names").array()) {
        const auto& summary = meta.at("loop_robustness").at(n.string());
        if (summary.at("time").isNull()) continue;
        Loop loop;
        loop.summary = &summary;
        loop.time = summary.at("time").number();
        loop.input = summary.at("input").number(kNaN);
        for (const auto& x : summary.at("state").array()) loop.state.push_back(x.number());
        const auto prefix = "loop__" + n.string() + "__";
        if (record.contains(prefix + "response")) {
            loop.w = record.at(prefix + "frequencies").doubles();
            const auto v = record.at(prefix + "response").doubles();
            for (std::size_t k = 0; k + 1 < v.size(); k += 2) loop.l.emplace_back(v[k], v[k + 1]);
        }
        loop.closed = poles(summary.at("closed_loop_poles"));
        loop.open = poles(summary.at("open_loop_poles"));
        out.push_back(std::move(loop));
    }
    std::stable_sort(out.begin(), out.end(), [](const Loop& a, const Loop& b) { return a.time < b.time; });
    return out;
}

// Time as colour: dark violet through teal to orange, every step readable on white.
std::string timeColor(double f) {
    static const double stops[5][3] = {{59, 28, 120}, {41, 90, 158}, {20, 140, 130}, {150, 150, 30}, {214, 88, 22}};
    f = std::clamp(f, 0.0, 1.0) * 4;
    const int i = std::min(3, int(f));
    char text[16];
    std::array<int, 3> c{};
    for (int k = 0; k < 3; ++k) c[k] = int(std::lround(stops[i][k] + (f - i) * (stops[i + 1][k] - stops[i][k])));
    std::snprintf(text, sizeof text, "#%02X%02X%02X", c[0], c[1], c[2]);
    return text;
}

double fraction(const std::vector<Loop>& all, std::size_t k) {
    const double a = all.front().time, b = all.back().time;
    return b > a ? (all[k].time - a) / (b - a) : 0.0;
}
// About six evenly spaced times are named in the legend.
bool named(const std::vector<Loop>& all, std::size_t k) {
    if (all.size() <= 7) return true;
    const std::size_t step = (all.size() - 1 + 5) / 6;
    return k % step == 0 || k + 1 == all.size();
}

Trace line(const std::string& label, const std::string& color, const std::string& style) {
    Trace t; t.label = label; t.color = color; t.lineStyle = style; return t;
}

// The times at which the frozen loop is unstable, shaded.
void shadeUnstable(Figure& f, const std::vector<Loop>& all) {
    for (std::size_t k = 0; k < all.size(); ++k) {
        if (all[k].stable()) continue;
        std::size_t last = k;
        while (last + 1 < all.size() && !all[last + 1].stable()) ++last;
        const double from = k ? 0.5 * (all[k - 1].time + all[k].time) : all[k].time;
        const double to = last + 1 < all.size() ? 0.5 * (all[last].time + all[last + 1].time) : all[last].time;
        f.spans.push_back({from, to, f.spans.empty() ? "frozen loop unstable" : "", kRed});
        k = last;
    }
}

// The rate at which errors really change along the moving target, beside the poles of the loops frozen in time.
void addMovingRate(Figure& f, const std::vector<Loop>& all, const json::Value& meta) {
    const auto& moving = meta.at("moving_loop");
    if (moving.isNull() || moving.at("rate").isNull()) return;
    Trace t = line("moving loop, " + fmt(moving.at("rate").number()), "#C2570C", "solid");
    t.lineWidthPoints = 2.2;
    t.x = {all.front().time, all.back().time};
    t.y = {moving.at("rate").number(), moving.at("rate").number()};
    f.traces.push_back(std::move(t));
}

struct Margin { const char *kind, *title, *label; std::function<double(const Loop&)> value; const char* unlimited; };
const std::vector<Margin>& margins() {
    static const std::vector<Margin> list{
        {"gain_margin", "Gain margin", "gain margin (dB)", [](const Loop& l) { return db(l.value("gain_margin_upper")); }, "any gain increase keeps the loop stable"},
        {"phase_margin", "Phase margin", "phase margin (deg)", [](const Loop& l) { return l.value("phase_margin_deg"); }, "no gain crossover"},
        {"delay_margin", "Delay margin", "delay margin (time units)", [](const Loop& l) { return l.value("delay_margin"); }, "no gain crossover"},
        {"return_difference", "Distance of the Nyquist curve from -1", "min |1 + L|", [](const Loop& l) { return l.value("minimum_return_difference"); }, ""},
    };
    return list;
}

double slowest(const std::vector<Cx>& p) {
    double out = kNaN;
    for (const auto z : p) if (!(z.real() <= out)) out = z.real();
    return out;
}

Payload marginFigures(Payload p, const std::vector<Loop>& all, const json::Value& meta) {
    const auto count = [&](const Margin& m, Figure& f) {  // an infinite margin is not a gap in the data: say so
        std::size_t missing = 0;
        for (const auto& loop : all) if (!std::isfinite(m.value(loop))) ++missing;
        if (missing && *m.unlimited) f.notes.push_back((missing == all.size() ? std::string("at every time: ")
            : "at " + std::to_string(missing) + " of " + std::to_string(all.size()) + " times: ") + m.unlimited);
    };
    for (const auto& m : margins()) {
        Figure f{m.kind, m.title, "t", m.label, false};
        Trace t = line("", kClosed, "solid");
        for (const auto& loop : all) { const double v = m.value(loop); t.x.push_back(loop.time); t.y.push_back(std::isfinite(v) ? v : kNaN); }
        f.traces.push_back(std::move(t));
        count(m, f);
        shadeUnstable(f, all);
        f.dashboardPage = 0;
        p.figures.push_back(std::move(f));
    }
    Figure rate{"slowest_pole", "Slowest rate (stable below 0)", "t", "rate", false};
    Trace closed = line("closed loop, frozen", kClosed, "solid"), open = line("open loop, frozen", kOpen, "dash"), zero = line("", kRed, "dot");
    for (const auto& loop : all) {
        closed.x.push_back(loop.time); closed.y.push_back(slowest(loop.closed));
        open.x.push_back(loop.time); open.y.push_back(slowest(loop.open));
        zero.x.push_back(loop.time); zero.y.push_back(0);
    }
    rate.traces = {std::move(closed), std::move(open), std::move(zero)};
    addMovingRate(rate, all, meta);
    shadeUnstable(rate, all);
    rate.dashboardPage = 0;
    p.figures.push_back(std::move(rate));
    Figure target{"target", "Target state and feedforward input", "t", "target", false};
    const char* colors[] = {kClosed, "#DE9B00", "#1E8C5A", "#7A3FB0"};
    const auto& names = meta.at("state_names").array();
    const auto stateName = [&](std::size_t j) { return j < names.size() ? names[j].string() : "x_{" + std::to_string(j + 1) + "}"; };
    const std::size_t states = all.front().state.size();
    for (std::size_t j = 0; j < states; ++j) {
        Trace t = line(stateName(j), colors[j % 4], "solid");
        for (const auto& loop : all) { t.x.push_back(loop.time); t.y.push_back(loop.state.at(j)); }
        target.traces.push_back(std::move(t));
    }
    Trace u = line("u (feedforward)", kRed, "dash");
    for (const auto& loop : all) { u.x.push_back(loop.time); u.y.push_back(loop.input); }
    target.traces.push_back(std::move(u));
    target.dashboardPage = 0;
    p.figures.push_back(std::move(target));
    p.pageLabels = {"Against time"};
    // The same margins against each state the target visits.
    for (std::size_t j = 0; j < std::min<std::size_t>(states, 4); ++j) {
        const auto [low, high] = std::minmax_element(all.begin(), all.end(), [&](const Loop& a, const Loop& b) { return a.state[j] < b.state[j]; });
        if (!(high->state[j] - low->state[j] > 1e-9 * std::max(1.0, std::abs(high->state[j])))) continue;
        for (const auto& m : margins()) {
            Figure f{std::string(m.kind) + "_state", m.title, stateName(j) + " on the target", m.label, false};
            f.legendPlacement = "none";
            Trace path = line("", kOpen, "solid"); path.opacity = 0.35;
            for (const auto& loop : all) { const double v = m.value(loop); path.x.push_back(loop.state[j]); path.y.push_back(std::isfinite(v) ? v : kNaN); }
            f.traces.push_back(std::move(path));
            for (std::size_t k = 0; k < all.size(); ++k) {
                const double v = m.value(all[k]);
                if (!std::isfinite(v)) continue;
                Trace dot = line("t = " + fmt(all[k].time), all[k].stable() ? timeColor(fraction(all, k)) : kRed, "none");
                dot.marker = true; dot.x = {all[k].state[j]}; dot.y = {v};
                f.traces.push_back(std::move(dot));
            }
            count(m, f);
            f.dashboardPage = int(p.pageLabels.size());
            p.figures.push_back(std::move(f));
        }
        p.pageLabels.push_back("Against " + stateName(j));
    }
    p.columns = 2;
    return p;
}

// Poles followed from one time to the next, each to the nearest one left; a change in their number starts new branches.
std::vector<std::vector<std::pair<std::size_t, Cx>>> branches(const std::vector<Loop>& all, std::vector<Cx> Loop::*set) {
    std::vector<std::vector<std::pair<std::size_t, Cx>>> out;
    std::vector<std::size_t> active;
    for (std::size_t k = 0; k < all.size(); ++k) {
        auto left = all[k].*set;
        if (active.size() != left.size()) {
            active.clear();
            for (const auto z : left) { active.push_back(out.size()); out.push_back({{k, z}}); }
            continue;
        }
        for (const auto b : active) {
            const auto previous = out[b].back().second;
            const auto nearest = std::min_element(left.begin(), left.end(), [&](Cx a, Cx c) { return std::abs(a - previous) < std::abs(c - previous); });
            out[b].push_back({k, *nearest});
            left.erase(nearest);
        }
    }
    return out;
}

Payload poleFigures(Payload p, const std::vector<Loop>& all, const json::Value& meta) {
    if (all.front().closed.empty()) throw std::runtime_error("This loop lists no poles");
    Figure plane{"poles_along_target", "Poles along the target (filled: closed loop, rings: open loop)", "Re s", "Im s", false};
    Figure re{"pole_real", "Real part", "t", "Re s", false}, im{"pole_imaginary", "Imaginary part", "t", "Im s", false};
    plane.legendPlacement = "right";
    const auto draw = [&](std::vector<Cx> Loop::*set, const char* name, const char* color, const char* style, const char* shape) {
        const auto tracks = branches(all, set);
        for (std::size_t b = 0; b < tracks.size(); ++b) {
            Trace path = line("", color, style), real = line(b ? "" : name, color, style), imaginary = real;
            path.opacity = 0.3;
            for (const auto& [k, z] : tracks[b]) {
                path.x.push_back(z.real()); path.y.push_back(z.imag());
                real.x.push_back(all[k].time); real.y.push_back(z.real());
                imaginary.x.push_back(all[k].time); imaginary.y.push_back(z.imag());
            }
            plane.traces.push_back(std::move(path));
            re.traces.push_back(std::move(real));
            im.traces.push_back(std::move(imaginary));
        }
        const bool closed = std::string(shape).empty();
        for (std::size_t k = 0; k < all.size(); ++k) {
            Trace dots = line(closed && named(all, k) ? "t = " + fmt(all[k].time) : "", timeColor(fraction(all, k)), "none");
            dots.marker = true; dots.markerShape = shape;
            for (const auto z : all[k].*set) { dots.x.push_back(z.real()); dots.y.push_back(z.imag()); }
            if (!dots.x.empty()) plane.traces.push_back(std::move(dots));
        }
    };
    draw(&Loop::open, "open loop", kOpen, "dash", "open-circle");
    draw(&Loop::closed, "closed loop", kClosed, "solid", "");
    const auto limits = [&] {
        double low = 0;
        for (const auto& loop : all) for (const auto z : loop.closed) low = std::max(low, std::abs(z.imag()));
        return std::max(low, 1e-6);
    }();
    Trace axis = line("", kRed, "dot"); axis.role = "guide"; axis.x = {0, 0}; axis.y = {-limits, limits};
    plane.traces.push_back(std::move(axis));
    addMovingRate(re, all, meta);
    for (auto* f : {&re, &im}) shadeUnstable(*f, all);
    plane.gridSpan = 2;
    for (auto* f : {&plane, &re, &im}) f->dashboardPage = 0;
    p.figures = separateRegions(plane);   // the branches lie far apart: each in a plot of its own
    p.figures.push_back(std::move(re));
    p.figures.push_back(std::move(im));
    p.columns = 2;
    return p;
}

std::vector<double> unwrapped(const std::vector<Cx>& v) {
    std::vector<double> out;
    for (std::size_t k = 0; k < v.size(); ++k) {
        double phase = std::arg(v[k]) * 180 / kPi;
        if (k) phase += 360 * std::round((out.back() - phase) / 360);
        out.push_back(phase);
    }
    return out;
}

// Phases of neighbouring times differ by less than a turn, so each curve starts on the branch of the one before. The same
// whole turns are then taken from all of them, which puts the middle one on (-360, 0] deg where its gain last crosses 1:
// moving each curve by itself would split neighbours into two sheets 360 deg apart.
std::vector<std::vector<double>> phases(const std::vector<std::vector<Cx>>& curves) {
    std::vector<std::vector<double>> out;
    std::vector<double> turns;
    for (const auto& curve : curves) {
        auto phase = unwrapped(curve);
        if (!out.empty() && !phase.empty() && !out.back().empty()) {
            const double shift = 360 * std::round((out.back().front() - phase.front()) / 360);
            for (auto& v : phase) v += shift;
        }
        for (std::size_t k = curve.size(); k-- > 0;)
            if (std::abs(curve[k]) >= 1) { turns.push_back(std::ceil(phase[k] / 360)); break; }
        out.push_back(std::move(phase));
    }
    if (turns.empty()) return out;
    std::nth_element(turns.begin(), turns.begin() + std::ptrdiff_t(turns.size() / 2), turns.end());
    for (auto& phase : out) for (auto& v : phase) v -= 360 * turns[turns.size() / 2];
    return out;
}

Payload overlay(Payload p, const std::string& view, const std::vector<Loop>& all) {
    std::vector<std::vector<Cx>> curves;
    for (const auto& loop : all) curves.push_back(loop.l);
    const auto phase = phases(curves);
    std::vector<Figure> figures;
    const char* frequency = "log_{10} \\omega (rad per model time unit)";
    if (view == "nyquist") {
        Figure f{"nyquist_input", "Nyquist curves along the target (|L| > " + fmt(kNyquistRadius) + " not drawn; positive frequencies)", "Re L(j\\omega)", "Im L(j\\omega)", true};
        Trace disk = line("|1 + L| = 1", kOpen, "dot");
        for (int k = 0; k <= 180; ++k) { disk.x.push_back(-1 + std::cos(2 * kPi * k / 180)); disk.y.push_back(std::sin(2 * kPi * k / 180)); }
        f.traces.push_back(std::move(disk));
        figures.push_back(std::move(f));
    } else if (view == "loop_bode") {
        figures.push_back({"loop_bode_magnitude", "Open-loop magnitude along the target", frequency, "|L| (dB)", false});
        figures.push_back({"loop_bode_phase", "Open-loop phase along the target", frequency, "phase (deg)", false});
    } else {
        figures.push_back({"sensitivity", "Sensitivity |S| = 1/|1 + L| along the target", frequency, "|S| (dB)", false});
        figures.push_back({"complementary_sensitivity", "Complementary sensitivity |T| along the target", frequency, "|T| (dB)", false});
    }
    for (std::size_t k = 0; k < all.size(); ++k) {
        const auto& loop = all[k];
        Trace a = line(named(all, k) ? "t = " + fmt(loop.time) : "", timeColor(fraction(all, k)), loop.stable() ? "solid" : "dash");
        a.lineWidthPoints = all.size() > 12 ? 1.0 : 0.0;
        Trace b = a;
        for (std::size_t i = 0; i < loop.l.size(); ++i) {
            const auto l = loop.l[i];
            if (view == "nyquist") {
                const bool keep = std::abs(l) <= kNyquistRadius;
                a.x.push_back(keep ? l.real() : kNaN); a.y.push_back(keep ? l.imag() : kNaN);
                continue;
            }
            const double x = loop.w[i] > 0 ? std::log10(loop.w[i]) : kNaN;
            a.x.push_back(x); b.x.push_back(x);
            a.y.push_back(view == "loop_bode" ? db(std::abs(l)) : db(1.0 / std::abs(1.0 + l)));
            b.y.push_back(view == "loop_bode" ? phase[k][i] : db(std::abs(l / (1.0 + l))));
        }
        figures[0].traces.push_back(std::move(a));
        if (figures.size() > 1) figures[1].traces.push_back(std::move(b));
    }
    if (view == "nyquist") {
        Trace critical = line("-1", kRed, "none"); critical.marker = true; critical.markerShape = "cross"; critical.x = {-1}; critical.y = {0};
        figures[0].traces.push_back(std::move(critical));
    }
    for (auto& f : figures) { f.legendPlacement = "right"; f.automaticInset = false; p.figures.push_back(std::move(f)); }
    return p;
}

// Every loop on one logarithmic frequency grid, for the surfaces (times x frequencies).
struct Sheet { std::vector<double> w, time; std::vector<std::vector<Cx>> l; };
Sheet sheet(const std::vector<Loop>& all, std::size_t count) {
    Sheet s;
    double low = 0, high = std::numeric_limits<double>::infinity();
    std::vector<const Loop*> kept;
    for (const auto& loop : all) {
        const auto first = std::find_if(loop.w.begin(), loop.w.end(), [](double w) { return w > 0; });
        if (first == loop.w.end() || loop.l.size() != loop.w.size()) continue;
        low = std::max(low, *first); high = std::min(high, loop.w.back());
        kept.push_back(&loop);
    }
    // Past three times the last frequency that decides a margin the loop only rolls off.
    double last = 0;
    for (const auto* loop : kept) for (const char* key : {"gain_crossover", "phase_crossover"})
        if (const double w = loop->value(key); std::isfinite(w)) last = std::max(last, w);
    if (3 * last > 10 * low) high = std::min(high, 3 * last);
    if (kept.size() < 2 || !(high > low)) throw std::runtime_error("A surface needs loops at two or more times");
    for (std::size_t i = 0; i < count; ++i) s.w.push_back(low * std::pow(high / low, double(i) / double(count - 1)));
    for (const auto* loop : kept) {
        std::vector<Cx> row;
        for (const double w : s.w) {
            const auto next = std::clamp<std::ptrdiff_t>(std::lower_bound(loop->w.begin(), loop->w.end(), w) - loop->w.begin(), 1, std::ptrdiff_t(loop->w.size()) - 1);
            const double a = loop->w[std::size_t(next - 1)], b = loop->w[std::size_t(next)], f = b > a ? std::clamp((w - a) / (b - a), 0.0, 1.0) : 0.0;
            row.push_back(loop->l[std::size_t(next - 1)] * (1 - f) + loop->l[std::size_t(next)] * f);
        }
        s.time.push_back(loop->time);
        s.l.push_back(std::move(row));
    }
    return s;
}

Figure surfaceFigure(const std::string& kind, const std::string& title, const std::string& x, const std::string& z) {
    Figure f{"three_d", title, x, "t", false};
    f.identity = kind;
    f.zLabel = z;
    f.boxAxes3D = true;
    f.legendPlacement = "none";
    f.cameraAzimuthDegrees = -55;
    f.cameraElevationDegrees = 28;
    f.cameraZoom = kind == "nyquist_surface" ? 0.8 : 0.7;
    f.valueScale = "linear";
    return f;
}

Trace surfaceTrace(std::size_t rows, std::size_t columns) {
    Trace t;
    t.encoding = "surface-scalar"; t.colorMap = "viridis"; t.opacity = 1.0;
    t.zShape = {int(rows), int(columns)};
    return t;
}

Payload surfaces(Payload p, const std::string& view, const std::vector<Loop>& all) {
    const auto s = sheet(all, view == "nyquist_surface" ? 260 : 120);
    const auto rows = s.time.size(), columns = s.w.size();
    if (view == "nyquist_surface") {
        auto f = surfaceFigure(view, "Nyquist curves as a surface along the target (|L| > " + fmt(kNyquistRadius) + " not drawn; red: -1)", "Re L", "Im L");
        auto t = surfaceTrace(rows, columns);
        t.colorMap = "viridis-reversed";   // bright where the curve comes close to -1
        t.colorLimits = std::make_pair(0.0, 2.0);
        f.colorLabel = "|1 + L|";
        // Beyond the radius a point is drawn only next to one within it, and then on the circle: the surface ends cleanly there.
        const auto within = [&](std::size_t r, std::size_t c) { return std::abs(s.l[r][c]) <= kNyquistRadius; };
        for (std::size_t r = 0; r < rows; ++r)
            for (std::size_t c = 0; c < columns; ++c) {
                bool keep = false;
                for (std::size_t i = r ? r - 1 : 0; i <= std::min(r + 1, rows - 1); ++i)
                    for (std::size_t j = c ? c - 1 : 0; j <= std::min(c + 1, columns - 1); ++j) keep = keep || within(i, j);
                const auto l = within(r, c) ? s.l[r][c] : s.l[r][c] * (kNyquistRadius / std::abs(s.l[r][c]));
                t.x.push_back(keep ? l.real() : kNaN); t.y.push_back(s.time[r]); t.z.push_back(keep ? l.imag() : kNaN);
                t.colorValues.push_back(keep ? std::clamp(std::abs(1.0 + l) / 2, 0.0, 1.0) : kNaN);
            }
        f.traces.push_back(std::move(t));
        Trace critical = line("-1", kRed, "solid");
        critical.lineWidthPoints = 2.4;
        critical.x = {-1, -1}; critical.y = {s.time.front(), s.time.back()}; critical.z = {0, 0};
        f.traces.push_back(std::move(critical));
        p.figures.push_back(std::move(f));
        return p;
    }
    struct Height { const char *kind, *title, *label; std::function<double(std::size_t, std::size_t)> value; };
    const auto phase = phases(s.l);
    const std::vector<Height> heights = view == "loop_bode_surface" ? std::vector<Height>{
        {"loop_bode_magnitude_surface", "Open-loop magnitude along the target", "|L| (dB)", [&](std::size_t r, std::size_t i) { return db(std::abs(s.l[r][i])); }},
        {"loop_bode_phase_surface", "Open-loop phase along the target", "phase (deg)", [&](std::size_t r, std::size_t i) { return phase[r][i]; }}}
        : std::vector<Height>{
        {"sensitivity_surface", "Sensitivity |S| = 1/|1 + L| along the target", "|S| (dB)", [&](std::size_t r, std::size_t i) { return db(1.0 / std::abs(1.0 + s.l[r][i])); }},
        {"complementary_sensitivity_surface", "Complementary sensitivity |T| along the target", "|T| (dB)", [&](std::size_t r, std::size_t i) { return db(std::abs(s.l[r][i] / (1.0 + s.l[r][i]))); }}};
    for (const auto& height : heights) {
        auto f = surfaceFigure(height.kind, height.title, "log_{10} \\omega", height.label);
        auto t = surfaceTrace(rows, columns);
        for (std::size_t r = 0; r < rows; ++r)
            for (std::size_t i = 0; i < columns; ++i) {
                t.x.push_back(std::log10(s.w[i])); t.y.push_back(s.time[r]);
                t.z.push_back(height.value(r, i));
            }
        const auto [low, high] = std::minmax_element(t.z.begin(), t.z.end());
        const double a = *low, span = std::max(*high - *low, 1e-12);
        for (const double v : t.z) t.colorValues.push_back((v - a) / span);
        t.colorLimits = std::make_pair(a, a + span);
        f.colorLabel = f.zLabel;
        f.traces.push_back(std::move(t));
        p.figures.push_back(std::move(f));
    }
    p.columns = 2;
    return p;
}

}  // namespace

Payload buildAlongTargetPayload(const std::filesystem::path& source, const std::string& view, const NpzRecord& record, const json::Value& meta) {
    const auto all = loops(record, meta);
    if (all.empty()) throw std::runtime_error("This archive has no loops along a target (controller_loops with several times)");
    Payload p{source.u8string(), view, meta.at("label").string(source.stem().u8string()), 1};
    if (view == "loop_margins") return marginFigures(std::move(p), all, meta);
    if (view == "loop_poles") return poleFigures(std::move(p), all, meta);
    if (view == "nyquist_surface" || view == "loop_bode_surface" || view == "sensitivity_surface") return surfaces(std::move(p), view, all);
    if (view == "nyquist" || view == "loop_bode" || view == "sensitivity") return overlay(std::move(p), view, all);
    throw std::runtime_error("unknown view of a loop along a target: " + view);
}

}  // namespace dsl
