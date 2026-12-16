// Teaching figures of one-dimensional maps x -> f(x, a), f given by a formula. References: Feigenbaum,
// J. Stat. Phys. 19 (1978) 25; Milnor & Thurston, LNM 1342 (1988) 465 (kneading); Singer, SIAM J. Appl.
// Math. 35 (1978) 260 (Schwarzian derivative); Sharkovskii, Ukr. Mat. Zh. 16 (1964) 61; Huberman &
// Rudnick, Phys. Rev. Lett. 45 (1980) 154 (Lyapunov scaling); Ulam's method for invariant densities.
#include "GalleryCommon.hpp"

#include <algorithm>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace dynsyslab::core::gallery {
namespace {

double iterate(const Map1& m, double x, double a, int times) {
    for (int i = 0; i < times; ++i) x = m.f(x, a);
    return x;
}

// {"map","parameter","x0","steps","iterate":k,"skip":transient}
Figures cobweb(const Spec& s) {
    const auto m = map1(s);
    const double a = s.number("parameter", 0), x0 = s.number("x0", 0.3);
    const int steps = s.bounded("steps", 60, 0, 5000), k = s.bounded("iterate", 1, 1, 64),
              skip = s.bounded("skip", 0, 0, 100000);
    const auto [lo, hi] = s.pair("x_range", 0, 1);
    Plot p(s.text("title", "Cobweb diagram, a = " + num(a)), "x_n", k == 1 ? "x_{n+1}" : "x_{n+" + std::to_string(k) + "}");
    p.square();
    Numbers x = linspace(lo, hi, 1201), y;
    for (const double v : x) y.push_back(iterate(m, v, a, k));
    p.add(Line(k == 1 ? "f(x)" : "f^{" + std::to_string(k) + "}(x)", x, y, kBlue).width(2.2));
    p.add(Line("x_{n+1} = x_n", {lo, hi}, {lo, hi}, kGrey).style("dash"));
    double v = iterate(m, x0, a, skip * k);
    Numbers cx{v}, cy{skip ? v : lo};
    for (int i = 0; i < steps; ++i) {
        const double w = iterate(m, v, a, k);
        cx.push_back(v); cy.push_back(w);
        cx.push_back(w); cy.push_back(w);
        v = w;
    }
    if (steps) p.add(Line("orbit", cx, cy, kRed).width(1.0).opacity(0.85));
    return {p};
}

// {"map","parameters":[...],"x0","steps"}: one time series per parameter.
Figures orbit(const Spec& s) {
    const auto m = map1(s);
    const int steps = s.bounded("steps", 60, 2, 100000), skip = s.bounded("skip", 0, 0, 1000000);
    Plot p(s.text("title", "Orbits"), "n", "x_n", "time");
    std::size_t index = 0;
    for (const double a : s.list("parameters")) {
        double v = iterate(m, s.number("x0", 0.3), a, skip);
        Numbers n, x;
        for (int i = 0; i <= steps; ++i) { n.push_back(i); x.push_back(v); v = m.f(v, a); }
        const auto color = cycleColor(index++);
        p.add(Line("a = " + num(a), n, x, color).width(1.1));
        p.add(Line("", n, x, color).points());
    }
    return {p};
}

// {"map","parameter_range":[a,b],"critical","columns","transient","keep","x_range",
//  "marks":[{"at":a,"label","color"}]}
Figures bifurcation(const Spec& s) {
    const auto m = map1(s);
    const auto [a0, a1] = s.pair("parameter_range", 2.5, 4);
    const auto [lo, hi] = s.pair("x_range", 0, 1);
    const int columns = s.bounded("columns", 1400, 10, 4000), keep = s.bounded("keep", 220, 1, 2000),
              transient = s.bounded("transient", 1500, 0, 200000);
    const double critical = s.number("critical", 0.5);
    Numbers as, xs;
    for (const double a : linspace(a0, a1, columns)) {
        double v = iterate(m, critical, a, transient);
        Numbers column;
        for (int i = 0; i < keep; ++i) { v = m.f(v, a); if (std::isfinite(v)) column.push_back(v); }
        std::sort(column.begin(), column.end());
        const double tolerance = (hi - lo) / 1500;
        double last = -std::numeric_limits<double>::infinity();
        for (const double value : column)
            if (value - last > tolerance) { as.push_back(a); xs.push_back(value); last = value; }
    }
    Plot p(s.text("title", "Bifurcation diagram"), s.text("x_label", "a"), "x");
    p.range(a0, a1, lo, hi);
    p.add(Line("", as, xs, kInk).points().opacity(0.55));
    std::size_t index = 0;
    for (const auto& item : s.has("marks") ? s.at("marks").array() : Array{}) {
        const Spec mark(item);
        const double a = mark.number("at", a0);
        const auto color = mark.text("color", cycleColor(index++));
        p.add(Line(mark.text("label"), {a, a}, {lo, hi}, color).style("dash").width(1.2));
    }
    return {p};
}

// Lyapunov exponent lambda(a) = lim (1/n) sum ln |f'(x_i)| over the orbit of the critical point.
Figures lyapunov(const Spec& s) {
    const auto m = map1(s);
    const auto [a0, a1] = s.pair("parameter_range", 2.5, 4);
    const int columns = s.bounded("columns", 1600, 10, 8000), steps = s.bounded("steps", 3000, 10, 2000000),
              transient = s.bounded("transient", 1000, 0, 1000000);
    const double critical = s.number("critical", 0.5);
    Numbers as = linspace(a0, a1, columns), values_;
    for (const double a : as) {
        double v = iterate(m, critical, a, transient), sum = 0;
        for (int i = 0; i < steps; ++i) {
            v = m.f(v, a);
            sum += std::log(std::max(std::abs(m.derivative(v, a)), 1e-12));
        }
        values_.push_back(std::max(sum / steps, s.number("floor", -3)));
    }
    Plot p(s.text("title", "Lyapunov exponent"), "a", "\\lambda", "time");
    p.add(Line("\\lambda(a)", as, values_, kBlue).width(1.1));
    p.add(Line("\\lambda = 0", {a0, a1}, {0, 0}, kGrey).style("dash"));
    // A power law C (a - a_inf)^{ln 2 / ln delta} beside the data (Huberman & Rudnick 1980).
    if (s.has("accumulation")) {
        const double a = s.number("accumulation", 0), exponent = std::log(2.0) / std::log(4.669201609102990);
        const double amplitude = s.number("amplitude", 1);
        Numbers x, y;
        for (const double v : as)
            if (v > a) { x.push_back(v); y.push_back(amplitude * std::pow(v - a, exponent)); }
        p.add(Line("C (a - a_\\infty)^{0.4498}", x, y, kRed).style("dash").width(2));
        p.add(Line("a_\\infty", {a, a}, {s.number("floor", -3), 1.0}, kGold).style("dot"));
    }
    return {p};
}

// Histogram of a long orbit (the invariant density).
Figures density(const Spec& s) {
    const auto m = map1(s);
    const double a = s.number("parameter", 4);
    const auto [lo, hi] = s.pair("x_range", 0, 1);
    const int bins = s.bounded("bins", 300, 4, 4000), steps = s.bounded("steps", 2000000, 100, 50000000);
    Numbers count(bins, 0.0);
    double v = s.number("x0", 0.1234567);
    for (int i = 0; i < 1000; ++i) v = m.f(v, a);
    for (int i = 0; i < steps; ++i) {
        v = m.f(v, a);
        const int bin = int((v - lo) / (hi - lo) * bins);
        if (bin >= 0 && bin < bins) count[bin] += 1;
    }
    Numbers x, y, ex, ey;
    for (int i = 0; i < bins; ++i) {
        const double c = lo + (hi - lo) * (i + 0.5) / bins;
        x.push_back(c); y.push_back(count[i] / (steps * (hi - lo) / bins));
    }
    Plot p(s.text("title", "Where the orbit spends its time, a = " + num(a)), "x", "density", "time");
    p.add(Line("orbit histogram", x, y, kBlue));
    if (s.has("exact")) {
        const auto f = field({s.text("exact")}, {"x"}, s.constants());
        for (const double c : x) { double e; f.evaluate(&c, &e); ex.push_back(c); ey.push_back(e); }
        p.add(Line("exact density", ex, ey, kRed).style("dash"));
    }
    return {p};
}

// The Schwarzian derivative S f = f'''/f' - (3/2)(f''/f')^2 (Singer 1978).
Figures schwarzian(const Spec& s) {
    const auto text = s.text("map");
    const auto parameter = s.text("parameter_name", "a");
    const auto f = AnalyticExpression::parse(text, {"x", parameter}, s.constants());
    const auto d1 = f.derivative(0), d2 = d1.derivative(0), d3 = d2.derivative(0);
    const auto all = AnalyticExpression::compiled({f, d1, d3 / d1 - (d2 / d1) * (d2 / d1) * 1.5});
    const auto [lo, hi] = s.pair("x_range", 0, 1);
    const double a = s.number("parameter", 3.5);
    Numbers x = linspace(lo, hi, 1000), value, sf;
    for (const double v : x) {
        const double state[2]{v, a}; double out[3];
        all(state, out);
        value.push_back(out[0]);
        sf.push_back(std::max(out[2], s.number("floor", -200)));
    }
    Plot top("The map", "x", "f(x)", "time"), bottom("Its Schwarzian derivative", "x", "Sf(x)", "time");
    top.add(Line("f(x)", x, value, kBlue));
    bottom.add(Line("Sf(x)", x, sf, kRed));
    bottom.add(Line("0", {lo, hi}, {0, 0}, kGrey).style("dash"));
    return {top, bottom};
}

// The symbols L, C, R of the critical orbit, c1 = f(c), c2 = f(c1), ...
std::string kneading(const Map1& m, double a, double c, int length) {
    std::string out;
    double v = c;
    for (int i = 0; i < length; ++i) {
        v = m.f(v, a);
        out += std::abs(v - c) < 1e-7 ? 'C' : v < c ? 'L' : 'R';
    }
    return out;
}

Figures kneadingTable(const Spec& s) {
    const auto m = map1(s);
    const double c = s.number("critical", 0.5);
    const int length = s.bounded("length", 16, 2, 40);
    std::vector<std::pair<std::string, std::string>> rows{{"parameter a", "kneading sequence of the critical orbit"}};
    const auto parameters = s.list("parameters");
    const auto labels = s.strings("parameter_labels");
    for (std::size_t i = 0; i < parameters.size(); ++i)
        rows.emplace_back(num(parameters[i], 9) + (i < labels.size() ? "  " + labels[i] : ""),
                          kneading(m, parameters[i], c, length));
    Plot p(s.text("title", "Kneading sequences"), "", "");
    p.table(rows);
    return {p};
}

// The critical orbit as points on a line, one row per period-doubling level: the nested intervals of the
// attractor of the infinitely renormalizable map, with 2-adic addresses.
Figures cantorLevels(const Spec& s) {
    const auto m = map1(s);
    const double a = s.number("parameter", 3.5699456718709), c = s.number("critical", 0.5);
    const int levels = s.bounded("levels", 6, 1, 10);
    const bool addresses = s.flag("addresses", true);
    const int total = 1 << (levels + 4);
    Numbers points(total + 1);
    points[0] = c;
    for (int i = 1; i <= total; ++i) points[i] = m.f(points[i - 1], a);
    Plot p(s.text("title", "The nested intervals of the Feigenbaum attractor"), "x", "level k", "schematic");
    double low = *std::min_element(points.begin() + 1, points.end()),
           high = *std::max_element(points.begin() + 1, points.end());
    for (int k = 0; k <= levels; ++k) {
        const int period = 1 << k;
        for (int j = 1; j <= period; ++j) {
            double lo = 2, hi = -2;
            for (int i = j; i <= total; i += period) { lo = std::min(lo, points[i]); hi = std::max(hi, points[i]); }
            const double y = levels - k;
            p.add(Line("", {lo, hi, hi, lo, lo}, {y - 0.14, y - 0.14, y + 0.14, y + 0.14, y - 0.14},
                       cycleColor(std::size_t(k))).fill(0.55));
            if (addresses && k <= 3) {
                std::string digits;
                for (int bit = 0; bit < k; ++bit) digits += ((j - 1) >> bit) & 1 ? '1' : '0';
                p.label(0.5 * (lo + hi), y + 0.34, k ? digits : "all");
            }
        }
        p.label(low - 0.07 * (high - low), levels - k, "k = " + std::to_string(k));
    }
    p.range(low - 0.12 * (high - low), high + 0.04 * (high - low), -0.6, levels + 0.7);
    return {p};
}

// The period-p orbit points and |multiplier| across a parameter range, followed by Newton's method.
Figures multiplier(const Spec& s) {
    const auto m = map1(s);
    const int period = s.bounded("period", 1, 1, 64), samples = s.bounded("samples", 300, 2, 4000);
    const auto [a0, a1] = s.pair("parameter_range", 2.5, 3.4);
    double x = s.number("guess", 0.6);
    Numbers as, mu;
    for (const double a : linspace(a0, a1, samples)) {
        for (int step = 0; step < 40; ++step) {
            double v = x, d = 1;
            for (int i = 0; i < period; ++i) { d *= m.derivative(v, a); v = m.f(v, a); }
            const double g = v - x;
            if (std::abs(g) < 1e-13 || std::abs(d - 1) < 1e-12) break;
            x -= g / (d - 1);
        }
        double v = x, d = 1;
        for (int i = 0; i < period; ++i) { d *= m.derivative(v, a); v = m.f(v, a); }
        if (std::abs(v - x) < 1e-8) { as.push_back(a); mu.push_back(d); }
    }
    Plot p(s.text("title", "Multiplier of the period-" + std::to_string(period) + " orbit"), "a", "\\mu", "time");
    p.add(Line("\\mu(a)", as, mu, kBlue).width(2));
    p.add(Line("\\mu = 1", {a0, a1}, {1, 1}, kGrey).style("dash"));
    p.add(Line("\\mu = -1 (flip)", {a0, a1}, {-1, -1}, kRed).style("dash"));
    return {p};
}

// Topological entropy from the growth of the number of laps of f^n (Misiurewicz & Szlenk 1980).
Figures entropy(const Spec& s) {
    const auto m = map1(s);
    const auto [a0, a1] = s.pair("parameter_range", 3.4, 4);
    const int columns = s.bounded("columns", 240, 2, 2000), n = s.bounded("iterates", 14, 2, 20),
              grid = s.bounded("grid", 40000, 100, 400000);
    const auto [lo, hi] = s.pair("x_range", 0, 1);
    Numbers as = linspace(a0, a1, columns), h;
    const Numbers base = linspace(lo, hi, grid);
    for (const double a : as) {
        Numbers v = base;
        int previous = 1, laps = 1;
        for (int i = 0; i < n; ++i) {
            for (double& x : v) x = m.f(x, a);
            int turns = 0;
            for (std::size_t j = 2; j < v.size(); ++j)
                if ((v[j] - v[j - 1]) * (v[j - 1] - v[j - 2]) < 0) ++turns;
            previous = laps; laps = turns + 1;
        }
        h.push_back(std::max(0.0, std::log(double(laps) / previous)));
    }
    Plot p(s.text("title", "Topological entropy"), "a", "h(a)", "time");
    p.add(Line("ln of the lap growth", as, h, kBlue).width(1.8));
    p.add(Line("ln 2", {a0, a1}, {std::log(2.0), std::log(2.0)}, kGrey).style("dash"));
    return {p};
}

}  // namespace

void registerMapGenerators(Registry& r) {
    r["cobweb"] = cobweb;
    r["orbit"] = orbit;
    r["bifurcation"] = bifurcation;
    r["lyapunov"] = lyapunov;
    r["density"] = density;
    r["schwarzian"] = schwarzian;
    r["kneading_table"] = kneadingTable;
    r["cantor_levels"] = cantorLevels;
    r["multiplier"] = multiplier;
    r["entropy"] = entropy;
}

}  // namespace dynsyslab::core::gallery
