// Teaching figures of planar maps and second-order ODEs given by formulas: attractors, invariant
// manifolds, the horseshoe, flows, stroboscopic maps, Floquet multipliers and the Melnikov function.
// References: Henon, Commun. Math. Phys. 50 (1976) 69; Smale, Bull. AMS 73 (1967) 747; Moser, Stable
// and Random Motions (1973); Melnikov, Trans. Moscow Math. Soc. 12 (1963) 1; Guckenheimer & Holmes
// (1983), ch. 4 and 5. Integration is classical fourth-order Runge-Kutta at a fixed step.
#include "GalleryCommon.hpp"

#include <algorithm>
#include <array>
#include <complex>
#include <stdexcept>

namespace dynsyslab::core::gallery {
namespace {

using Point = std::array<double, 2>;

// {"map":["X(x,y)","Y(x,y)"], "inverse":[...], "constants"}
struct Planar {
    Field forward, backward;
    Point step(const Field& f, Point p) const { Point q; f.evaluate(p.data(), q.data()); return q; }
};
Planar planarOf(const Spec& s) {
    const auto map = s.strings("map");
    if (map.size() != 2) throw std::invalid_argument("map needs two formulas in x, y");
    Planar p;
    p.forward = field(map, {"x", "y"}, s.constants());
    const auto inverse = s.strings("inverse");
    if (inverse.size() == 2) p.backward = field(inverse, {"x", "y"}, s.constants());
    return p;
}

// Orbits of the given starting points: a phase portrait of a planar map.
Figures planarOrbits(const Spec& s) {
    const auto map = planarOf(s);
    const int steps = s.bounded("steps", 3000, 1, 2000000), skip = s.bounded("skip", 0, 0, 1000000);
    const double wrap = s.number("wrap_x", 0);
    Plot p(s.text("title", "Orbits of the map"), s.text("x_label", "x"), s.text("y_label", "y"));
    std::size_t index = 0;
    for (const auto& item : s.at("starts").array()) {
        Point z{item.array().at(0).number(), item.array().at(1).number()};
        Numbers x, y;
        for (int i = 0; i < skip; ++i) z = map.step(map.forward, z);
        for (int i = 0; i < steps; ++i) {
            if (!(std::abs(z[0]) < 1e6 && std::abs(z[1]) < 1e6)) break;
            x.push_back(z[0]); y.push_back(z[1]);
            z = map.step(map.forward, z);
            if (wrap > 0) z[0] -= wrap * std::floor(z[0] / wrap + 0.5);
        }
        p.add(Line("", x, y, s.has("color") ? s.text("color") : cycleColor(index++)).points());
    }
    if (s.has("x_range")) {
        const auto [a, b] = s.pair("x_range", -2, 2);
        const auto [c, d] = s.pair("y_range", -2, 2);
        p.range(a, b, c, d);
    }
    return {p};
}

// The unstable (map) and stable (inverse) manifolds of a fixed point, grown from a fundamental segment.
Figures manifolds(const Spec& s) {
    const auto map = planarOf(s);
    const auto guess = s.list("guess", {0.5, 0.5});
    Point z{guess.at(0), guess.at(1)};
    const auto jacobian = [&](Point q) {
        std::array<double, 4> J;
        for (int c = 0; c < 2; ++c) {
            Point plus = q, minus = q;
            plus[c] += 1e-6; minus[c] -= 1e-6;
            const Point a = map.step(map.forward, plus), b = map.step(map.forward, minus);
            J[c] = (a[0] - b[0]) / 2e-6; J[2 + c] = (a[1] - b[1]) / 2e-6;
        }
        return J;
    };
    for (int i = 0; i < 60; ++i) {
        const Point w = map.step(map.forward, z);
        const auto J = jacobian(z);
        const double a = J[0] - 1, b = J[1], c = J[2], d = J[3] - 1, det = a * d - b * c;
        if (std::abs(det) < 1e-14) break;
        const double rx = w[0] - z[0], ry = w[1] - z[1];
        z[0] -= (d * rx - b * ry) / det; z[1] -= (a * ry - c * rx) / det;
    }
    const auto J = jacobian(z);
    const double trace = J[0] + J[3], det = J[0] * J[3] - J[1] * J[2], disc = trace * trace / 4 - det;
    if (disc <= 0) throw std::runtime_error("the fixed point is not a saddle");
    const double l1 = trace / 2 + std::sqrt(disc), l2 = trace / 2 - std::sqrt(disc);
    const double lu = std::abs(l1) > std::abs(l2) ? l1 : l2, ls = std::abs(l1) > std::abs(l2) ? l2 : l1;
    Plot p(s.text("title", "Stable and unstable manifolds of the saddle"), "x", "y");
    const double length = s.number("max_length", 60), window = s.number("window", 6);
    const auto grow = [&](const Field& f, double lambda, double multiplier, const char* label, const char* color) {
        double vx = J[1], vy = lambda - J[0];
        if (std::abs(vx) + std::abs(vy) < 1e-12) { vx = lambda - J[3]; vy = J[2]; }
        const double n = std::hypot(vx, vy);
        vx /= n; vy /= n;
        // Both branches; with a negative multiplier two steps keep each branch on its side.
        const int stride = multiplier < 0 ? 2 : 1;
        const double growth = std::pow(std::abs(multiplier), stride);
        bool labelled = false;
        for (const double side : {1.0, -1.0}) {
            std::vector<Point> segment;
            const double e0 = 1e-5;
            for (int i = 0; i <= 600; ++i) {
                const double e = e0 * std::pow(growth, double(i) / 600);
                segment.push_back({z[0] + side * e * vx, z[1] + side * e * vy});
            }
            Numbers x, y;
            double total = 0;
            for (int image = 0; image < 40 && total < length && segment.size() < 400000; ++image) {
                for (const auto& q : segment) {
                    if (std::abs(q[0]) > window || std::abs(q[1]) > window) { x.push_back(std::nan("")); y.push_back(std::nan("")); continue; }
                    if (!x.empty() && std::isfinite(x.back())) total += std::hypot(q[0] - x.back(), q[1] - y.back());
                    x.push_back(q[0]); y.push_back(q[1]);
                }
                std::vector<Point> next;
                Point previous{};
                for (std::size_t i = 0; i < segment.size(); ++i) {
                    Point q = segment[i];
                    for (int k = 0; k < stride; ++k) q = map.step(f, q);
                    if (!std::isfinite(q[0]) || std::abs(q[0]) > 1e3) q = {1e3, 1e3};
                    if (i) {
                        const double gap = std::hypot(q[0] - previous[0], q[1] - previous[1]);
                        const int extra = std::min(12, int(gap / 0.004));
                        const bool inside = std::abs(q[0]) < window && std::abs(q[1]) < window;
                        for (int j = 1; inside && j <= extra; ++j) {
                            const double t = double(j) / (extra + 1);
                            Point mid{segment[i - 1][0] + t * (segment[i][0] - segment[i - 1][0]),
                                      segment[i - 1][1] + t * (segment[i][1] - segment[i - 1][1])};
                            for (int k = 0; k < stride; ++k) mid = map.step(f, mid);
                            next.push_back(mid);
                        }
                    }
                    next.push_back(q);
                    previous = q;
                }
                segment = std::move(next);
            }
            p.add(Line(labelled ? "" : label, x, y, color).width(1.1));
            labelled = true;
        }
    };
    grow(map.forward, lu, lu, "unstable manifold W^u", kRed);
    if (map.backward.dimension == 2) grow(map.backward, ls, 1 / ls, "stable manifold W^s", kBlue);
    p.add(Line("saddle", {z[0]}, {z[1]}, kInk).points());
    p.note("multipliers " + num(lu, 5) + " and " + num(ls, 5));
    if (s.has("x_range")) {
        const auto [a, b] = s.pair("x_range", -2, 2);
        const auto [c, d] = s.pair("y_range", -2, 2);
        p.range(a, b, c, d);
    }
    return {p};
}

// A square and its images: each step of the horseshoe construction.
Figures squareImages(const Spec& s) {
    const auto map = planarOf(s);
    const auto [a, b] = s.pair("square_x", -2, 2);
    const auto [c, d] = s.pair("square_y", -2, 2);
    const int images = s.bounded("images", 2, 1, 6);
    const bool inverse = s.flag("preimages", false);
    if (inverse && map.backward.dimension != 2) throw std::invalid_argument("preimages need an inverse");
    std::vector<Point> boundary;
    for (const double t : linspace(0, 1, 700)) boundary.push_back({a + t * (b - a), c});
    for (const double t : linspace(0, 1, 700)) boundary.push_back({b, c + t * (d - c)});
    for (const double t : linspace(0, 1, 700)) boundary.push_back({b - t * (b - a), d});
    for (const double t : linspace(0, 1, 700)) boundary.push_back({a, d - t * (d - c)});
    const auto outline = [](const std::vector<Point>& points) {
        std::pair<Numbers, Numbers> out;
        for (const auto& q : points) { out.first.push_back(q[0]); out.second.push_back(q[1]); }
        return out;
    };
    Figures out;
    std::vector<Point> forward = boundary, backward = boundary;
    const double window = s.number("window", 2) ;
    for (int k = 1; k <= images; ++k) {
        for (auto& q : forward) q = map.step(map.forward, q);
        if (inverse) for (auto& q : backward) q = map.step(map.backward, q);
        Plot p("Step " + std::to_string(k) + ": the square Q and f^{" + std::to_string(k) + "}(Q)", "x", "y");
        p.square();
        const auto q = outline(boundary), f = outline(forward);
        p.add(Line("Q", q.first, q.second, kGrey).fill(0.18));
        p.add(Line("f^{" + std::to_string(k) + "}(Q)", f.first, f.second, kRed).fill(0.35));
        if (inverse) {
            const auto g = outline(backward);
            p.add(Line("f^{-" + std::to_string(k) + "}(Q)", g.first, g.second, kBlue).fill(0.3));
        }
        p.range(-window * 1.6, window * 1.6, -window * 1.6, window * 1.6);
        out.push_back(p);
    }
    return out;
}

// Second-order ODE x' = F1(x,y,t), y' = F2(x,y,t).
struct Flow {
    Field f;
    void rhs(double t, const double* z, double* out) const {
        const double state[3]{z[0], z[1], t};
        f.evaluate(state, out);
    }
    void rk4(double& t, Point& z, double h) const {
        double k1[2], k2[2], k3[2], k4[2], w[2];
        rhs(t, z.data(), k1);
        for (int i = 0; i < 2; ++i) w[i] = z[i] + 0.5 * h * k1[i];
        rhs(t + 0.5 * h, w, k2);
        for (int i = 0; i < 2; ++i) w[i] = z[i] + 0.5 * h * k2[i];
        rhs(t + 0.5 * h, w, k3);
        for (int i = 0; i < 2; ++i) w[i] = z[i] + h * k3[i];
        rhs(t + h, w, k4);
        for (int i = 0; i < 2; ++i) z[i] += h * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) / 6;
        t += h;
    }
};
Flow flowOf(const Spec& s) {
    const auto rhs = s.strings("rhs");
    if (rhs.size() != 2) throw std::invalid_argument("rhs needs two formulas in x, y, t");
    return {field(rhs, {"x", "y", "t"}, s.constants())};
}
double wrapAngle(double x, double period) { return period > 0 ? x - period * std::floor(x / period + 0.5) : x; }

// Trajectories: the phase portrait and x(t).
Figures flow(const Spec& s) {
    const auto system = flowOf(s);
    const double end = s.number("t_end", 30), h = s.number("dt", 0.01), from = s.number("t_plot", 0),
                 wrap = s.number("wrap_x", 0);
    const int stride = s.bounded("stride", 3, 1, 1000);
    Plot phase(s.text("title", "Phase portrait"), s.text("x_label", "x"), s.text("y_label", "dx/dt"));
    Plot time("Time series", "t", s.text("x_label", "x"), "time");
    std::size_t index = 0;
    const auto labels = s.strings("labels");
    for (const auto& item : s.at("starts").array()) {
        Point z{item.array().at(0).number(), item.array().at(1).number()};
        double t = 0, previous = wrapAngle(z[0], wrap);
        Numbers x, y, ts, xs;
        const long long n = static_cast<long long>(end / h);
        if (n > 5000000) throw std::invalid_argument("too many steps");
        for (long long i = 0; i <= n; ++i) {
            if (i % stride == 0 && t >= from) {
                const double v = wrapAngle(z[0], wrap);
                if (wrap > 0 && std::abs(v - previous) > wrap / 2) {
                    x.push_back(std::nan("")); y.push_back(std::nan("")); ts.push_back(t); xs.push_back(std::nan(""));
                }
                previous = v;
                x.push_back(v); y.push_back(z[1]); ts.push_back(t); xs.push_back(v);
            }
            system.rk4(t, z, h);
        }
        const std::string label = index < labels.size() ? labels[index] : "";
        const auto color = cycleColor(index++);
        phase.add(Line(label, x, y, color).width(1.3));
        time.add(Line(label, ts, xs, color).width(1.3));
    }
    return s.flag("time_series", true) ? Figures{phase, time} : Figures{phase};
}

// The stroboscopic (Poincare) map: the state once per period.
Figures stroboscopic(const Spec& s) {
    const auto system = flowOf(s);
    const double period = s.number("period", 2 * kPi), wrap = s.number("wrap_x", 0);
    const int points = s.bounded("points", 2000, 1, 100000), transient = s.bounded("transient", 100, 0, 100000),
              steps = s.bounded("steps_per_period", 100, 10, 2000);
    Plot p(s.text("title", "Stroboscopic map: one point per period"), s.text("x_label", "x"), s.text("y_label", "dx/dt"));
    std::size_t index = 0;
    const auto labels = s.strings("labels");
    for (const auto& item : s.at("starts").array()) {
        Point z{item.array().at(0).number(), item.array().at(1).number()};
        double t = 0;
        Numbers x, y;
        for (int k = 0; k < transient + points; ++k) {
            if (k >= transient) { x.push_back(wrapAngle(z[0], wrap)); y.push_back(z[1]); }
            for (int i = 0; i < steps; ++i) system.rk4(t, z, period / steps);
        }
        Line line(index < labels.size() ? labels[index] : "", x, y, cycleColor(index));
        ++index;
        p.add(line.points());
    }
    return {p};
}

// Multipliers of a periodic orbit of the stroboscopic map, followed in one constant.
Figures floquet(const Spec& s) {
    const auto name = s.text("parameter_name", "a");
    const auto [a0, a1] = s.pair("parameter_range", 0, 1);
    const int samples = s.bounded("samples", 120, 2, 2000), steps = s.bounded("steps_per_period", 200, 20, 4000),
              periods = s.bounded("periods", 1, 1, 16);
    const double period = s.number("period", 2 * kPi), wrap = s.number("wrap_x", 0);
    const auto guess = s.list("guess", {0, 0});
    Point z{guess.at(0), guess.at(1)};
    auto constants = s.constants();
    Numbers as, modulus1, modulus2, re1, im1, re2, im2, x;
    for (const double a : linspace(a0, a1, samples)) {
        constants[name] = a;
        const Flow system{field(s.strings("rhs"), {"x", "y", "t"}, constants)};
        const auto P = [&](Point q) {
            double t = 0;
            for (int i = 0; i < steps * periods; ++i) system.rk4(t, q, period / steps);
            return q;
        };
        std::array<double, 4> J{};
        double residual = 1;
        for (int it = 0; it < 20; ++it) {
            const Point w = P(z);
            for (int c = 0; c < 2; ++c) {
                Point plus = z; plus[c] += 1e-6;
                const Point v = P(plus);
                J[c] = (v[0] - w[0]) / 1e-6; J[2 + c] = (v[1] - w[1]) / 1e-6;
            }
            const double rx = wrapAngle(w[0] - z[0], wrap), ry = w[1] - z[1];
            residual = std::hypot(rx, ry);
            if (residual < 1e-10) break;
            const double aa = J[0] - 1, b = J[1], c = J[2], d = J[3] - 1, det = aa * d - b * c;
            if (std::abs(det) < 1e-12) break;
            z[0] -= (d * rx - b * ry) / det; z[1] -= (aa * ry - c * rx) / det;
        }
        if (residual > 1e-6) break;
        const std::complex<double> trace = J[0] + J[3], det = J[0] * J[3] - J[1] * J[2];
        const auto root = std::sqrt(trace * trace / 4.0 - det);
        const auto l1 = trace / 2.0 + root, l2 = trace / 2.0 - root;
        as.push_back(a); x.push_back(wrapAngle(z[0], wrap));
        re1.push_back(l1.real()); im1.push_back(l1.imag()); re2.push_back(l2.real()); im2.push_back(l2.imag());
        modulus1.push_back(std::abs(l1)); modulus2.push_back(std::abs(l2));
    }
    if (as.size() < 2) throw std::runtime_error("the periodic orbit was not found from the guess");
    Plot plane("Floquet multipliers in the complex plane", "Re \\mu", "Im \\mu");
    plane.square();
    Numbers cx, cy;
    for (const double t : linspace(0, 2 * kPi, 361)) { cx.push_back(std::cos(t)); cy.push_back(std::sin(t)); }
    plane.add(Line("unit circle", cx, cy, kGrey).style("dash"));
    plane.add(Line("\\mu_1", re1, im1, kBlue).points());
    plane.add(Line("\\mu_2", re2, im2, kRed).points());
    plane.add(Line("flip, \\mu = -1", {-1}, {0}, kInk).points("open-circle"));
    plane.range(-1.6, 1.6, -1.6, 1.6);
    Plot moduli("Their real parts along the branch", name, "Re \\mu", "time");
    moduli.add(Line("Re \\mu_1", as, re1, kBlue));
    moduli.add(Line("Re \\mu_2", as, re2, kRed));
    moduli.add(Line("-1 (period doubling)", {as.front(), as.back()}, {-1, -1}, kGrey).style("dash"));
    return {plane, moduli};
}

// M(t0) = int y_h(t) g(x_h(t), y_h(t), t + t0) dt over a given homoclinic orbit (Melnikov 1963).
Figures melnikov(const Spec& s) {
    const auto constants = s.constants();
    const auto orbit = field({s.text("orbit_x"), s.text("orbit_y")}, {"t"}, constants);
    const auto g = field({s.text("perturbation")}, {"x", "y", "t"}, constants);
    const auto [a, b] = s.pair("t_range", -20, 20);
    const double period = s.number("period", 2 * kPi);
    const int n = 4000;
    const auto integrate = [&](double t0, const Field& force) {
        double sum = 0;
        for (int i = 0; i <= n; ++i) {
            const double t = a + (b - a) * i / n;
            double q[2]; orbit.evaluate(&t, q);
            const double state[3]{q[0], q[1], t + t0};
            double v; force.evaluate(state, &v);
            sum += (i == 0 || i == n ? 0.5 : 1.0) * q[1] * v;
        }
        return sum * (b - a) / n;
    };
    const auto t0 = linspace(0, period, 241);
    Plot p(s.text("title", "Melnikov function"), "t_0", "M(t_0)", "time");
    Numbers value;
    for (const double v : t0) value.push_back(integrate(v, g));
    p.add(Line("M(t_0)", t0, value, kRed).width(2));
    p.add(Line("0", {0, period}, {0, 0}, kGrey).style("dash"));
    Numbers ox, oy;
    for (const double t : linspace(a, b, 1200)) { double q[2]; orbit.evaluate(&t, q); ox.push_back(q[0]); oy.push_back(q[1]); }
    Plot o("The unperturbed homoclinic orbit", "x", "y");
    o.add(Line("(x_h, y_h)", ox, oy, kBlue).width(2));
    return {o, p};
}

// A cloud of initial conditions transported by the flow; one frame per time.
Figures ensemble(const Spec& s) {
    const auto system = flowOf(s);
    const auto centre = s.list("centre", {1, 0});
    const auto half = s.list("half_width", {0.2, 0.2});
    const int side = s.bounded("side", 30, 2, 120), steps = s.bounded("steps_per_time", 100, 10, 1000);
    const auto times = s.list("times", {0, 5, 10, 20, 40});
    const auto [a, b] = s.pair("x_range", -2, 2);
    const auto [c, d] = s.pair("y_range", -2, 2);
    std::vector<Point> cloud;
    Numbers colour;
    for (int i = 0; i < side; ++i)
        for (int j = 0; j < side; ++j) {
            cloud.push_back({centre.at(0) + half.at(0) * (2.0 * i / (side - 1) - 1),
                             centre.at(1) + half.at(1) * (2.0 * j / (side - 1) - 1)});
            colour.push_back(cloud.back()[0]);
        }
    Figures out;
    double now = 0;
    for (const double time : times) {
        const int n = int(std::ceil((time - now) * steps));
        for (auto& z : cloud) { double t = now; for (int i = 0; i < n; ++i) system.rk4(t, z, (time - now) / n); }
        now = time;
        Numbers x, y;
        for (const auto& z : cloud) { x.push_back(z[0]); y.push_back(z[1]); }
        Plot p("The cloud at t = " + num(time, 4), "x", "y");
        p.add(Line("", x, y, kBlue).points().colored(colour));
        p.object["color_label"] = "starting x";
        p.range(a, b, c, d);
        out.push_back(p);
    }
    return out;
}

}  // namespace

void registerPlanarGenerators(Registry& r) {
    r["planar_orbits"] = planarOrbits;
    r["manifolds"] = manifolds;
    r["square_images"] = squareImages;
    r["flow"] = flow;
    r["stroboscopic"] = stroboscopic;
    r["floquet"] = floquet;
    r["melnikov"] = melnikov;
    r["ensemble"] = ensemble;
}

}  // namespace dynsyslab::core::gallery
