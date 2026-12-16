// Teaching figures of the 2-adic odometer and solenoid, of rigorous numerics and of block-spin
// renormalization. References: Robert, A Course in p-adic Analysis (2000); Vladimirov, Volovich &
// Zelenov, p-adic Analysis and Mathematical Physics (1994); Kozyrev, Izv. Math. 66 (2002) 367; Moore,
// Interval Analysis (1966); Krawczyk, Computing 4 (1969) 187; Kadanoff, Physics 2 (1966) 263.
#include "GalleryCommon.hpp"

#include <algorithm>
#include <cstdint>
#include <stdexcept>

namespace dynsyslab::core::gallery {
namespace {

// The position of a 2-adic integer in the middle-halves Cantor set.
double cantorPosition(unsigned value, int depth, double ratio) {
    double x = 0, size = 1;
    for (int bit = 0; bit < depth; ++bit) {
        if ((value >> bit) & 1u) x += size * (1 - ratio);
        size *= ratio;
    }
    return x + size / 2;
}

// The adding machine: the orbit n -> n+1 of 0 in the Cantor set of 2-adic addresses.
Figures odometer(const Spec& s) {
    const int depth = s.bounded("depth", 5, 1, 9);
    const double ratio = s.number("ratio", 0.38);
    const int n = 1 << depth;
    Plot tree("The tree of 2-adic digits", "position", "level", "schematic");
    for (int k = 0; k < depth; ++k)
        for (unsigned v = 0; v < (1u << k); ++v)
            for (unsigned bit = 0; bit < 2; ++bit) {
                const unsigned child = v | (bit << k);
                tree.add(Line("", {cantorPosition(v, k, ratio), cantorPosition(child, k + 1, ratio)},
                              {double(depth - k), double(depth - k - 1)}, bit ? kRed : kBlue));
            }
    if (depth <= 5)
        for (unsigned v = 0; v < unsigned(n); ++v) tree.label(cantorPosition(v, depth, ratio) - 0.008, -0.45, std::to_string(v));
    tree.range(-0.03, 1.03, -0.8, depth + 0.3);
    tree.note("blue: digit 0,  red: digit 1");
    Plot add("Adding one: the graph of the odometer", "x", "x + 1", "phase");
    add.square();
    Numbers x, y;
    for (unsigned v = 0; v < unsigned(n); ++v) {
        x.push_back(cantorPosition(v, depth, ratio));
        y.push_back(cantorPosition((v + 1) % n, depth, ratio));
    }
    add.add(Line("", x, y, kBlue).points());
    return {tree, add};
}

// Characters chi_{m/2^k}(x) = exp(2 pi i m x / 2^k) on Z/2^K, and Kozyrev wavelets (a character
// restricted to one ball), drawn over the Cantor positions.
Figures wavelets(const Spec& s) {
    const int depth = s.bounded("depth", 7, 2, 10);
    const int n = 1 << depth;
    const double ratio = s.number("ratio", 0.46);
    Figures out;
    for (const auto& item : s.at("functions").array()) {
        const Spec f(item);
        const int level = f.integer("level", 1), ball = f.integer("ball", -1);
        const int m = f.integer("frequency", 1);
        Numbers x, re, im;
        for (int v = 0; v < n; ++v) {
            x.push_back(cantorPosition(unsigned(v), depth, ratio));
            double a = 0, b = 0;
            if (ball < 0) {   // a character
                const double angle = 2 * kPi * m * double(v % (1 << level)) / (1 << level);
                a = std::cos(angle); b = std::sin(angle);
            } else if ((v % (1 << level)) == ball) {   // a wavelet on the ball ball + 2^level Z_2
                const int digit = (v >> level) & 1;
                a = std::pow(2.0, level / 2.0) * (digit ? -1 : 1);
            }
            re.push_back(a); im.push_back(b);
        }
        Plot p(f.text("title", ball < 0 ? "Character of order " + std::to_string(1 << level)
                                        : "Wavelet on the ball " + std::to_string(ball) + " mod " + std::to_string(1 << level)),
               "2-adic position", "value", "time");
        p.add(Line(ball < 0 ? "real part" : "\\psi", x, re, kBlue).points());
        if (ball < 0 && level > 1) p.add(Line("imaginary part", x, im, kRed).points());
        out.push_back(p);
    }
    return out;
}

// The 2-adic solenoid: the winding of the k-th approximation inside a torus, projected to the plane.
Figures solenoid(const Spec& s) {
    const int levels = s.bounded("levels", 4, 1, 7);
    const double shrink = s.number("shrink", 0.35), radius = s.number("radius", 1);
    Figures out;
    for (int k = 0; k <= levels; ++k) {
        const int turns = 1 << k, samples = 400 * turns;
        Numbers x, y, colour;
        for (int i = 0; i <= samples; ++i) {
            const double theta = 2 * kPi * turns * i / samples;
            double offset = 0, size = 0.42 * radius;
            for (int j = 1; j <= k; ++j) {
                offset += size * std::cos(theta / (1 << j));
                size *= shrink;
            }
            const double r = radius + offset;
            x.push_back(r * std::cos(theta)); y.push_back(r * std::sin(theta));
            colour.push_back(double(i) / samples);
        }
        Plot p("Approximation " + std::to_string(k) + ": " + std::to_string(turns) + " turns", "x", "y");
        p.square();
        p.add(Line("", x, y, kBlue).width(1.3).colored(colour));
        p.object["color_label"] = "time";
        p.range(-1.7, 1.7, -1.7, 1.7);
        out.push_back(p);
    }
    return out;
}

struct Box { double lo, hi; };

// The interval Newton / Krawczyk operator on one equation: K(X) = m - f(m)/f'(m) + (1 - F'(X)/f'(m)) (X - m).
// Plain double arithmetic with the derivative range sampled: an illustration, not an enclosure proof.
Figures krawczyk(const Spec& s) {
    const auto f = AnalyticExpression::parse(s.text("function"), {"x"});
    const auto value = AnalyticExpression::compiled({f, f.derivative(0)});
    const auto at = [&](double v) { double out[2]; value(&v, out); return std::pair<double, double>{out[0], out[1]}; };
    Box X{s.pair("interval", 1, 2).first, s.pair("interval", 1, 2).second};
    const int iterations = s.bounded("iterations", 5, 1, 12);
    Plot graph("The function and the boxes", "x", "f(x)", "time");
    const auto x = linspace(X.lo, X.hi, 401);
    Numbers y;
    for (const double v : x) y.push_back(at(v).first);
    graph.add(Line("f(x)", x, y, kBlue).width(2));
    graph.add(Line("0", {X.lo, X.hi}, {0, 0}, kGrey).style("dash"));
    Plot widths("The box shrinks", "step", "width of X", "time");
    widths.object["value_scale"] = "log"; widths.object["integer_x_ticks"] = true;
    std::vector<std::pair<std::string, std::string>> rows{{"step", "interval X            contains a root?"}};
    Numbers step, width;
    const double height = *std::max_element(y.begin(), y.end()) - *std::min_element(y.begin(), y.end());
    for (int k = 0; k <= iterations; ++k) {
        const double m = 0.5 * (X.lo + X.hi), r = 0.5 * (X.hi - X.lo);
        const auto [fm, dm] = at(m);
        double low = INFINITY, high = -INFINITY;
        for (const double v : linspace(X.lo, X.hi, 64)) {
            const double d = at(v).second;
            low = std::min(low, d); high = std::max(high, d);
        }
        const double Y = 1 / dm, spread = std::max(std::abs(1 - Y * low), std::abs(1 - Y * high));
        const Box K{m - Y * fm - spread * r, m - Y * fm + spread * r};
        const bool inside = K.lo > X.lo && K.hi < X.hi, empty = K.lo > X.hi || K.hi < X.lo;
        rows.emplace_back(std::to_string(k), "[" + num(X.lo, 12) + ", " + num(X.hi, 12) + "]  "
                          + (inside ? "yes: K(X) inside X" : empty ? "no" : "not yet decided"));
        step.push_back(k); width.push_back(std::max(X.hi - X.lo, 1e-17));
        const double level = -0.04 * height * (k + 1);
        if (k < 4) graph.add(Line("X_" + std::to_string(k), {X.lo, X.hi}, {level, level}, cycleColor(std::size_t(k + 1))).width(5));
        if (empty) break;
        X = {std::max(X.lo, K.lo), std::min(X.hi, K.hi)};
        if (X.hi - X.lo < 1e-15) break;
    }
    widths.add(Line("width", step, width, kRed));
    widths.add(Line("", step, width, kRed).points());
    Plot list("The boxes", "", "");
    list.table(rows);
    return {graph, widths, list};
}

// Block-spin (majority rule) coarse graining of a 2-D Ising sample (Metropolis, fixed seed).
Figures blockSpin(const Spec& s) {
    const int side = s.bounded("side", 243, 27, 729), sweeps = s.bounded("sweeps", 200, 1, 3000),
              blocks = s.bounded("blockings", 2, 1, 4);
    Figures out;
    std::uint64_t seed = std::uint64_t(s.integer("seed", 7));
    const auto uniform = [&seed] {
        seed += 0x9E3779B97F4A7C15ull;
        std::uint64_t z = seed;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
        return double((z ^ (z >> 31)) >> 11) * 0x1.0p-53;
    };
    for (const double temperature : s.list("temperatures", {2.0, 2.269, 2.6})) {
        std::vector<int> spin(std::size_t(side) * side);
        for (auto& v : spin) v = uniform() < 0.5 ? -1 : 1;
        for (int sweep = 0; sweep < sweeps; ++sweep)
            for (int color = 0; color < 2; ++color)
                for (int i = 0; i < side; ++i)
                    for (int j = (i + color) % 2; j < side; j += 2) {
                        const int c = spin[i * side + j];
                        const int sum = spin[((i + 1) % side) * side + j] + spin[((i + side - 1) % side) * side + j]
                                      + spin[i * side + (j + 1) % side] + spin[i * side + (j + side - 1) % side];
                        const double cost = 2.0 * c * sum;
                        if (cost <= 0 || uniform() < std::exp(-cost / temperature)) spin[i * side + j] = -c;
                    }
        int n = side;
        for (int level = 0; level <= blocks; ++level) {
            const auto x = linspace(0, 1, std::size_t(n));
            Numbers z(spin.begin(), spin.end());
            Plot p("T = " + num(temperature, 4) + ", blocked " + std::to_string(level) + " times", "x", "y");
            p.square();
            p.heat(x, x, z, "spin", "viridis");
            out.push_back(p);
            if (level == blocks || n < 9) break;
            const int m = n / 3;
            std::vector<int> next(std::size_t(m) * m);
            for (int i = 0; i < m; ++i)
                for (int j = 0; j < m; ++j) {
                    int sum = 0;
                    for (int a = 0; a < 3; ++a)
                        for (int b = 0; b < 3; ++b) sum += spin[(3 * i + a) * n + 3 * j + b];
                    next[i * m + j] = sum > 0 ? 1 : -1;
                }
            spin = std::move(next);
            n = m;
        }
    }
    return out;
}

}  // namespace

void registerAlgebraicGenerators(Registry& r) {
    r["odometer"] = odometer;
    r["wavelets"] = wavelets;
    r["solenoid"] = solenoid;
    r["krawczyk"] = krawczyk;
    r["block_spin"] = blockSpin;
}

}  // namespace dynsyslab::core::gallery
