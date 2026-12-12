// Riemann surfaces of inverse maps, path lifting and monodromy (see RiemannSurface.hpp for the references).
#include <dynsyslab/core/RiemannSurface.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using C = std::complex<double>;
constexpr double kPi = 3.14159265358979323846;

bool finite(C z) { return std::isfinite(z.real()) && std::isfinite(z.imag()); }

AnalyticExpression::ComplexFunction compile(const std::string& text, const std::vector<std::string>& names) {
    return AnalyticExpression::complexified({AnalyticExpression::parse(text, names)});
}

// Newton's method for f(z) = w. `linear` allows the slow convergence at a multiple root.
bool newton(const HolomorphicMap& map, C w, C& z, int iterations, double tolerance) {
    for (int k = 0; k < iterations; ++k) {
        const C r = map(z) - w, d = map.derivative(z);
        if (!finite(r) || !finite(d)) return false;
        if (std::abs(r) <= tolerance * std::max(1.0, std::abs(w))) return true;
        if (std::abs(d) == 0) return false;
        z -= r / d;
    }
    return false;
}

void addRoot(std::vector<C>& roots, C z, double separation) {
    for (const auto& r : roots)
        if (std::abs(r - z) < separation) return;
    roots.push_back(z);
}

void sortRoots(std::vector<C>& roots) {
    std::sort(roots.begin(), roots.end(), [](C a, C b) {
        return std::abs(a.imag() - b.imag()) > 1e-6 ? a.imag() < b.imag() : a.real() < b.real();
    });
}

template <class Visit> void seeds(const ZChart& chart, Visit&& visit) {
    constexpr int n = 48;
    for (int j = 0; j <= n; ++j)
        for (int i = 0; i <= n; ++i)
            visit(chart.z(chart.aLower + (chart.aUpper - chart.aLower) * (i + 0.013) / (n + 0.026),
                          chart.bLower + (chart.bUpper - chart.bLower) * (j + 0.017) / (n + 0.034)));
}

// One continuation step from (z, w) to `target`, halving while the corrector moves far from the predictor.
C step(const HolomorphicMap& map, C z, C w, C target, int depth) {
    const C d = map.derivative(z);
    if (std::abs(d) > 0 && finite(d)) {
        const C predicted = z + (target - w) / d;
        C corrected = predicted;
        if (newton(map, target, corrected, 8, 1e-11)
            && std::abs(corrected - predicted) <= 0.1 * std::abs(predicted - z) + 1e-7)
            return corrected;
    }
    if (depth >= 40) throw std::runtime_error("riemann: the path runs into a critical value of the map");
    const C middle = 0.5 * (w + target);
    return step(map, step(map, z, w, middle, depth + 1), middle, target, depth + 1);
}
}  // namespace

HolomorphicMap::HolomorphicMap(const std::string& f, const std::string& g)
    : f_(compile(f, {"z", "i"})), g_(compile(g, {"z", "w", "i"})) {}

C HolomorphicMap::operator()(C z) const {
    const C state[2]{z, C(0, 1)};
    C out;
    f_(state, &out);
    return out;
}

C HolomorphicMap::derivative(C z) const {
    // Central difference along the real direction: f is holomorphic, so this is f'(z).
    const double h = 6e-6 * std::max(1.0, std::abs(z));
    return ((*this)(z + h) - (*this)(z - h)) / (2 * h);
}

C HolomorphicMap::function(C z) const {
    const C state[3]{z, (*this)(z), C(0, 1)};
    C out;
    g_(state, &out);
    return out;
}

C ZChart::z(double a, double b) const { return polar ? std::polar(a, b) : C(a, b); }

bool ZChart::contains(C value) const {
    const double slack = 1e-9;
    if (!polar)
        return value.real() >= aLower - slack && value.real() <= aUpper + slack && value.imag() >= bLower - slack
            && value.imag() <= bUpper + slack;
    const double r = std::abs(value);
    if (r < aLower - slack || r > aUpper + slack) return false;
    double t = std::arg(value);
    while (t < bLower - slack) t += 2 * kPi;
    return t <= bUpper + slack;
}

std::vector<C> preimages(const HolomorphicMap& map, C w, const ZChart& chart) {
    std::vector<C> roots;
    seeds(chart, [&](C z) {
        if (newton(map, w, z, 60, 1e-12) && chart.contains(z)) addRoot(roots, z, 1e-5);
    });
    sortRoots(roots);
    return roots;
}

std::vector<C> criticalPoints(const HolomorphicMap& map, const ZChart& chart) {
    const auto second = [&](C z) {
        const double h = 1e-4 * std::max(1.0, std::abs(z));
        return (map(z + h) - 2.0 * map(z) + map(z - h)) / (h * h);
    };
    std::vector<C> roots;
    seeds(chart, [&](C z) {
        for (int k = 0; k < 80; ++k) {
            const C d = map.derivative(z), dd = second(z);
            if (!finite(d) || !finite(dd)) return;
            if (std::abs(d) < 1e-7) {
                // f' ~ (z - c)^m: a Newton step estimates the remaining distance to c.
                if (chart.contains(z)) addRoot(roots, z, 2e-2);
                return;
            }
            if (std::abs(dd) == 0) return;
            z -= d / dd;
        }
    });
    sortRoots(roots);
    return roots;
}

std::vector<C> liftPath(const HolomorphicMap& map, const std::vector<C>& path, C z0) {
    if (path.empty()) return {};
    C z = z0;
    if (!newton(map, path.front(), z, 60, 1e-10)) throw std::invalid_argument("riemann: the lift must start on the fibre");
    std::vector<C> lift{z};
    for (std::size_t k = 1; k < path.size(); ++k) {
        z = step(map, z, path[k - 1], path[k], 0);
        lift.push_back(z);
    }
    return lift;
}

Monodromy monodromy(const HolomorphicMap& map, C centre, double radius, const ZChart& chart, std::size_t points) {
    if (!(radius > 0) || points < 3) throw std::invalid_argument("riemann: a loop needs a positive radius and 3 points");
    Monodromy out{centre, radius, preimages(map, centre + radius, chart), {}, {}};
    std::vector<C> loop(points);
    for (std::size_t k = 0; k < points; ++k) loop[k] = centre + std::polar(radius, 2 * kPi * double(k) / double(points - 1));
    for (const auto start : out.fibre) {
        out.lifts.push_back(liftPath(map, loop, start));
        const C end = out.lifts.back().back();
        int match = -1;
        for (std::size_t j = 0; j < out.fibre.size(); ++j)
            if (std::abs(out.fibre[j] - end) < 1e-5) match = int(j);
        out.permutation.push_back(match);
    }
    return out;
}

std::vector<std::vector<C>> liftSegment(const HolomorphicMap& map, C w0, C w1, const ZChart& chart, std::size_t points) {
    if (points < 3) throw std::invalid_argument("riemann: a segment needs 3 points");
    // From the middle to each end, with points clustering at the end.
    const C middle = 0.5 * (w0 + w1);
    const auto half = [&](C end) {
        std::vector<C> path;
        for (std::size_t k = 0; k < points / 2; ++k) {
            const double s = 1.0 - double(k) / double(points / 2);
            path.push_back(end + (middle - end) * s * s);
        }
        // Geometrically down to the inset: near a critical value the branch behaves as a root of w - end.
        for (double t = 1.0 / double(points * points / 4); t > 4e-9; t *= 0.5) path.push_back(end + (middle - end) * t);
        path.push_back(end + (middle - end) * 2e-9);
        return path;
    };
    std::vector<std::vector<C>> lifts;
    for (const auto start : preimages(map, middle, chart)) {
        auto first = liftPath(map, half(w0), start);
        const auto second = liftPath(map, half(w1), start);
        std::reverse(first.begin(), first.end());
        first.insert(first.end(), second.begin() + 1, second.end());
        lifts.push_back(std::move(first));
    }
    return lifts;
}

GridFieldSeries riemannSurface(const std::string& f, const std::string& g, const ZChart& chart, const std::string& height) {
    if (height != "re_z" && height != "im_z") throw std::invalid_argument("riemann: height is re_z or im_z");
    if (!(chart.aUpper > chart.aLower) || !(chart.bUpper > chart.bLower) || chart.aPoints < 2 || chart.bPoints < 2)
        throw std::invalid_argument("riemann: the chart needs increasing bounds and two points per axis");
    const HolomorphicMap map(f, g);
    auto domain = FunctionDomain::supplied(2);
    domain.names = chart.polar ? std::vector<std::string>{"|z|", "arg z"} : std::vector<std::string>{"Re z", "Im z"};
    GridField field;
    field.grid = DomainGrid::box(domain, {chart.aLower, chart.bLower}, {chart.aUpper, chart.bUpper}, chart.aPoints);
    field.grid.axes[1].points = chart.bPoints;
    field.outputs = 2;
    field.outputNames = {"w", "g"};
    field.complexValued = true;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (std::size_t k = 0; k < field.grid.size(); ++k) {
        double q[2];
        field.grid.point(k, q);
        const C z = chart.z(q[0], q[1]);
        const C w = map(z), value = map.function(z);
        const bool ok = finite(w) && finite(value);
        field.values.push_back(ok ? w : C(nan, nan));
        field.values.push_back(ok ? value : C(nan, nan));
        field.status.push_back(ok ? GridStatus::valid : GridStatus::undefined);
    }
    GridFieldSeries series;
    series.frames = {std::move(field)};
    series.frameTime = {0};
    series.metadata = json::Value(json::Value::Object{
        {"riemann", json::Value(json::Value::Object{{"map", json::Value(f)}, {"function", json::Value(g)},
                                                     {"chart", json::Value(chart.polar ? "polar" : "cartesian")},
                                                     {"height", json::Value(height)}})}});
    return series;
}

}  // namespace dynsyslab::core
