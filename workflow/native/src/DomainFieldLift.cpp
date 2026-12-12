// domain_field "lift" (DomainFieldLift.hpp).
#include "DomainFieldLift.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>
#include <vector>

namespace dynsyslab::workflow::postprocess_detail {
namespace c = dynsyslab::core;
namespace {
using Point = std::array<double, 3>;

using Triangle = std::array<std::size_t, 3>;  // state-grid nodes

// Triangles of the state grid whose corners are all valid, two per cell.
std::vector<Triangle> triangles(const std::vector<char>& valid, std::size_t nx, std::size_t ny) {
    std::vector<Triangle> out;
    for (std::size_t j = 0; j + 1 < ny; ++j)
        for (std::size_t i = 0; i + 1 < nx; ++i) {
            const auto k = i + nx * j;
            for (const auto& t : {Triangle{k, k + 1, k + nx + 1}, Triangle{k, k + nx + 1, k + nx}})
                if (valid[t[0]] && valid[t[1]] && valid[t[2]]) out.push_back(t);
        }
    return out;
}

// Grid neighbours: within two steps of any corner. They touch by construction and are not another sheet.
bool near(std::size_t a, std::size_t b, std::size_t nx) {
    const auto di = std::abs(std::ptrdiff_t(a % nx) - std::ptrdiff_t(b % nx));
    const auto dj = std::abs(std::ptrdiff_t(a / nx) - std::ptrdiff_t(b / nx));
    return std::max(di, dj) <= 2;
}

// Triangles filed by the cells of a uniform grid over their first two image coordinates (scaled to [0, 1]).
constexpr int kBins = 96;
int bin(double v) { return std::clamp(int(v * kBins), 0, kBins - 1); }
std::vector<std::vector<std::size_t>> file(const std::vector<Point>& q, const std::vector<Triangle>& mesh) {
    std::vector<std::vector<std::size_t>> cells(kBins * kBins);
    for (std::size_t t = 0; t < mesh.size(); ++t) {
        const auto& m = mesh[t];
        const auto range = [&](int d) { return std::minmax({q[m[0]][d], q[m[1]][d], q[m[2]][d]}); };
        const auto x = range(0), y = range(1);
        for (int i = bin(x.first); i <= bin(x.second); ++i)
            for (int j = bin(y.first); j <= bin(y.second); ++j) cells[std::size_t(i + kBins * j)].push_back(t);
    }
    return cells;
}

// Share of states whose (y_1, y_2) is also covered by a triangle away from them: where two coordinates are not one to one.
double overlap2d(const std::vector<Point>& q, const std::vector<char>& valid, const std::vector<Triangle>& mesh,
                 const std::vector<std::vector<std::size_t>>& cells, std::size_t nx) {
    std::size_t total = 0, covered = 0;
    for (std::size_t k = 0; k < q.size(); ++k) {
        if (!valid[k]) continue;
        ++total;
        for (const auto t : cells[std::size_t(bin(q[k][0]) + kBins * bin(q[k][1]))]) {
            const auto& m = mesh[t];
            if (near(k, m[0], nx) || near(k, m[1], nx) || near(k, m[2], nx)) continue;
            const auto side = [&](std::size_t a, std::size_t b) {
                return (q[b][0] - q[a][0]) * (q[k][1] - q[a][1]) - (q[b][1] - q[a][1]) * (q[k][0] - q[a][0]);
            };
            const double u = side(m[0], m[1]), v = side(m[1], m[2]), w = side(m[2], m[0]);
            // Edges count (mirror-image samples land exactly on them); a flat triangle covers nothing.
            const double e = 1e-12;
            if (std::abs(u + v + w) > e && ((u >= -e && v >= -e && w >= -e) || (u <= e && v <= e && w <= e))) { ++covered; break; }
        }
    }
    return total ? double(covered) / double(total) : 0.0;
}

Point minus(const Point& a, const Point& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
Point cross(const Point& a, const Point& b) { return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
double dot(const Point& a, const Point& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

// Does the segment pq pass through the interior of the triangle abc (Moller and Trumbore, J. Graphics Tools 2, 1997)?
bool pierces(const Point& p, const Point& end, const Point& a, const Point& b, const Point& c0) {
    const auto direction = minus(end, p), e1 = minus(b, a), e2 = minus(c0, a), h = cross(direction, e2);
    const double det = dot(e1, h);
    if (std::abs(det) < 1e-18) return false;
    const auto s = minus(p, a), r = cross(s, e1);
    const double u = dot(s, h) / det, v = dot(direction, r) / det, t = dot(e2, r) / det;
    return u > 1e-9 && v > 1e-9 && u + v < 1 - 1e-9 && t > 1e-9 && t < 1 - 1e-9;
}

// Share of triangles crossed by, or crossing, one away from them: self-intersections of the lifted surface.
double crossing3d(const std::vector<Point>& q, const std::vector<Triangle>& mesh,
                  const std::vector<std::vector<std::size_t>>& cells, std::size_t nx) {
    std::vector<char> hit(mesh.size(), 0);
    for (const auto& cell : cells)
        for (std::size_t i = 0; i < cell.size(); ++i)
            for (std::size_t j = i + 1; j < cell.size(); ++j) {
                const auto a = cell[i], b = cell[j];
                if (hit[a] && hit[b]) continue;
                const auto& s = mesh[a];
                const auto& t = mesh[b];
                bool adjacent = false, apart = false;
                for (const auto m : s)
                    for (const auto n : t) adjacent = adjacent || near(m, n, nx);
                if (adjacent) continue;
                for (int d = 0; d < 3; ++d) {
                    const auto x = std::minmax({q[s[0]][d], q[s[1]][d], q[s[2]][d]});
                    const auto y = std::minmax({q[t[0]][d], q[t[1]][d], q[t[2]][d]});
                    apart = apart || x.second < y.first || y.second < x.first;
                }
                if (apart) continue;
                bool crossed = false;
                for (int e = 0; e < 3 && !crossed; ++e)
                    crossed = pierces(q[s[e]], q[s[(e + 1) % 3]], q[t[0]], q[t[1]], q[t[2]])
                           || pierces(q[t[e]], q[t[(e + 1) % 3]], q[s[0]], q[s[1]], q[s[2]]);
                if (crossed) hit[a] = hit[b] = 1;
            }
    return mesh.empty() ? 0.0 : double(std::count(hit.begin(), hit.end(), 1)) / double(mesh.size());
}

// The image scaled to the unit box.
std::vector<Point> scaled(const std::vector<Point>& y, const std::vector<char>& valid) {
    Point low{}, high{};
    low.fill(std::numeric_limits<double>::infinity());
    high.fill(-std::numeric_limits<double>::infinity());
    for (std::size_t k = 0; k < y.size(); ++k)
        if (valid[k])
            for (int d = 0; d < 3; ++d) { low[d] = std::min(low[d], y[k][d]); high[d] = std::max(high[d], y[k][d]); }
    std::vector<Point> q(y.size(), Point{});
    for (std::size_t k = 0; k < y.size(); ++k)
        for (int d = 0; d < 3; ++d) q[k][d] = valid[k] && high[d] > low[d] ? (y[k][d] - low[d]) / (high[d] - low[d]) : 0.0;
    return q;
}
}  // namespace

Lift liftField(const c::GridField& psi, const c::Observable& map, std::optional<std::size_t> height) {
    const auto& grid = psi.grid;
    if (grid.axes.size() != 2) throw std::invalid_argument("domain_field lift needs a 2-D grid of states");
    if (psi.outputs != 1) throw std::invalid_argument("domain_field lift needs one function");
    const auto outputs = map.outputDimension();
    if (!(outputs == 3 && !height) && !(outputs == 2 && height))
        throw std::invalid_argument("domain_field lift needs a map with 3 outputs, or 2 outputs and \"height\": a state component");
    if (height && *height >= grid.dimension()) throw std::invalid_argument("domain_field lift height is a state component");
    const std::size_t nx = grid.axes[0].points, ny = grid.axes[1].points, n = grid.size();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    std::vector<Point> y(n, Point{nan, nan, nan});
    std::vector<std::complex<double>> values(n);
    std::vector<char> valid(n, 0);
    std::vector<double> x(grid.dimension());
    for (std::size_t k = 0; k < n; ++k) {
        grid.point(k, x.data());
        values[k] = psi.value(k);
        try {
            const auto v = map.evaluateReal(x.data());
            y[k] = {v.at(0), v.at(1), height ? x[*height] : v.at(2)};
        } catch (const std::exception&) {
            continue;
        }
        valid[k] = psi.status[k] == c::GridStatus::valid && std::isfinite(y[k][0]) && std::isfinite(y[k][1])
                && std::isfinite(y[k][2]) && std::isfinite(std::abs(values[k]));
    }
    Lift out;
    auto& f = out.field;
    f.grid = grid;
    f.outputs = 5;
    f.outputNames = {psi.outputNames.empty() ? std::string("psi") : psi.outputNames.front(), "y_1", "y_2", "y_3", "orientation"};
    f.complexValued = true;
    std::size_t plus = 0, minus = 0;
    for (std::size_t k = 0; k < n; ++k) {
        const auto i = k % nx, j = k / nx;
        const auto left = i > 0 ? k - 1 : k, right = i + 1 < nx ? k + 1 : k;
        const auto down = j > 0 ? k - nx : k, up = j + 1 < ny ? k + nx : k;
        double sign = nan;
        if (valid[k] && valid[left] && valid[right] && valid[down] && valid[up]) {
            const double det = (y[right][0] - y[left][0]) * (y[up][1] - y[down][1])
                             - (y[up][0] - y[down][0]) * (y[right][1] - y[left][1]);
            sign = det > 0 ? 1.0 : det < 0 ? -1.0 : 0.0;
            if (det > 0) ++plus;
            if (det < 0) ++minus;
        }
        f.values.push_back(valid[k] ? values[k] : std::complex<double>(nan, nan));
        for (int d = 0; d < 3; ++d) f.values.emplace_back(valid[k] ? y[k][d] : nan);
        f.values.emplace_back(sign);
        f.status.push_back(valid[k] ? c::GridStatus::valid : c::GridStatus::undefined);
    }
    c::json::Value::Array names;
    const auto& labels = map.descriptor().outputNames;
    for (std::size_t d = 0; d < 3; ++d)
        names.emplace_back(d < labels.size() && !labels[d].empty() ? labels[d]
                           : d == 2 && height && *height < grid.domain.names.size() ? grid.domain.names[*height]
                           : "y_" + std::to_string(d + 1));
    const auto oriented = std::max<std::size_t>(plus + minus, 1);
    const auto q = scaled(y, valid);
    const auto mesh = triangles(valid, nx, ny);
    const auto cells = file(q, mesh);
    out.report = c::json::Value(c::json::Value::Object{
        {"names", c::json::Value(std::move(names))},
        {"overlap_2d", c::json::Value(overlap2d(q, valid, mesh, cells, nx))},
        {"crossing_3d", c::json::Value(crossing3d(q, mesh, cells, nx))},
        {"minority_orientation_share", c::json::Value(double(std::min(plus, minus)) / double(oriented))}});
    return out;
}

}  // namespace dynsyslab::workflow::postprocess_detail
