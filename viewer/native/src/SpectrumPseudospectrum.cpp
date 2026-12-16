#include "SpectrumPseudospectrum.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <vector>

namespace dsl {
namespace {
using cplx = std::complex<double>;
constexpr int kResampled = 541;   // points a side of a resampled lattice
constexpr int kBands = 14;
constexpr const char* kContour = "#D8242A";

// Distinct values of v, merging rounding differences, with the tolerance used.
std::pair<std::vector<double>, double> axis(std::vector<double> v) {
    std::sort(v.begin(), v.end());
    const double tolerance = 1e-7 * std::max(1e-300, v.back() - v.front());
    std::vector<double> out;
    for (const double x : v) if (out.empty() || x - out.back() > tolerance) out.push_back(x);
    return {out, tolerance};
}

struct Lattice {
    std::vector<double> xs, ys, z;   // z row-major over (ys, xs): log10 of the smallest residual
    bool valid() const { return xs.size() > 1 && ys.size() > 1; }
    double at(double x, double y) const {   // bilinear; NaN outside
        if (x < xs.front() || x > xs.back() || y < ys.front() || y > ys.back()) return NAN;
        const int n = int(xs.size()), m = int(ys.size());
        const int i = std::clamp(int(std::upper_bound(xs.begin(), xs.end(), x) - xs.begin()) - 1, 0, n - 2);
        const int j = std::clamp(int(std::upper_bound(ys.begin(), ys.end(), y) - ys.begin()) - 1, 0, m - 2);
        const double u = (x - xs[i]) / (xs[i + 1] - xs[i]), w = (y - ys[j]) / (ys[j + 1] - ys[j]);
        const auto v = [&](int a, int b) { return z[std::size_t(b) * n + a]; };
        return (1 - u) * (1 - w) * v(i, j) + u * (1 - w) * v(i + 1, j) + (1 - u) * w * v(i, j + 1) + u * w * v(i + 1, j + 1);
    }
};

// The points as a lattice in their own coordinates, or an invalid lattice.
Lattice lattice(const std::vector<cplx>& points, const std::vector<double>& minimum) {
    std::vector<double> re, im;
    for (const auto z : points) {
        if (!std::isfinite(z.real()) || !std::isfinite(z.imag())) return {};
        re.push_back(z.real()); im.push_back(z.imag());
    }
    auto [xs, tx] = axis(re);
    auto [ys, ty] = axis(im);
    if (xs.size() < 2 || ys.size() < 2 || xs.size() * ys.size() != points.size()) return {};
    Lattice out{xs, ys, std::vector<double>(points.size(), NAN)};
    for (std::size_t k = 0; k < points.size(); ++k) {
        const auto i = std::size_t(std::lower_bound(xs.begin(), xs.end(), points[k].real() - tx) - xs.begin());
        const auto j = std::size_t(std::lower_bound(ys.begin(), ys.end(), points[k].imag() - ty) - ys.begin());
        out.z[j * xs.size() + i] = std::log10(std::max(minimum[k], 1e-10));   // floored: an exact zero would set the scale
    }
    return out;
}
// The colours' range and the contour lines, from the log10 residuals where they were computed.
void finish(Trace& t, const std::vector<double>& computed) {
    t.colorMap = "viridis-reversed"; t.colorBands = kBands;
    std::vector<double> sorted;
    for (const double v : computed) if (std::isfinite(v) && v > -10) sorted.push_back(v);   // not the floored zeros
    if (sorted.empty()) return;
    std::sort(sorted.begin(), sorted.end());
    const double low = sorted[sorted.size() / 100], high = sorted.back();
    if (high > low) t.colorLimits = std::pair{low, high};
    t.contourValues = t.z;
    t.contourColor = kContour;
    for (double level = std::ceil(2 * std::max(sorted.front(), low - 1)) / 2; level < high; level += 0.5) t.contourLevels.push_back(level);
}
}  // namespace

std::optional<Trace> pseudospectrumTrace(const dynsyslab::core::Spectrum& own, bool discrete, double dt, std::string& why) {
    const auto& p = own.pseudospectrum();
    if (!p || p->empty()) { why = "no pseudospectrum"; return std::nullopt; }
    const double step = own.sampleInterval();
    // The computed plane: a lattice in mu, else (a sampled spectrum) in lambda = log(mu)/step.
    bool inRates = false;
    auto grid = lattice(p->grid, p->minimum);
    if (!grid.valid() && step > 0) {
        std::vector<cplx> rates;
        for (const auto z : p->grid) rates.push_back(std::log(z) / step);
        grid = lattice(rates, p->minimum);
        inRates = true;
    }
    if (!grid.valid()) {
        why = "The pseudospectrum grid is a lattice neither in mu nor in lambda; it is not drawn.";
        return std::nullopt;
    }
    Trace t;
    t.label = "pseudospectrum"; t.heatmap = true; t.encoding = "scalar";
    const bool samePlane = discrete ? !inRates && step > 0 && std::abs(dt - step) < 1e-12 * dt : inRates || step <= 0;
    if (samePlane) {
        t.x = grid.xs; t.y = grid.ys; t.z = grid.z;
    } else {
        // Plotted plane -> lambda -> computed plane.
        const auto toComputed = [&](cplx shown) {
            const cplx lambda = discrete ? std::log(shown) / dt : shown;
            return inRates ? lambda : std::exp(lambda * step);
        };
        const auto toShown = [&](cplx computed) {
            const cplx lambda = inRates ? computed : std::log(computed) / step;
            return discrete ? std::exp(lambda * dt) : lambda;
        };
        double x0 = INFINITY, x1 = -INFINITY, y0 = INFINITY, y1 = -INFINITY;   // the computed region, carried over
        for (const double x : grid.xs)
            for (const double y : grid.ys) {
                const auto s = toShown({x, y});
                if (!std::isfinite(s.real()) || !std::isfinite(s.imag())) continue;
                x0 = std::min(x0, s.real()); x1 = std::max(x1, s.real()); y0 = std::min(y0, s.imag()); y1 = std::max(y1, s.imag());
            }
        if (!(x1 > x0) || !(y1 > y0)) { why = "The pseudospectrum grid does not map onto this plane."; return std::nullopt; }
        for (int k = 0; k < kResampled; ++k) {
            t.x.push_back(x0 + (x1 - x0) * k / (kResampled - 1));
            t.y.push_back(y0 + (y1 - y0) * k / (kResampled - 1));
        }
        for (const double y : t.y)
            for (const double x : t.x) {
                const auto c = toComputed({x, y});
                t.z.push_back(std::isfinite(c.real()) && std::isfinite(c.imag()) ? grid.at(c.real(), c.imag()) : NAN);
            }
    }
    t.zShape = {int(t.y.size()), int(t.x.size())};
    finish(t, grid.z);
    return t;
}

Trace exactPseudospectrumTrace(std::vector<cplx> eigenvalues, const std::array<double, 4>& box) {
    constexpr int side = 401;
    Trace t;
    t.label = "pseudospectrum"; t.heatmap = true; t.encoding = "scalar"; t.zShape = {side, side};
    for (int k = 0; k < side; ++k) {
        t.x.push_back(box[0] + (box[1] - box[0]) * k / (side - 1));
        t.y.push_back(box[2] + (box[3] - box[2]) * k / (side - 1));
    }
    std::vector<cplx> grid;
    grid.reserve(std::size_t(side) * side);
    for (const double y : t.y) for (const double x : t.x) grid.emplace_back(x, y);
    for (const double r : dynsyslab::core::normalPseudospectrum(std::move(eigenvalues), std::move(grid)).minimum) t.z.push_back(std::log10(std::max(r, 1e-10)));
    finish(t, t.z);
    return t;
}

Trace pseudospectrumContourKey() {
    Trace t;
    t.label = "Half-decade residual contours"; t.color = kContour; t.lineStyle = "solid"; t.lineWidthPoints = 1.0;
    return t;
}
}  // namespace dsl
