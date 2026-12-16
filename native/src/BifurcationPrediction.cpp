// core/BifurcationPrediction.hpp: the logistic template and its fit to a system's first flips.
#include <dynsyslab/core/BifurcationPrediction.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace dynsyslab::core {
namespace {

constexpr double kRInfinity = 3.5699456718709449;   // Feigenbaum point of the logistic map
constexpr double kLow = 2.8, kHigh = 4.0;
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

double iterate(double r, double x, std::size_t n) {
    for (std::size_t i = 0; i < n; ++i) x = r * x * (1 - x);
    return x;
}

// The cycle of period p at the logistic flip r: there (f^p)' = -1, so Newton on f^p(x) - x is well conditioned.
std::vector<double> flipCycle(double r, std::size_t p) {
    double x = iterate(r, 0.5, 20000 * p);
    for (int it = 0; it < 60; ++it) {
        double y = x, d = 1;
        for (std::size_t i = 0; i < p; ++i) { d *= r * (1 - 2 * y); y = r * y * (1 - y); }
        const double step = (y - x) / (d - 1);
        x -= step;
        if (std::abs(step) < 1e-14) break;
    }
    std::vector<double> out;
    for (std::size_t i = 0; i < p; ++i) { out.push_back(x); x = r * x * (1 - x); }
    return out;
}

// r where f^p has multiplier -1 for the cycle born at flip k-1 (k = 1, 2, ...), by bisection on the multiplier.
double logisticFlip(std::size_t k) {
    static const std::array<double, 10> known{3.0, 3.4494897427831781, 3.5440903595519228, 3.5644072660954, 3.5687594195,
        3.5696916098, 3.5698912594, 3.5699340, 3.5699431, 3.5699451};
    return k <= known.size() ? known[k - 1] : kRInfinity;
}

// The first superstable parameter of period p above r = from: the first root of f^p(1/2) - 1/2.
double superstable(std::size_t p, double from) {
    const auto g = [p](double r) { return iterate(r, 0.5, p) - 0.5; };
    constexpr int kScan = 200000;
    double a = from, fa = g(a);
    for (int i = 1; i <= kScan; ++i) {
        double b = from + (kHigh - from) * double(i) / kScan;
        const double fb = g(b);
        if (fa * fb < 0) {
            for (int it = 0; it < 60; ++it) {
                const double m = 0.5 * (a + b), fm = g(m);
                if (fa * fm <= 0) b = m; else { a = m; fa = fm; }
            }
            return 0.5 * (a + b);
        }
        a = b; fa = fb;
    }
    return kNaN;
}

// Least squares y ~ X q by the normal equations; false when they are singular.
bool leastSquares(const std::vector<std::vector<double>>& X, const std::vector<double>& y, std::vector<double>& q) {
    const std::size_t n = X.front().size();
    std::vector<std::vector<double>> m(n, std::vector<double>(n + 1, 0.0));
    for (std::size_t i = 0; i < X.size(); ++i)
        for (std::size_t a = 0; a < n; ++a) {
            for (std::size_t b = 0; b < n; ++b) m[a][b] += X[i][a] * X[i][b];
            m[a][n] += X[i][a] * y[i];
        }
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t pivot = c;
        for (std::size_t r = c + 1; r < n; ++r) if (std::abs(m[r][c]) > std::abs(m[pivot][c])) pivot = r;
        std::swap(m[c], m[pivot]);
        if (!(std::abs(m[c][c]) > 1e-13)) return false;
        for (std::size_t r = 0; r < n; ++r) {
            if (r == c) continue;
            const double f = m[r][c] / m[c][c];
            for (std::size_t j = c; j <= n; ++j) m[r][j] -= f * m[c][j];
        }
    }
    q.assign(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) q[i] = m[i][n] / m[i][i];
    return true;
}

// The terms of the state map, in the order they are added as data allows: 1, x, then x^2, da, da x.
std::vector<double> terms(double x, double da, std::size_t count) {
    const std::array<double, 5> all{1, x, da, x * x, da * x};
    return {all.begin(), all.begin() + count};
}

// The five coefficients {q0, q1, q2, q3, q4} of q0 + q1 x + q2 x^2 + da (q3 + q4 x).
double value(const std::vector<double>& q, double x, double da) { return q[0] + x * (q[1] + x * q[2]) + da * (q[3] + x * q[4]); }

}  // namespace

double BifurcationPrediction::systemParameter(double r) const {
    const double d = r - kRInfinity;
    return parameterMap[0] + d * (parameterMap[1] + d * parameterMap[2]);
}

double BifurcationPrediction::templateParameter(double amplitude) const {
    const double c = parameterMap[0] - amplitude, b = parameterMap[1], a = parameterMap[2];
    double d = -c / b;
    if (a != 0) {
        const double disc = b * b - 4 * a * c;
        if (disc < 0) return kNaN;
        d = -2 * c / (b + std::copysign(std::sqrt(disc), b));   // the branch through the affine solution
    }
    const double r = kRInfinity + d;
    return r >= kLow && r <= kHigh ? r : kNaN;
}

BifurcationPrediction predictBifurcation(const std::vector<PredictionFlip>& flips, const PredictionOptions& options) {
    const std::size_t n = flips.size();
    if (n < 2 || n > 6) throw std::invalid_argument("bifurcation prediction needs two to six flips");
    if (!(options.last > options.first) || options.columns < 2 || options.columns > 8192 || options.samples > 1024
        || options.critical > 16)
        throw std::invalid_argument("bifurcation prediction: bad diagram bounds or sizes");
    BifurcationPrediction out;

    // Parameter map through the deepest flips.
    const auto d = [](std::size_t k) { return logisticFlip(k) - kRInfinity; };
    const double a2 = flips[n - 1].amplitude, a1 = flips[n - 2].amplitude;
    const double affine = (a2 - a1) / (d(n) - d(n - 1));
    out.parameterMap = {a2 - affine * d(n), affine, 0.0};
    if (n >= 3) {
        const double a0 = flips[n - 3].amplitude;
        const double x0 = d(n - 2), x1 = d(n - 1), x2 = d(n);
        const double s01 = (a1 - a0) / (x1 - x0), s12 = (a2 - a1) / (x2 - x1);
        const double c2 = (s12 - s01) / (x2 - x0), c1 = s01 - c2 * (x0 + x1), c0 = a0 - x0 * (c1 + c2 * x0);
        // Keep the curvature only while the map stays monotone over the whole template.
        if ((c1 + 2 * c2 * (kLow - kRInfinity)) * c1 > 0 && (c1 + 2 * c2 * (kHigh - kRInfinity)) * c1 > 0)
            out.parameterMap = {c0, c1, c2};
    }
    if (!(std::abs(out.parameterMap[1]) > 0)) throw std::invalid_argument("bifurcation prediction: the flips coincide");
    out.accumulation = out.parameterMap[0];

    // State map on the cycles of the deepest three flips, each matched to the logistic cycle in time order.
    const std::size_t dim = flips.back().cycle.empty() ? 0 : flips.back().cycle.front().size();
    const std::size_t lowest = n >= 3 ? n - 3 : 0;
    std::vector<std::vector<double>> reference;
    std::size_t points = 0;
    for (std::size_t k = lowest; k < n; ++k) {
        const std::size_t p = std::size_t(1) << k;
        if (flips[k].cycle.size() != p || !dim)
            throw std::invalid_argument("bifurcation prediction: flip k needs its 2^(k-1) cycle points");
        reference.push_back(flipCycle(logisticFlip(k + 1), p));
        points += p;
    }
    out.reference = flips.back().amplitude;
    const std::size_t count = std::min<std::size_t>(5, points);
    std::vector<double> scale(dim, 1.0);
    for (std::size_t c = 0; c < dim; ++c) {
        double low = std::numeric_limits<double>::infinity(), high = -low;
        for (std::size_t k = lowest; k < n; ++k)
            for (const auto& x : flips[k].cycle) { low = std::min(low, x.at(c)); high = std::max(high, x.at(c)); }
        if (high > low) scale[c] = high - low;
    }
    std::vector<std::size_t> shift(n - lowest, 0);
    double best = std::numeric_limits<double>::infinity();
    for (bool more = true; more;) {
        std::vector<std::vector<double>> X, maps;
        for (std::size_t k = lowest; k < n; ++k) {
            const auto& x = reference[k - lowest];
            for (std::size_t i = 0; i < x.size(); ++i)
                X.push_back(terms(x[(i + shift[k - lowest]) % x.size()], flips[k].amplitude - out.reference, count));
        }
        double worst = 0, sum = 0;
        bool solved = true;
        for (std::size_t c = 0; c < dim && solved; ++c) {
            std::vector<double> y, q;
            for (std::size_t k = lowest; k < n; ++k)
                for (const auto& x : flips[k].cycle) y.push_back(x.at(c));
            solved = leastSquares(X, y, q);
            if (!solved) break;
            for (std::size_t i = 0; i < X.size(); ++i) {
                double fitted = 0;
                for (std::size_t j = 0; j < count; ++j) fitted += X[i][j] * q[j];
                worst = std::max(worst, std::abs(fitted - y[i]));
                sum += std::pow((fitted - y[i]) / scale[c], 2);
            }
            q.resize(5, 0.0);
            maps.push_back({q[0], q[1], q[3], q[2], q[4]});
        }
        if (solved && sum < best) { best = sum; out.stateMap = maps; out.fitResidual = worst; }
        more = false;
        for (std::size_t k = 0; k < shift.size() && !more; ++k) {
            if (++shift[k] < reference[k].size()) more = true;
            else shift[k] = 0;
        }
    }
    if (out.stateMap.empty()) throw std::invalid_argument("bifurcation prediction: the flip cycles are degenerate");

    // Predicted events.
    const auto mark = [&](std::vector<PredictionMark>& list, const std::string& name, double r) {
        if (std::isfinite(r)) list.push_back({name, out.systemParameter(r)});
    };
    for (std::size_t k = n + 1; k <= n + 3; ++k) mark(out.flips, "flip to " + std::to_string(std::size_t(1) << k), logisticFlip(k));
    // Band-merging points of the logistic map: 2^m bands become 2^(m-1) (homoclinic points of the period-2^(m-1) orbit).
    const std::array<double, 4> merge{3.6785735104283222, 3.5925721841, 3.5748049387, 3.5709859403};
    for (std::size_t m = 1; m <= merge.size(); ++m)
        mark(out.merges, std::to_string(1 << m) + " to " + std::to_string(1 << (m - 1)) + " bands", merge[m - 1]);
    for (const std::size_t period : {std::size_t(6), std::size_t(7), std::size_t(5), std::size_t(3)})
        mark(out.windows, "period " + std::to_string(period), superstable(period, kRInfinity));

    // The template diagram carried to the system's variables.
    out.orbit.assign(dim, {});
    out.critical.assign(dim, std::vector<std::vector<double>>(options.critical));
    out.saddle.assign(dim, {});
    for (std::size_t i = 0; i < options.columns; ++i) {
        const double a = options.first + (options.last - options.first) * double(i) / double(options.columns - 1);
        const double r = out.templateParameter(a);
        if (!std::isfinite(r)) continue;
        out.parameters.push_back(a);
        double x = iterate(r, 0.5, options.transient);
        std::vector<double> samples(options.samples), q(options.critical);
        for (auto& s : samples) { x = r * x * (1 - x); s = x; }
        double y = 0.5;
        for (auto& v : q) { y = r * y * (1 - y); v = y; }
        for (std::size_t c = 0; c < dim; ++c) {
            std::vector<double> column(samples.size());
            std::transform(samples.begin(), samples.end(), column.begin(), [&](double s) { return value(out.stateMap[c], s, a - out.reference); });
            out.orbit[c].push_back(std::move(column));
            for (std::size_t k = 0; k < q.size(); ++k) out.critical[c][k].push_back(value(out.stateMap[c], q[k], a - out.reference));
            out.saddle[c].push_back(value(out.stateMap[c], 1 - 1 / r, a - out.reference));
        }
    }
    return out;
}

}  // namespace dynsyslab::core
