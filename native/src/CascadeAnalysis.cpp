// Cascade analysis (core/CascadeAnalysis.hpp): crossover curve D(s), corrections, scaling decomposition, Aitken limits and
// log-periodic fits. References in the header and in docs/architecture/CASCADE_ANALYSIS.md.
#include <dynsyslab/core/CascadeAnalysis.hpp>

#include <dynsyslab/core/MapCascade.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

using DD = numerics::DoubleDouble;

double magnitude(DD v) { return std::abs(v.toDouble()); }

// Gaussian elimination with partial pivoting in double-double.
std::vector<DD> solveDD(std::vector<std::vector<DD>> a, std::vector<DD> b) {
    const std::size_t n = b.size();
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t p = c;
        for (std::size_t r = c + 1; r < n; ++r) if (magnitude(a[r][c]) > magnitude(a[p][c])) p = r;
        if (a[p][c].hi == 0) throw std::runtime_error("scaling decomposition: singular system (repeated exponents?)");
        std::swap(a[p], a[c]); std::swap(b[p], b[c]);
        for (std::size_t r = c + 1; r < n; ++r) {
            const DD f = a[r][c] / a[c][c];
            for (std::size_t k = c; k < n; ++k) a[r][k] -= f * a[c][k];
            b[r] -= f * b[c];
        }
    }
    for (std::size_t c = n; c-- > 0;) {
        for (std::size_t k = c + 1; k < n; ++k) b[c] -= a[c][k] * b[k];
        b[c] /= a[c][c];
    }
    return b;
}

// Least squares by the normal equations (small, well-scaled problems); returns the coefficients and (A^T A)^-1.
std::vector<double> leastSquares(const std::vector<std::vector<double>>& rows, const std::vector<double>& y,
                                 std::vector<std::vector<double>>& inverse) {
    const std::size_t n = rows.front().size();
    std::vector<std::vector<double>> m(n, std::vector<double>(2 * n, 0.0));
    std::vector<double> rhs(n, 0.0);
    for (std::size_t r = 0; r < rows.size(); ++r)
        for (std::size_t i = 0; i < n; ++i) {
            rhs[i] += rows[r][i] * y[r];
            for (std::size_t j = 0; j < n; ++j) m[i][j] += rows[r][i] * rows[r][j];
        }
    for (std::size_t i = 0; i < n; ++i) m[i][n + i] = 1;
    for (std::size_t c = 0; c < n; ++c) {   // Gauss-Jordan
        std::size_t p = c;
        for (std::size_t r = c + 1; r < n; ++r) if (std::abs(m[r][c]) > std::abs(m[p][c])) p = r;
        if (m[p][c] == 0) throw std::runtime_error("log-periodic fit: singular normal equations (too few distinct points)");
        std::swap(m[p], m[c]);
        const double d = m[c][c];
        for (auto& v : m[c]) v /= d;
        for (std::size_t r = 0; r < n; ++r) {
            if (r == c) continue;
            const double f = m[r][c];
            for (std::size_t k = 0; k < 2 * n; ++k) m[r][k] -= f * m[c][k];
        }
    }
    inverse.assign(n, std::vector<double>(n));
    std::vector<double> coefficients(n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            inverse[i][j] = m[i][n + j];
            coefficients[i] += inverse[i][j] * rhs[j];
        }
    return coefficients;
}

}  // namespace

CascadeRatios henonCrossoverCascade(double c, std::size_t levels) {
    if (!(c >= 0) || !std::isfinite(c)) throw std::invalid_argument("henon crossover cascade: c must be finite and >= 0");
    MapFamily f;
    f.kind = MapFamilyKind::Henon;
    f.b = -std::exp(-c);
    MapCascadeOptions o;
    o.parameterStart = 0;   // the fixed point x = 1/(1 - b) is attracting there: multipliers +-sqrt(b), |b| <= 1
    o.parameterStep = 0.01;
    o.levels = std::max<std::size_t>(levels, 3);
    const auto r = mapCascade(f, o);
    CascadeRatios out;
    out.label = "henon c=" + std::to_string(c);
    for (std::size_t k = 1; k + 1 < r.flips.size(); ++k) {
        const DD d = (r.flips[k].parameter - r.flips[k - 1].parameter) / (r.flips[k + 1].parameter - r.flips[k].parameter);
        out.points.push_back({std::log2(double(r.flips[k].period)), -r.flips[k].logDet, d.toDouble()});
    }
    return out;
}

double CrossoverCurve::evaluate(double s) const {
    if (log2s.empty()) return kDissipativeDelta;
    const double x = std::log2(std::abs(s));
    if (!(x >= log2s.front())) return kAreaPreservingDelta;   // also s = 0
    if (x >= log2s.back()) return kDissipativeDelta;
    const auto it = std::upper_bound(log2s.begin(), log2s.end(), x);
    const std::size_t i = std::size_t(it - log2s.begin());
    const double t = (x - log2s[i - 1]) / (log2s[i] - log2s[i - 1]);
    return D[i - 1] + t * (D[i] - D[i - 1]);
}

CrossoverCurve crossoverCurveFromTable(const std::vector<double>& log2s, const std::vector<double>& D) {
    if (log2s.size() != D.size() || log2s.empty()) throw std::invalid_argument("crossover curve: table columns differ in length");
    CrossoverCurve curve;
    std::vector<std::size_t> order(log2s.size());
    for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return log2s[a] < log2s[b]; });
    for (const auto i : order) { curve.log2s.push_back(log2s[i]); curve.D.push_back(D[i]); curve.counts.push_back(1); }
    return curve;
}

CrossoverCurve crossoverCurve(const std::vector<CascadeRatios>& cascades, double minLevel, double maxLevel, double binWidth) {
    if (!(binWidth > 0)) throw std::invalid_argument("crossover curve: bin width must be positive");
    struct Tagged { double x, delta; std::size_t run; };
    std::vector<Tagged> pts;
    for (std::size_t r = 0; r < cascades.size(); ++r)
        for (const auto& p : cascades[r].points)
            if (p.m >= minLevel && p.m <= maxLevel && p.s > 0 && std::isfinite(p.delta)) pts.push_back({std::log2(p.s), p.delta, r});
    if (pts.empty()) throw std::invalid_argument("crossover curve: no points in the level range");
    std::sort(pts.begin(), pts.end(), [](const Tagged& a, const Tagged& b) { return a.x < b.x; });
    CrossoverCurve curve;
    for (std::size_t i = 0; i < pts.size(); ++i)
        for (std::size_t j = i + 1; j < pts.size() && pts[j].x - pts[i].x < 0.02; ++j)
            if (pts[j].run != pts[i].run) curve.spread = std::max(curve.spread, std::abs(pts[j].delta - pts[i].delta));
    std::map<long long, std::pair<double, std::pair<double, std::size_t>>> bins;   // bin -> (sum x, (sum delta, n))
    for (const auto& p : pts) {
        auto& b = bins[(long long)std::floor(p.x / binWidth)];
        b.first += p.x; b.second.first += p.delta; ++b.second.second;
    }
    for (const auto& [key, b] : bins) {
        (void)key;
        curve.log2s.push_back(b.first / double(b.second.second));
        curve.D.push_back(b.second.first / double(b.second.second));
        curve.counts.push_back(b.second.second);
    }
    const double mid = 0.5 * (kAreaPreservingDelta + kDissipativeDelta);
    for (std::size_t i = 0; i + 1 < curve.D.size(); ++i)
        if (curve.D[i] >= mid && curve.D[i + 1] < mid) {
            curve.log2sMid = curve.log2s[i] + (curve.D[i] - mid) / (curve.D[i] - curve.D[i + 1]) * (curve.log2s[i + 1] - curve.log2s[i]);
            break;
        }
    const auto k = std::size_t(std::min_element(curve.D.begin(), curve.D.end()) - curve.D.begin());
    curve.minimum = curve.D[k];
    curve.log2sAtMinimum = curve.log2s[k];
    return curve;
}

std::vector<CorrectionRow> crossoverCorrections(const CascadeRatios& run, const CrossoverCurve& curve, std::size_t henonMaxLevel) {
    std::vector<CorrectionRow> rows;
    std::map<double, CascadeRatios> henon;   // by c
    double product = 1;
    for (const auto& p : run.points) {
        CorrectionRow row;
        row.m = p.m; row.s = p.s; row.delta = p.delta;
        row.D = curve.evaluate(p.s);
        product *= row.D;
        row.e = p.delta - row.D;
        row.A = row.e * product;
        const double level = std::round(p.m);
        if (henonMaxLevel > 0 && level >= 1 && level <= double(henonMaxLevel) && p.s > 0) {
            const double c = p.s / std::exp2(level);
            auto it = henon.find(c);
            if (it == henon.end()) {
                try { it = henon.emplace(c, henonCrossoverCascade(c, std::size_t(level) + 3)).first; }
                catch (const std::exception&) { it = henon.emplace(c, CascadeRatios{}).first; }
            }
            for (const auto& q : it->second.points)
                if (std::round(q.m) == level) { row.henon = q.delta; row.residual = p.delta - q.delta; }
        }
        rows.push_back(row);
    }
    return rows;
}

CorrectionLawFit fitCorrectionLaws(const std::vector<CorrectionRow>& rows, double minLevel) {
    // e = C x with x = 1/prod D (A law) or D (1 + D)/prod D (K law): C = sum e x / sum x^2.
    CorrectionLawFit fit;
    double product = 1, sa = 0, saa = 0, sk = 0, skk = 0;
    std::vector<std::array<double, 3>> used;   // e, xA, xK
    for (const auto& q : rows) {
        product *= q.D;
        if (q.m < minLevel || !std::isfinite(q.e)) continue;
        const double xa = 1 / product, xk = q.D * (1 + q.D) / product;
        used.push_back({q.e, xa, xk});
        sa += q.e * xa; saa += xa * xa; sk += q.e * xk; skk += xk * xk;
    }
    fit.rows = used.size();
    if (used.empty() || saa == 0) return fit;
    fit.A = sa / saa; fit.K = sk / skk;
    double ra = 0, rk = 0;
    for (const auto& u : used) { ra += (u[0] - fit.A * u[1]) * (u[0] - fit.A * u[1]); rk += (u[0] - fit.K * u[2]) * (u[0] - fit.K * u[2]); }
    fit.rmsA = std::sqrt(ra / double(used.size()));
    fit.rmsK = std::sqrt(rk / double(used.size()));
    return fit;
}

EvenFit evenCrossoverFit(const std::vector<CascadeRatios>& cascades, double minLevel, double maxLevel, double sMax) {
    std::vector<std::vector<double>> even, mixed;
    std::vector<double> y;
    for (const auto& r : cascades)
        for (const auto& p : r.points)
            if (p.m >= minLevel && p.m <= maxLevel && p.s > 0 && p.s <= sMax && std::isfinite(p.delta)) {
                even.push_back({p.s * p.s, -p.s * p.s * p.s * p.s});
                mixed.push_back({p.s, p.s * p.s});
                y.push_back(kAreaPreservingDelta - p.delta);
            }
    if (y.size() < 3) throw std::invalid_argument("even crossover fit: fewer than three points with s <= s_max");
    std::vector<std::vector<double>> inverse;
    const auto ce = leastSquares(even, y, inverse), cm = leastSquares(mixed, y, inverse);
    auto rms = [&](const std::vector<std::vector<double>>& rows, const std::vector<double>& c) {
        double ss = 0;
        for (std::size_t i = 0; i < y.size(); ++i) { const double f = rows[i][0] * c[0] + rows[i][1] * c[1]; ss += (y[i] - f) * (y[i] - f); }
        return std::sqrt(ss / double(y.size()));
    };
    EvenFit fit;
    fit.points = y.size();
    fit.kappa = ce[0]; fit.kappa4 = ce[1]; fit.rms = rms(even, ce);
    fit.linear = cm[0]; fit.quadratic = cm[1]; fit.rmsLinear = rms(mixed, cm);
    return fit;
}

std::vector<double> crossoverFromFlipCurve(const std::vector<double>& sigma, const std::vector<double>& xi,
                                           const std::vector<double>& s, double deltaC) {
    if (sigma.size() != xi.size() || sigma.size() < 2) throw std::invalid_argument("flip curve: sigma and Xi must match, >= 2 samples");
    auto at = [&](double x) {
        if (x < sigma.front() || x > sigma.back()) return std::numeric_limits<double>::quiet_NaN();
        const auto it = std::upper_bound(sigma.begin(), sigma.end(), x);
        const std::size_t i = std::min<std::size_t>(std::size_t(it - sigma.begin()), sigma.size() - 1);
        const double t = (x - sigma[i - 1]) / (sigma[i] - sigma[i - 1]);
        return xi[i - 1] + t * (xi[i] - xi[i - 1]);
    };
    auto w = [&](double x) { return at(x) - at(2 * x) / deltaC; };
    std::vector<double> out;
    for (const double v : s) {
        const double den = w(v);
        out.push_back(den != 0 && std::isfinite(den) ? deltaC * w(v / 2) / den : std::numeric_limits<double>::quiet_NaN());
    }
    return out;
}

std::vector<DD> aitkenLimits(const std::vector<DD>& v) {
    std::vector<DD> out;
    for (std::size_t k = 2; k < v.size(); ++k) {
        const DD d1 = v[k] - v[k - 1], d0 = v[k - 1] - v[k - 2];
        if ((d1 - d0).hi == 0) continue;
        out.push_back(v[k] - d1 * d1 / (d1 - d0));
    }
    return out;
}

std::vector<DD> defaultScalingExponents(double l2, double l3) {
    const DD i = DD(1) / parseDoubleDouble("4.6692016091029906718532038204662"), L2(l2), L3(l3);
    return {i, i * i, i * L2, i * i * i, i * i * L2, i * L2 * L2, i * L3, i * i * i * i, i * i * i * L2, i * i * L3, i * i * L2 * L2};
}

ScalingDecomposition scalingDecomposition(const std::vector<DD>& values, const std::vector<DD>& exponents, std::size_t terms,
                                          std::size_t top, const DD* fixedLimit) {
    const std::size_t unknownCoefficients = fixedLimit ? terms : terms - 1;   // coefficients to solve for
    if (terms < 2 || top > values.size() || top < terms || unknownCoefficients > exponents.size())
        throw std::invalid_argument("scaling decomposition: needs 2 <= terms <= top <= levels and enough exponents");
    std::vector<std::vector<DD>> a(terms, std::vector<DD>(terms));
    std::vector<DD> b(terms);
    ScalingDecomposition out;
    for (std::size_t r = 0; r < terms; ++r) {
        const std::size_t k = top - terms + 1 + r;   // 1-based level
        out.levels.push_back(k);
        std::size_t col = 0;
        if (!fixedLimit) a[r][col++] = DD(1);
        for (std::size_t j = 0; j < unknownCoefficients; ++j) {
            DD power(1);
            for (std::size_t q = 0; q < k; ++q) power *= exponents[j];
            a[r][col++] = power;
        }
        b[r] = values[k - 1] - (fixedLimit ? *fixedLimit : DD(0));
    }
    const auto x = solveDD(a, b);
    out.limit = fixedLimit ? *fixedLimit : x[0];
    out.coefficients.assign(x.begin() + (fixedLimit ? 0 : 1), x.end());
    return out;
}

LogPeriodicFit logPeriodicFit(const std::vector<double>& x, const std::vector<double>& y, double period, std::size_t harmonics,
                              double xMax) {
    if (x.size() != y.size()) throw std::invalid_argument("log-periodic fit: x and y differ in length");
    if (harmonics > 0 && !(period > 0)) throw std::invalid_argument("log-periodic fit: period must be positive");
    std::vector<std::vector<double>> rows;
    std::vector<double> ly;
    constexpr double twoPi = 6.283185307179586476925286766559;
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (!(x[i] > 0 && x[i] <= xMax && y[i] > 0)) continue;
        const double l = std::log(x[i]);
        std::vector<double> row{1.0, l};
        for (std::size_t h = 1; h <= harmonics; ++h) {
            row.push_back(std::cos(twoPi * double(h) * l / period));
            row.push_back(std::sin(twoPi * double(h) * l / period));
        }
        rows.push_back(row);
        ly.push_back(std::log(y[i]));
    }
    const std::size_t unknowns = 2 + 2 * harmonics;
    if (rows.size() < unknowns + 1) throw std::invalid_argument("log-periodic fit: too few points for the harmonics");
    std::vector<std::vector<double>> inverse;
    const auto c = leastSquares(rows, ly, inverse);
    double ss = 0;
    for (std::size_t r = 0; r < rows.size(); ++r) {
        double fit = 0;
        for (std::size_t j = 0; j < unknowns; ++j) fit += rows[r][j] * c[j];
        ss += (ly[r] - fit) * (ly[r] - fit);
    }
    LogPeriodicFit out;
    out.points = rows.size();
    const double sigma = std::sqrt(ss / double(std::max<std::size_t>(1, rows.size() - unknowns)));
    out.rms = sigma;
    out.intercept = c[0];
    out.exponent = c[1];
    out.standardError = sigma * std::sqrt(std::max(0.0, inverse[1][1]));
    out.harmonics.assign(c.begin() + 2, c.end());
    return out;
}

}  // namespace dynsyslab::core
