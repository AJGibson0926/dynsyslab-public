// Long-time statistics of a period map (PeriodMapStatistics.hpp): Benettin et al. 1980 (Lyapunov exponent by a renormalized
// tangent vector), Flyvbjerg & Petersen 1989 (block errors), Kaplan & Yorke 1979, Grebogi, Ott, Romeiras & Yorke 1987 (slips and
// the resonance near -1). Ports c11_scan.py, merge_refine.py (numerics-2026-12-19) and orbits/slips.py, spectral/
// merge_correlation.py (koopman-renormalization) onto the pipeline's Taylor period map.
#include <dynsyslab/core/PeriodMapStatistics.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <cstdint>
#include <unordered_map>

namespace dynsyslab::core {
namespace {
constexpr double kPi = 3.141592653589793238462643383279502884;

// Nearest neighbours of planar projections (components 0 and 1; the distance uses every component) by a uniform grid.
class Grid {
public:
    Grid(const std::vector<double>& pts, std::size_t dim, std::vector<std::size_t> members)
        : p_(pts), d_(dim), m_(std::move(members)) {
        lo0_ = lo1_ = std::numeric_limits<double>::max();
        double hi0 = -lo0_, hi1 = -lo1_;
        for (const auto i : m_) {
            lo0_ = std::min(lo0_, c0(i)); hi0 = std::max(hi0, c0(i));
            lo1_ = std::min(lo1_, c1(i)); hi1 = std::max(hi1, c1(i));
        }
        const double span = std::max({hi0 - lo0_, hi1 - lo1_, 1e-300});
        cell_ = span / std::max(1.0, std::sqrt(double(m_.size())));
        nx_ = cellOf(hi0, lo0_) + 1;
        ny_ = cellOf(hi1, lo1_) + 1;
        for (std::size_t q = 0; q < m_.size(); ++q) cells_[key(cellOf(c0(m_[q]), lo0_), cellOf(c1(m_[q]), lo1_))].push_back(m_[q]);
    }
    // Distance from point `i` of the record to the nearest member other than itself. Rings of cells are scanned outward,
    // clipped to the occupied cells, from the first ring that meets them, so a far query costs a few rings.
    double nearest(std::size_t i) const {
        const long x = cellOf(c0(i), lo0_), y = cellOf(c1(i), lo1_);
        double best = std::numeric_limits<double>::infinity();
        const auto visit = [&](long cx, long cy) {
            const auto found = cells_.find(key(cx, cy));
            if (found == cells_.end()) return;
            for (const auto j : found->second) if (j != i) best = std::min(best, dist(i, j));
        };
        const long outX = x < 0 ? -x : x >= nx_ ? x - nx_ + 1 : 0, outY = y < 0 ? -y : y >= ny_ ? y - ny_ + 1 : 0;
        const long limit = std::max(outX, outY) + nx_ + ny_ + 2;
        for (long r = std::max(outX, outY); r <= limit; ++r) {
            const long x0 = std::max(0L, x - r), x1 = std::min(nx_ - 1, x + r), y0 = std::max(0L, y - r), y1 = std::min(ny_ - 1, y + r);
            if (y - r >= 0) for (long cx = x0; cx <= x1; ++cx) visit(cx, y - r);
            if (r > 0 && y + r < ny_) for (long cx = x0; cx <= x1; ++cx) visit(cx, y + r);
            if (x - r >= 0) for (long cy = std::max(y0, y - r + 1); cy <= std::min(y1, y + r - 1); ++cy) visit(x - r, cy);
            if (r > 0 && x + r < nx_) for (long cy = std::max(y0, y - r + 1); cy <= std::min(y1, y + r - 1); ++cy) visit(x + r, cy);
            if (best <= double(r) * cell_) return best;
        }
        return best;
    }
private:
    double c0(std::size_t i) const { return p_[i * d_]; }
    double c1(std::size_t i) const { return d_ > 1 ? p_[i * d_ + 1] : 0.0; }
    long cellOf(double v, double lo) const { return long(std::floor((v - lo) / cell_)); }
    static long long key(long x, long y) { return (static_cast<long long>(x) << 32) ^ static_cast<long long>(std::uint32_t(y)); }
    double dist(std::size_t i, std::size_t j) const {
        double s = 0;
        for (std::size_t c = 0; c < d_; ++c) { const double e = p_[i * d_ + c] - p_[j * d_ + c]; s += e * e; }
        return std::sqrt(s);
    }
    const std::vector<double>& p_;
    std::size_t d_;
    std::vector<std::size_t> m_;
    double lo0_, lo1_, cell_{};
    long nx_{1}, ny_{1};
    std::unordered_map<long long, std::vector<std::size_t>> cells_;
};

double quantile(std::vector<double> v, double q) {
    if (v.empty()) return 0;
    const auto at = std::size_t(std::min(double(v.size() - 1), std::floor(q * double(v.size()))));
    std::nth_element(v.begin(), v.begin() + std::ptrdiff_t(at), v.end());
    return v[at];
}
}  // namespace

PeriodMapLyapunov periodMapLyapunov(const TaylorPeriodMap& map, std::vector<double> x, const PeriodMapLyapunovOptions& o) {
    const std::size_t n = map.dimension();
    if (x.size() != n) throw std::invalid_argument("period map lyapunov: state dimension");
    if (o.blocks < 2 || o.blockLength < 1) throw std::invalid_argument("period map lyapunov: need at least two blocks");
    const std::size_t total = o.blocks * o.blockLength;
    if (o.strobeSamples > total) throw std::invalid_argument("period map lyapunov: more strobe samples than periods");
    std::vector<double> v(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) v[i] = i == 0 ? 1.0 : 0.3 / double(i);
    const auto renormalize = [&] {
        double s = 0;
        for (const double e : v) s += e * e;
        s = std::sqrt(s);
        if (!(s > 0) || !std::isfinite(s)) throw std::runtime_error("period map lyapunov: tangent vector lost");
        for (auto& e : v) e /= s;
        return std::log(s);
    };
    renormalize();
    for (std::size_t i = 0; i < o.transient; ++i) { map.advance(x.data(), 1, v.data(), 1); renormalize(); }
    PeriodMapLyapunov out;
    out.periods = total;
    out.strobe.reserve(o.strobeSamples * n);
    double logDet = 0;
    std::size_t index = 0;
    for (std::size_t b = 0; b < o.blocks; ++b) {
        double acc = 0;
        for (std::size_t i = 0; i < o.blockLength; ++i, ++index) {
            map.advance(x.data(), 1, v.data(), 1, &logDet);
            acc += renormalize();
            if (index + o.strobeSamples >= total) out.strobe.insert(out.strobe.end(), x.begin(), x.end());
        }
        out.blockMeans.push_back(acc / double(o.blockLength));
    }
    const double mean = std::accumulate(out.blockMeans.begin(), out.blockMeans.end(), 0.0) / double(o.blocks);
    double var = 0;
    for (const double m : out.blockMeans) var += (m - mean) * (m - mean);
    out.exponent = mean;
    out.standardError = std::sqrt(var / double(o.blocks - 1) / double(o.blocks));
    out.logDeterminant = logDet / double(total);
    out.finalState = x;
    return out;
}

std::vector<double> periodMapOrbit(const TaylorPeriodMap& map, std::vector<double> x, std::size_t transient, std::size_t count) {
    if (x.size() != map.dimension()) throw std::invalid_argument("period map orbit: state dimension");
    map.advance(x.data(), transient);
    std::vector<double> out;
    out.reserve(count * x.size());
    for (std::size_t i = 0; i < count; ++i) { map.advance(x.data(), 1); out.insert(out.end(), x.begin(), x.end()); }
    return out;
}

namespace {
BandLevel testLevel(const std::vector<double>& pts, std::size_t dim, std::size_t k, std::size_t perClass, const BandCountOptions& o) {
    BandLevel level{k, perClass, std::numeric_limits<double>::infinity(), false};
    const std::size_t m = std::size_t(1) << k, count = perClass * m;
    for (std::size_t j = 0; j < m / 2; ++j) {
        std::vector<std::size_t> a, b;
        for (std::size_t i = j; i < count; i += m) a.push_back(i);
        for (std::size_t i = j + m / 2; i < count; i += m) b.push_back(i);
        const Grid ga(pts, dim, a), gb(pts, dim, b);
        double gap = std::numeric_limits<double>::infinity();
        std::vector<double> own;
        own.reserve(a.size() + b.size());
        for (const auto i : b) gap = std::min(gap, ga.nearest(i));
        for (const auto i : a) own.push_back(ga.nearest(i));
        for (const auto i : b) own.push_back(gb.nearest(i));
        const double spacing = quantile(std::move(own), o.quantile);
        level.ratio = std::min(level.ratio, spacing > 0 ? gap / spacing : std::numeric_limits<double>::infinity());
    }
    level.separated = level.ratio > o.margin;
    return level;
}

std::vector<double> unwrapped(std::vector<double> pts, std::size_t dim, const std::vector<std::size_t>& angles) {
    if (pts.empty()) return pts;
    for (const auto a : angles) {
        if (a >= dim) throw std::invalid_argument("band count: angle component out of range");
        const double ref = pts[a];
        for (std::size_t i = 0; i < pts.size() / dim; ++i) {
            const double d = pts[i * dim + a] - ref;
            pts[i * dim + a] = ref + d - 2 * kPi * std::round(d / (2 * kPi));
        }
    }
    return pts;
}
}  // namespace

BandCount stroboscopicBandCount(const std::vector<double>& points, std::size_t dim, const std::vector<std::size_t>& angles,
                                const BandCountOptions& o) {
    if (!dim || points.size() % dim) throw std::invalid_argument("band count: record size");
    const auto pts = unwrapped(points, dim, angles);
    const std::size_t count = pts.size() / dim;
    BandCount out;
    for (std::size_t k = 1; k <= o.maxLevel; ++k) {
        const std::size_t per = std::min(o.perClass, count >> k);
        if (per < 16) break;
        out.levels.push_back(testLevel(pts, dim, k, per, o));
        if (!out.levels.back().separated) break;
        out.bands = std::size_t(1) << k;
    }
    return out;
}

BandCount periodMapBandCount(const TaylorPeriodMap& map, std::vector<double> x, std::size_t transient, const BandCountOptions& o) {
    const std::size_t dim = map.dimension();
    if (o.perClass < 16) throw std::invalid_argument("band count: at least 16 points per class");
    map.advance(x.data(), transient);
    std::vector<double> record;
    BandCount out;
    for (std::size_t k = 1; k <= o.maxLevel; ++k) {
        const std::size_t need = o.perClass << k;
        record.reserve(need * dim);
        while (record.size() < need * dim) { map.advance(x.data(), 1); record.insert(record.end(), x.begin(), x.end()); }
        out.levels.push_back(testLevel(unwrapped(record, dim, map.settings().angles), dim, k, o.perClass, o));
        if (!out.levels.back().separated) break;
        out.bands = std::size_t(1) << k;
    }
    return out;
}

std::pair<double, double> bandMergeBracket(const std::function<bool(double)>& separated, double inside, double outside,
                                           std::size_t steps) {
    for (std::size_t i = 0; i < steps; ++i) {
        const double mid = 0.5 * (inside + outside);
        if (separated(mid)) inside = mid; else outside = mid;
    }
    return {inside, outside};
}

PhaseSlips phaseSlips(const std::vector<int>& labels, std::size_t persist) {
    PhaseSlips out;
    out.returns = labels.size();
    if (labels.empty()) return out;
    if (persist == 0) persist = 1;
    int current = labels[0] ^ 0, run = 0;
    std::size_t ones = 0;
    for (std::size_t i = 0; i < labels.size(); ++i) {
        ones += labels[i] ? 1 : 0;
        const int phase = (labels[i] ? 1 : 0) ^ int(i & 1);
        if (phase != current) {
            if (std::size_t(++run) >= persist) {
                ++out.slips; current = phase; run = 0;
                if (!out.firstSlip) out.firstSlip = i;
            }
        } else {
            run = 0;
        }
    }
    out.rate = double(out.slips) / double(out.returns);
    out.balance = double(ones) / double(out.returns);
    return out;
}

BandThreshold calibrateBandThreshold(const std::vector<double>& pts, std::size_t dim) {
    if (!dim || pts.size() < 4 * dim) throw std::invalid_argument("band threshold: record too short");
    BandThreshold best{0, 0, -std::numeric_limits<double>::infinity()};
    for (std::size_t c = 0; c < dim; ++c) {
        double emin = 1e300, emax = -1e300, omin = 1e300, omax = -1e300;
        for (std::size_t i = 0; i < pts.size() / dim; ++i) {
            const double v = pts[i * dim + c];
            if (i & 1) { omin = std::min(omin, v); omax = std::max(omax, v); } else { emin = std::min(emin, v); emax = std::max(emax, v); }
        }
        const double gap = std::max(emin - omax, omin - emax);
        if (gap > best.gap) best = {c, emin > omax ? 0.5 * (omax + emin) : 0.5 * (emax + omin), gap};
    }
    return best;
}

AlternatingDecay alternatingCorrelationDecay(const std::vector<double>& values, std::size_t maxLag, std::size_t firstLag,
                                             double floor) {
    const std::size_t n = values.size();
    if (n < 2 * maxLag || maxLag < firstLag + 4) throw std::invalid_argument("alternating correlation: record too short for the lags");
    const double mean = std::accumulate(values.begin(), values.end(), 0.0) / double(n);
    std::vector<double> x(n);
    for (std::size_t i = 0; i < n; ++i) x[i] = values[i] - mean;
    double c0 = 0;
    for (const double v : x) c0 += v * v;
    AlternatingDecay out;
    out.correlation.resize(maxLag + 1);
    for (std::size_t lag = 0; lag <= maxLag; ++lag) {
        double s = 0;
        for (std::size_t i = 0; i + lag < n; ++i) s += x[i] * x[i + lag];
        out.correlation[lag] = (lag & 1 ? -1.0 : 1.0) * s / c0;
    }
    std::size_t last = maxLag;
    for (std::size_t lag = firstLag; lag <= maxLag; ++lag) if (out.correlation[lag] < floor) { last = lag; break; }
    last = std::max(last, firstLag + 4);
    double sx = 0, sy = 0, sxx = 0, sxy = 0, m = 0;
    for (std::size_t lag = firstLag; lag < last; ++lag) {
        const double y = std::log(std::max(out.correlation[lag], 1e-12));
        sx += double(lag); sy += y; sxx += double(lag) * double(lag); sxy += double(lag) * y; m += 1;
    }
    out.modulus = std::exp((m * sxy - sx * sy) / (m * sxx - sx * sx));
    out.first = firstLag;
    out.last = last;
    return out;
}

}  // namespace dynsyslab::core
