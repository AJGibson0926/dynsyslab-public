// Statistics of orbits (core/IntervalErgodicTheory.hpp): Birkhoff averages, Lyapunov exponents, decay of correlations,
// return times and Kac's lemma, recurrence plots and rotation numbers.
#include <dynsyslab/core/IntervalErgodicTheory.hpp>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
// Least-squares slope of y against x.
std::optional<double> slope(const std::vector<double>& x, const std::vector<double>& y) {
    if (x.size() < 3) return std::nullopt;
    const double n = double(x.size());
    const double mx = std::accumulate(x.begin(), x.end(), 0.0) / n, my = std::accumulate(y.begin(), y.end(), 0.0) / n;
    double sxy = 0, sxx = 0;
    for (std::size_t i = 0; i < x.size(); ++i) { sxy += (x[i] - mx) * (y[i] - my); sxx += (x[i] - mx) * (x[i] - mx); }
    if (sxx <= 0) return std::nullopt;
    return sxy / sxx;
}
}  // namespace

BirkhoffAverage birkhoffAverage(const std::vector<double>& values, double tolerance, double scale) {
    BirkhoffAverage result;
    result.count = values.size();
    if (values.empty()) return result;
    const double n = double(values.size());
    double sum = 0;
    std::size_t next = 1;
    for (std::size_t i = 0; i < values.size(); ++i) {
        sum += values[i];
        if (i + 1 == next || i + 1 == values.size()) {
            result.checkpoints.push_back(i + 1);
            result.running.push_back(sum / double(i + 1));
            next = std::max(next + 1, static_cast<std::size_t>(std::ceil(double(next) * 1.15)));
        }
    }
    result.mean = sum / n;
    double variance = 0;
    for (const double v : values) variance += (v - result.mean) * (v - result.mean);
    const double deviation = std::sqrt(variance / n);
    if (!(scale > 0)) scale = deviation > 0 ? deviation : 1.0;
    // Batch means: 32 batches absorb the correlations of the orbit.
    const std::size_t batches = std::min<std::size_t>(32, values.size() / 4);
    if (batches >= 4) {
        const std::size_t length = values.size() / batches;
        double s1 = 0, s2 = 0;
        for (std::size_t b = 0; b < batches; ++b) {
            const double m = std::accumulate(values.begin() + b * length, values.begin() + (b + 1) * length, 0.0) / double(length);
            s1 += m; s2 += m * m;
        }
        const double mean = s1 / double(batches);
        result.standardError = std::sqrt(std::max(0.0, s2 / double(batches) - mean * mean) / double(batches - 1));
        const std::size_t half = values.size() / 2;
        const double first = std::accumulate(values.begin(), values.begin() + half, 0.0) / double(half);
        const double second = std::accumulate(values.begin() + half, values.end(), 0.0) / double(values.size() - half);
        result.halfDifference = std::abs(first - second);
        result.converged = result.standardError <= tolerance * scale && result.halfDifference <= 4 * tolerance * scale;
    }
    return result;
}

BirkhoffAverage lyapunovExponent(const IntervalMap& map, const std::vector<MapPoint>& orbit, double tolerance) {
    std::vector<double> logs;
    logs.reserve(orbit.size());
    for (const auto& p : orbit) logs.push_back(map.logDerivative(p));
    return birkhoffAverage(logs, tolerance, 1.0);
}

Correlations correlationDecay(const std::vector<double>& values, std::size_t maxLag) {
    Correlations result;
    const std::size_t n = values.size();
    if (n < 8) return result;
    maxLag = std::min(maxLag, n / 4);
    const double mean = std::accumulate(values.begin(), values.end(), 0.0) / double(n);
    std::vector<double> centred(n);
    for (std::size_t i = 0; i < n; ++i) centred[i] = values[i] - mean;
    double c0 = 0;
    for (const double v : centred) c0 += v * v;
    c0 /= double(n);
    result.noise = 3 / std::sqrt(double(n));
    std::vector<double> fitLag, fitLog, fitLogLag;
    bool resolved = true;
    for (std::size_t k = 0; k <= maxLag; ++k) {
        double c = 0;
        for (std::size_t i = 0; i + k < n; ++i) c += centred[i] * centred[i + k];
        const double rho = c0 > 0 ? c / double(n - k) / c0 : 0.0;
        result.lags.push_back(double(k));
        result.values.push_back(rho);
        if (k == 0) continue;
        resolved = resolved && std::abs(rho) > result.noise;
        if (resolved) { fitLag.push_back(double(k)); fitLog.push_back(std::log(std::abs(rho))); fitLogLag.push_back(std::log(double(k))); }
    }
    result.fitted = fitLag.size();
    if (const auto s = slope(fitLag, fitLog)) result.exponentialRate = -*s;
    if (const auto s = slope(fitLogLag, fitLog)) result.powerExponent = -*s;
    return result;
}

ReturnTimes returnTimes(const std::vector<double>& orbit, double lower, double upper, std::optional<double> measure,
                        std::size_t histogramBins) {
    ReturnTimes result;
    result.setLower = lower; result.setUpper = upper; result.measure = measure;
    std::vector<double> gaps;
    long last = -1;
    std::size_t visits = 0;
    for (std::size_t i = 0; i < orbit.size(); ++i) {
        if (orbit[i] < lower || orbit[i] >= upper) continue;
        ++visits;
        if (last >= 0) gaps.push_back(double(long(i) - last));
        last = static_cast<long>(i);
    }
    result.visitFraction = orbit.empty() ? 0.0 : double(visits) / double(orbit.size());
    result.returns = gaps.size();
    if (gaps.empty()) return result;
    result.meanReturn = std::accumulate(gaps.begin(), gaps.end(), 0.0) / double(gaps.size());
    const double mu = measure && *measure > 0 ? *measure : result.visitFraction;
    std::vector<double> s;
    for (const double g : gaps) s.push_back(g * mu);
    std::sort(s.begin(), s.end());
    const double top = 5.0, width = top / double(histogramBins);
    result.histogram.assign(histogramBins, 0.0);
    for (std::size_t b = 0; b <= histogramBins; ++b) result.histogramEdges.push_back(double(b) * width);
    for (const double v : s) if (v < top) result.histogram[static_cast<std::size_t>(v / width)] += 1.0 / (double(s.size()) * width);
    double distance = 0;
    for (std::size_t i = 0; i < s.size(); ++i) {
        const double model = 1 - std::exp(-s[i]);
        distance = std::max({distance, std::abs(double(i + 1) / double(s.size()) - model), std::abs(double(i) / double(s.size()) - model)});
    }
    result.exponentialDistance = distance;
    return result;
}

RecurrencePlot recurrencePlot(const std::vector<double>& orbit, std::size_t size, double epsilon, std::size_t minLine,
                              std::size_t cells) {
    RecurrencePlot result;
    size = std::min(size, orbit.size());
    result.size = size; result.epsilon = epsilon;
    if (size < 2) return result;
    cells = std::max<std::size_t>(1, std::min(cells, size));
    result.cells = cells;
    result.image.assign(cells * cells, 0.0);
    std::vector<double> cellPairs(cells * cells, 0.0);
    std::size_t recurrent = 0;
    for (std::size_t i = 0; i < size; ++i)
        for (std::size_t j = 0; j < size; ++j) {
            const std::size_t ci = i * cells / size, cj = j * cells / size;
            cellPairs[ci * cells + cj] += 1;
            if (std::abs(orbit[i] - orbit[j]) < epsilon) { result.image[ci * cells + cj] += 1; if (i != j) ++recurrent; }
        }
    for (std::size_t k = 0; k < result.image.size(); ++k) if (cellPairs[k] > 0) result.image[k] /= cellPairs[k];
    result.recurrenceRate = double(recurrent) / (double(size) * double(size - 1));
    // Diagonal lines of the upper triangle (the plot is symmetric; the main diagonal is excluded).
    std::vector<std::size_t> lengths;
    for (std::size_t offset = 1; offset < size; ++offset) {
        std::size_t run = 0;
        for (std::size_t i = 0; i + offset <= size; ++i) {
            const bool hit = i + offset < size && std::abs(orbit[i] - orbit[i + offset]) < epsilon;
            if (hit) ++run;
            else { if (run > 0) lengths.push_back(run); run = 0; }
        }
    }
    double inLines = 0, total = 0, lines = 0, longest = 0;
    std::vector<double> histogram;
    for (const auto l : lengths) {
        total += double(l);
        if (l < minLine) continue;
        inLines += double(l); lines += 1; longest = std::max(longest, double(l));
        if (histogram.size() <= l) histogram.resize(l + 1, 0.0);
        histogram[l] += 1;
    }
    result.determinism = total > 0 ? inLines / total : 0.0;
    result.meanDiagonal = lines > 0 ? inLines / lines : 0.0;
    result.longestDiagonal = longest;
    for (const double h : histogram) if (h > 0) { const double p = h / lines; result.diagonalEntropy -= p * std::log(p); }
    return result;
}

double rotationNumber(const IntervalMap& map, double x0, std::size_t transient, std::size_t count) {
    if (!map.circle()) throw std::invalid_argument(map.identifier() + " is not a circle map");
    double x = x0 - std::floor(x0), turns = 0;
    for (std::size_t n = 0; n < transient + count; ++n) {
        if (n == transient) turns = -x;   // measure from here: F^count(x) - x
        const double y = map.lift(x);
        const double whole = std::floor(y);
        if (n >= transient) turns += whole;
        x = y - whole;
    }
    return count ? (turns + x) / double(count) : 0.0;
}

}  // namespace dynsyslab::core
