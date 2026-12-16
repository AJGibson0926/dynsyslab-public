// Ulam's method for the transfer (Perron-Frobenius) operator of a one-dimensional map: the invariant density and the
// leading spectrum (core/IntervalErgodicTheory.hpp; Ulam 1960; Li 1976; Dellnitz, Froyland & Sertl 2000).
#include <dynsyslab/core/IntervalErgodicTheory.hpp>

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
std::size_t binOf(const UlamOperator& u, double x) {
    const double w = (u.upper - u.lower) / double(u.bins);
    const auto i = static_cast<long long>(std::floor((x - u.lower) / w));
    return static_cast<std::size_t>(std::clamp<long long>(i, 0, static_cast<long long>(u.bins) - 1));
}
}  // namespace

UlamOperator ulamOperator(const IntervalMap& map, std::size_t bins, std::size_t samplesPerBin) {
    if (bins < 2 || samplesPerBin < 1) throw std::invalid_argument("Ulam's method needs at least two bins and one sample per bin");
    UlamOperator u;
    u.lower = map.lower(); u.upper = map.upper(); u.bins = bins;
    u.rows.push_back(0);
    u.meanLogDerivative.assign(bins, 0.0);
    const double width = (u.upper - u.lower) / double(bins);
    std::uint64_t jitter = 7;
    for (std::size_t i = 0; i < bins; ++i) {
        std::map<std::size_t, double> row;
        double logSum = 0;
        // A bin stretched by |f'| over many bins (the Gauss map near 0) gets proportionally more samples, up to 64 times.
        double stretch = 1;
        for (const double t : {1e-3, 0.5, 1 - 1e-3})
            stretch = std::max(stretch, std::abs(map.derivative(u.lower + (double(i) + t) * width)));
        const std::size_t samples = samplesPerBin * static_cast<std::size_t>(std::min(64.0, std::ceil(std::isfinite(stretch) ? stretch : 64.0)));
        for (std::size_t k = 0; k < samples; ++k) {
            const auto p = map.point(u.lower + (double(i) + (double(k) + 0.5) / double(samples)) * width);
            logSum += map.logDerivative(p);
            row[binOf(u, map.step(p, jitter).x)] += 1.0 / double(samples);
        }
        u.meanLogDerivative[i] = logSum / double(samples);
        for (const auto& [column, weight] : row) { u.columns.push_back(column); u.weights.push_back(weight); }
        u.rows.push_back(u.columns.size());
    }
    return u;
}

InvariantDensity ulamDensity(const UlamOperator& u, double tolerance, std::size_t maxIterations) {
    std::vector<double> v(u.bins, 1.0 / double(u.bins)), next(u.bins);
    InvariantDensity result;
    for (result.iterations = 0; result.iterations < maxIterations; ++result.iterations) {
        std::fill(next.begin(), next.end(), 0.0);
        for (std::size_t i = 0; i < u.bins; ++i)
            for (std::size_t k = u.rows[i]; k < u.rows[i + 1]; ++k) next[u.columns[k]] += v[i] * u.weights[k];
        double change = 0, total = 0;
        for (std::size_t j = 0; j < u.bins; ++j) { next[j] = 0.5 * (v[j] + next[j]); total += next[j]; }
        for (std::size_t j = 0; j < u.bins; ++j) { next[j] /= total; change += std::abs(next[j] - v[j]); }
        v.swap(next);
        result.residual = change;
        if (change < tolerance) break;
    }
    const double width = (u.upper - u.lower) / double(u.bins);
    for (std::size_t j = 0; j < u.bins; ++j) {
        result.centres.push_back(u.lower + (double(j) + 0.5) * width);
        result.density.push_back(v[j] / width);
    }
    return result;
}

std::vector<std::complex<double>> ulamSpectrum(const UlamOperator& u, std::size_t count) {
    if (u.bins > 1500) throw std::invalid_argument("the Ulam spectrum is computed densely: use at most 1500 bins");
    Eigen::MatrixXd matrix = Eigen::MatrixXd::Zero(static_cast<Eigen::Index>(u.bins), static_cast<Eigen::Index>(u.bins));
    for (std::size_t i = 0; i < u.bins; ++i)
        for (std::size_t k = u.rows[i]; k < u.rows[i + 1]; ++k)
            matrix(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(u.columns[k])) = u.weights[k];
    Eigen::EigenSolver<Eigen::MatrixXd> solver(matrix, false);
    std::vector<std::complex<double>> values(solver.eigenvalues().data(), solver.eigenvalues().data() + solver.eigenvalues().size());
    std::sort(values.begin(), values.end(), [](const auto& a, const auto& b) { return std::abs(a) > std::abs(b); });
    if (values.size() > count) values.resize(count);
    return values;
}

double densityLyapunov(const UlamOperator& u, const InvariantDensity& density) {
    const double width = (u.upper - u.lower) / double(u.bins);
    double sum = 0;
    for (std::size_t j = 0; j < u.bins; ++j) sum += density.density[j] * width * u.meanLogDerivative[j];
    return sum;
}

double densityL1Error(const UlamOperator& u, const std::vector<double>& density, const std::function<double(double)>& exact) {
    const double width = (u.upper - u.lower) / double(u.bins);
    double error = 0;
    for (std::size_t j = 0; j < u.bins; ++j) {
        double mean = 0;   // the exact density's bin average, by the midpoint rule on 16 points (integrable end spikes stay finite)
        for (int k = 0; k < 16; ++k) mean += exact(u.lower + (double(j) + (k + 0.5) / 16.0) * width) / 16.0;
        error += std::abs(density[j] - mean) * width;
    }
    return error;
}

std::vector<double> orbitHistogram(const UlamOperator& u, const std::vector<double>& orbit) {
    std::vector<double> histogram(u.bins, 0.0);
    if (orbit.empty()) return histogram;
    for (const double x : orbit) histogram[binOf(u, x)] += 1.0;
    const double width = (u.upper - u.lower) / double(u.bins);
    for (auto& h : histogram) h /= double(orbit.size()) * width;
    return histogram;
}

}  // namespace dynsyslab::core
