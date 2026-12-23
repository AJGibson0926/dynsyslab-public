// Ergodic averages, Sobolev distance, components and sweep quotient coordinates (ErgodicPartition.hpp).
#include <dynsyslab/core/ErgodicPartition.hpp>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
constexpr double kPi = 3.141592653589793238462643383279502884;

std::size_t rootOf(std::vector<std::size_t>& parent, std::size_t i) {
    while (parent[i] != i) i = parent[i] = parent[parent[i]];
    return i;
}

// The two leading principal axes of rows (n x m, row-major, already centred) by power iteration with deflation.
// Each axis is signed so that its largest entry is positive (a deterministic hue across runs).
std::vector<std::vector<double>> principalAxes(const std::vector<double>& rows, std::size_t n, std::size_t m,
                                               std::size_t count) {
    // rows' rows, once: the iteration then costs m x m whatever the number of rows (a large diagram has 300,000).
    std::vector<double> gram(m * m, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        const double* row = &rows[i * m];
        for (std::size_t j = 0; j < m; ++j) {
            const double x = row[j];
            double* out = &gram[j * m];
            for (std::size_t l = j; l < m; ++l) out[l] += x * row[l];
        }
    }
    for (std::size_t j = 0; j < m; ++j) for (std::size_t l = 0; l < j; ++l) gram[j * m + l] = gram[l * m + j];
    std::vector<std::vector<double>> axes;
    for (std::size_t a = 0; a < count && a < m; ++a) {
        std::vector<double> v(m), w(m);
        for (std::size_t j = 0; j < m; ++j) v[j] = 1.0 / std::sqrt(double(m)) * (1.0 + 0.01 * double(j % 7));
        for (int iteration = 0; iteration < 300; ++iteration) {
            for (const auto& previous : axes) {   // deflate: stay orthogonal to earlier axes
                const double dot = std::inner_product(v.begin(), v.end(), previous.begin(), 0.0);
                for (std::size_t j = 0; j < m; ++j) v[j] -= dot * previous[j];
            }
            for (std::size_t j = 0; j < m; ++j) w[j] = std::inner_product(v.begin(), v.end(), gram.begin() + std::ptrdiff_t(j * m), 0.0);
            for (const auto& previous : axes) {
                const double dot = std::inner_product(w.begin(), w.end(), previous.begin(), 0.0);
                for (std::size_t j = 0; j < m; ++j) w[j] -= dot * previous[j];
            }
            const double norm = std::sqrt(std::inner_product(w.begin(), w.end(), w.begin(), 0.0));
            if (!(norm > 1e-300)) break;
            double change = 0;
            for (std::size_t j = 0; j < m; ++j) { change += std::abs(w[j] / norm - v[j]); v[j] = w[j] / norm; }
            if (change < 1e-12) break;
        }
        const auto largest = std::max_element(v.begin(), v.end(), [](double x, double y) { return std::abs(x) < std::abs(y); });
        if (*largest < 0) for (auto& x : v) x = -x;
        axes.push_back(v);
    }
    return axes;
}

// Rank of each value in [0, 1] (ties share the mean rank); 0.5 for a single value.
std::vector<double> ranks(const std::vector<double>& values) {
    const std::size_t n = values.size();
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), std::size_t{});
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return values[a] < values[b]; });
    std::vector<double> result(n, 0.5);
    if (n < 2) return result;
    for (std::size_t i = 0; i < n;) {
        std::size_t j = i;
        while (j + 1 < n && values[order[j + 1]] - values[order[i]] <= 1e-12) ++j;
        const double rank = 0.5 * double(i + j) / double(n - 1);
        for (std::size_t k = i; k <= j; ++k) result[order[k]] = rank;
        i = j + 1;
    }
    return result;
}
}  // namespace

std::size_t defaultErgodicMaxWave(std::size_t dimension) {
    if (dimension == 0) throw std::invalid_argument("ergodic dictionary: dimension must be positive");
    std::size_t best = 1;
    for (std::size_t k = 1; k <= 8; ++k) {
        double count = 1;
        for (std::size_t j = 0; j < dimension; ++j) count *= double(2 * k + 1);
        if ((count - 1) / 2 <= 64) best = k;
    }
    return best;
}

ErgodicDictionary ergodicDictionary(std::size_t dimension, std::size_t maxWave) {
    ErgodicDictionary d;
    d.dimension = dimension;
    d.maxWave = maxWave ? maxWave : defaultErgodicMaxWave(dimension);
    double lattice = 1;
    for (std::size_t j = 0; j < dimension; ++j) lattice *= double(2 * d.maxWave + 1);
    if (lattice > 2e6) throw std::invalid_argument("ergodic dictionary: too many wave vectors; lower max_wave");
    const double s = 0.5 * double(dimension + 1);
    std::vector<int> k(dimension, -int(d.maxWave));
    for (std::size_t index = 0; index < std::size_t(lattice); ++index) {
        // Half lattice: the first non-zero entry is positive.
        const auto first = std::find_if(k.begin(), k.end(), [](int v) { return v != 0; });
        if (first != k.end() && *first > 0) {
            double squared = 0;
            for (const int v : k) squared += double(v) * double(v);
            d.waves.push_back(k);
            d.weights.push_back(std::pow(1.0 + 4.0 * kPi * kPi * squared, -s));
        }
        for (std::size_t j = 0; j < dimension; ++j) {   // odometer
            if (++k[j] <= int(d.maxWave)) break;
            k[j] = -int(d.maxWave);
        }
    }
    d.weightSum = std::accumulate(d.weights.begin(), d.weights.end(), 0.0);
    return d;
}

ErgodicAverages ergodicAverages(const double* states, std::size_t count, const ErgodicBox& box,
                                const ErgodicDictionary& dictionary) {
    const std::size_t dim = dictionary.dimension, K = dictionary.maxWave, waves = dictionary.waves.size();
    if (box.lower.size() != dim || box.upper.size() != dim) throw std::invalid_argument("ergodic averages: box dimension");
    for (std::size_t j = 0; j < dim; ++j)
        if (!(box.upper[j] > box.lower[j])) throw std::invalid_argument("ergodic averages: box upper must exceed lower");
    ErgodicAverages result;
    result.samples = count;
    if (count == 0) return result;
    std::vector<std::complex<double>> first(waves), second(waves), powers(dim * (2 * K + 1));
    const std::size_t half = count / 2;
    for (std::size_t n = 0; n < count; ++n) {
        const double* x = states + n * dim;
        for (std::size_t j = 0; j < dim; ++j) {
            const double u = (x[j] - box.lower[j]) / (box.upper[j] - box.lower[j]);
            const std::complex<double> e = std::polar(1.0, 2 * kPi * u);
            auto* p = &powers[j * (2 * K + 1) + K];
            p[0] = 1;
            for (std::size_t m = 1; m <= K; ++m) { p[m] = p[m - 1] * e; p[-long(m)] = std::conj(p[m]); }
        }
        auto& sums = n < half ? first : second;
        for (std::size_t w = 0; w < waves; ++w) {
            std::complex<double> value = 1;
            const auto& k = dictionary.waves[w];
            for (std::size_t j = 0; j < dim; ++j) if (k[j]) value *= powers[j * (2 * K + 1) + std::size_t(long(K) + k[j])];
            sums[w] += value;
        }
    }
    result.coefficients.resize(waves);
    double difference = 0;
    for (std::size_t w = 0; w < waves; ++w) {
        result.coefficients[w] = (first[w] + second[w]) / double(count);
        if (half && count > half) difference += dictionary.weights[w] * std::norm(first[w] / double(half) - second[w] / double(count - half));
    }
    result.error = half ? 0.5 * std::sqrt(difference / dictionary.weightSum) : 2.0;
    return result;
}

double ergodicDistance(const ErgodicAverages& a, const ErgodicAverages& b, const ErgodicDictionary& dictionary) {
    const std::size_t waves = dictionary.waves.size();
    if (a.coefficients.size() != waves || b.coefficients.size() != waves)
        throw std::invalid_argument("ergodic distance: averages of another dictionary");
    double sum = 0;
    for (std::size_t w = 0; w < waves; ++w) sum += dictionary.weights[w] * std::norm(a.coefficients[w] - b.coefficients[w]);
    return std::sqrt(sum / dictionary.weightSum);
}

std::vector<double> ergodicCoordinates(const ErgodicAverages& a, const ErgodicDictionary& dictionary) {
    std::vector<double> result;
    result.reserve(2 * a.coefficients.size());
    for (std::size_t w = 0; w < a.coefficients.size(); ++w) {
        const double scale = std::sqrt(dictionary.weights[w] / dictionary.weightSum);
        result.push_back(scale * a.coefficients[w].real());
        result.push_back(scale * a.coefficients[w].imag());
    }
    return result;
}

ErgodicComponents ergodicComponents(const std::vector<const ErgodicAverages*>& orbits, const ErgodicDictionary& dictionary,
                                    const ErgodicSettings& settings) {
    const std::size_t n = orbits.size();
    std::vector<std::size_t> parent(n);
    std::iota(parent.begin(), parent.end(), std::size_t{});
    std::vector<bool> usable(n);
    // The weighted coordinates (ergodicCoordinates) of the usable orbits, one after another, by the first of them: two orbits whose
    // first coordinates alone are farther apart than any radius cannot join, and a sum of squares stops once it exceeds the radius.
    const std::size_t m = 2 * dictionary.waves.size();
    std::vector<std::size_t> order;
    double worst = 0;
    for (std::size_t i = 0; i < n; ++i) {
        usable[i] = orbits[i] && orbits[i]->converged(settings);
        if (!usable[i]) continue;
        if (orbits[i]->coefficients.size() * 2 != m) throw std::invalid_argument("ergodic components: averages of another dictionary");
        order.push_back(i);
        worst = std::max(worst, orbits[i]->error);
    }
    if (order.size() > 1) {
        std::vector<double> scale(dictionary.waves.size());
        for (std::size_t w = 0; w < scale.size(); ++w) scale[w] = std::sqrt(dictionary.weights[w] / dictionary.weightSum);
        std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
            const double x = orbits[a]->coefficients[0].real(), y = orbits[b]->coefficients[0].real();
            return x != y ? x < y : a < b; });
        std::vector<double> at(order.size() * m);
        for (std::size_t k = 0; k < order.size(); ++k)
            for (std::size_t w = 0; w < scale.size(); ++w) {
                at[k * m + 2 * w] = scale[w] * orbits[order[k]]->coefficients[w].real();
                at[k * m + 2 * w + 1] = scale[w] * orbits[order[k]]->coefficients[w].imag();
            }
        for (std::size_t a = 0; a + 1 < order.size(); ++a) {
            const double error = orbits[order[a]]->error, reach = std::max(settings.joinFloor, settings.joinFactor * (error + worst));
            const double* x = &at[a * m];
            for (std::size_t b = a + 1; b < order.size(); ++b) {
                const double* y = &at[b * m];
                if (y[0] - x[0] > reach) break;
                const auto left = rootOf(parent, order[a]), right = rootOf(parent, order[b]);
                if (left == right) continue;
                const double radius = std::max(settings.joinFloor, settings.joinFactor * (error + orbits[order[b]]->error)), limit = radius * radius;
                double sum = 0;
                for (std::size_t j = 0; j < m && sum <= limit; j += 2) sum += (x[j] - y[j]) * (x[j] - y[j]) + (x[j + 1] - y[j + 1]) * (x[j + 1] - y[j + 1]);
                if (sum <= limit) parent[std::max(left, right)] = std::min(left, right);
            }
        }
    }
    ErgodicComponents result;
    result.component.assign(n, -1);
    std::vector<long> number(n, -1);
    for (std::size_t i = 0; i < n; ++i) {
        if (!usable[i]) continue;
        auto& id = number[rootOf(parent, i)];
        if (id < 0) { id = long(result.size.size()); result.size.push_back(0); }
        result.component[i] = id;
        ++result.size[std::size_t(id)];
    }
    return result;
}

ErgodicSweepColours ergodicSweepColours(const std::vector<ErgodicSweepOrbit>& orbits, const ErgodicDictionary& dictionary,
                                        const ErgodicSettings& settings, double columnTolerance) {
    const std::size_t n = orbits.size();
    ErgodicSweepColours result;
    result.component.assign(n, -1);
    result.first.assign(n, 0.5);
    result.second.assign(n, 0.5);
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), std::size_t{});
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return orbits[a].coordinate < orbits[b].coordinate; });
    const std::size_t m = 2 * dictionary.waves.size();
    std::vector<double> means;          // component means, row-major
    std::vector<std::size_t> globalOf(n, 0);
    for (std::size_t begin = 0; begin < n;) {
        std::size_t end = begin + 1;
        while (end < n && orbits[order[end]].coordinate - orbits[order[begin]].coordinate <= columnTolerance) ++end;
        std::vector<const ErgodicAverages*> column;
        for (std::size_t i = begin; i < end; ++i) column.push_back(orbits[order[i]].averages);
        const auto split = ergodicComponents(column, dictionary, settings);
        const std::size_t base = result.components;
        means.resize(means.size() + split.size.size() * m, 0.0);
        for (std::size_t i = begin; i < end; ++i) {
            const long c = split.component[i - begin];
            if (c < 0) continue;
            const std::size_t orbit = order[i], global = base + std::size_t(c);
            result.component[orbit] = c;
            globalOf[orbit] = global;
            const auto x = ergodicCoordinates(*orbits[orbit].averages, dictionary);
            for (std::size_t j = 0; j < m; ++j) means[global * m + j] += x[j] / double(split.size[std::size_t(c)]);
        }
        result.components += split.size.size();
        begin = end;
    }
    const std::size_t c = result.components;
    if (c == 0) return result;
    std::vector<double> centre(m, 0.0);
    for (std::size_t i = 0; i < c; ++i) for (std::size_t j = 0; j < m; ++j) centre[j] += means[i * m + j] / double(c);
    for (std::size_t i = 0; i < c; ++i) for (std::size_t j = 0; j < m; ++j) means[i * m + j] -= centre[j];
    const auto axes = principalAxes(means, c, m, 2);
    std::vector<double> scores[2];
    for (std::size_t a = 0; a < 2; ++a) {
        scores[a].assign(c, 0.0);
        if (a < axes.size())
            for (std::size_t i = 0; i < c; ++i) scores[a][i] = std::inner_product(axes[a].begin(), axes[a].end(), means.begin() + long(i * m), 0.0);
    }
    const auto first = ranks(scores[0]), second = ranks(scores[1]);
    for (std::size_t i = 0; i < n; ++i) {
        if (result.component[i] < 0) continue;
        result.first[i] = first[globalOf[i]];
        result.second[i] = second[globalOf[i]];
    }
    return result;
}

}  // namespace dynsyslab::core
