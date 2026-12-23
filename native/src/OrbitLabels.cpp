// Cyclic structure, slowest resonance and mirror data of one stroboscopic orbit (OrbitLabels.hpp).
#include <dynsyslab/core/OrbitLabels.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;

double wrap(double a) { return a - 2 * kPi * std::round(a / (2 * kPi)); }

bool isAngle(const std::vector<std::size_t>& angles, std::size_t component) {
    return std::find(angles.begin(), angles.end(), component) != angles.end();
}

// Per-component scale (standard deviation; angles about their circular mean) so that components in
// different units weigh alike in distances.
std::vector<double> scales(const double* x, std::size_t count, std::size_t dimension, const std::vector<std::size_t>& angles) {
    std::vector<double> result(dimension, 1.0);
    for (std::size_t c = 0; c < dimension; ++c) {
        double mean = 0, s = 0, co = 0;
        if (isAngle(angles, c)) {
            for (std::size_t n = 0; n < count; ++n) { s += std::sin(x[n * dimension + c]); co += std::cos(x[n * dimension + c]); }
            mean = std::atan2(s, co);
        } else {
            for (std::size_t n = 0; n < count; ++n) mean += x[n * dimension + c];
            mean /= double(count);
        }
        double variance = 0;
        for (std::size_t n = 0; n < count; ++n) {
            double d = x[n * dimension + c] - mean;
            if (isAngle(angles, c)) d = wrap(d);
            variance += d * d;
        }
        const double deviation = std::sqrt(variance / double(count));
        result[c] = deviation > 1e-12 ? deviation : 1.0;
    }
    return result;
}

}  // namespace

OrbitCycles orbitCycles(const double* x, std::size_t count, std::size_t dimension, const OrbitCycleOptions& options) {
    OrbitCycles result;
    if (!count || !dimension) return result;
    const auto& angles = options.angles;
    // Diameter: the largest component range; an angle's range is 2 pi minus its largest circular gap.
    for (std::size_t c = 0; c < dimension; ++c) {
        std::vector<double> v(count);
        for (std::size_t n = 0; n < count; ++n) v[n] = isAngle(angles, c) ? wrap(x[n * dimension + c]) : x[n * dimension + c];
        std::sort(v.begin(), v.end());
        double range = v.back() - v.front();
        if (isAngle(angles, c)) {
            double gap = v.front() + 2 * kPi - v.back();
            for (std::size_t n = 1; n < count; ++n) gap = std::max(gap, v[n] - v[n - 1]);
            range = 2 * kPi - gap;
        }
        result.diameter = std::max(result.diameter, range);
    }
    const auto difference = [&](std::size_t a, std::size_t b, std::size_t c) {
        const double d = x[a * dimension + c] - x[b * dimension + c];
        return isAngle(angles, c) ? wrap(d) : d;
    };
    // Periodicity: the smallest p with |x_{n+p} - x_n| within tolerance for every n.
    const double tolerance = options.tolerance * (1.0 + result.diameter);
    for (std::size_t p = 1; p <= std::min(options.maxPeriod, count / 2) && !result.period; ++p) {
        bool periodic = true;
        for (std::size_t n = 0; n + p < count && periodic; ++n)
            for (std::size_t c = 0; c < dimension; ++c)
                if (std::abs(difference(n + p, n, c)) > tolerance) { periodic = false; break; }
        if (periodic) result.period = p;
    }
    std::size_t bands = result.period;
    if (!bands) {
        // Separated residue classes: for each k, the classes n = j (mod k) are each connected at the
        // scale of their own longest minimum-spanning-tree edge and lie farther apart than that scale.
        const auto unit = scales(x, count, dimension, angles);
        std::vector<double> distance(count * count, 0.0);
        for (std::size_t a = 0; a < count; ++a)
            for (std::size_t b = a + 1; b < count; ++b) {
                double s = 0;
                for (std::size_t c = 0; c < dimension; ++c) { const double d = difference(a, b, c) / unit[c]; s += d * d; }
                distance[a * count + b] = distance[b * count + a] = std::sqrt(s);
            }
        bands = 1;
        // The nearest two samples at each lag: samples of different classes mod k are those whose lag k does not divide.
        std::vector<double> nearest(count, std::numeric_limits<double>::infinity());
        for (std::size_t a = 0; a < count; ++a)
            for (std::size_t b = a + 1; b < count; ++b) nearest[b - a] = std::min(nearest[b - a], distance[a * count + b]);
        const std::size_t largest = std::min(options.maxBands, count / std::max<std::size_t>(1, options.minPerBand));
        for (std::size_t k = 2; k <= largest; ++k) {
            double within = 0, between = std::numeric_limits<double>::infinity();
            for (std::size_t lag = 1; lag < count; ++lag) if (lag % k) between = std::min(between, nearest[lag]);
            for (std::size_t j = 0; j < k && within < between; ++j) {
                // Prim's algorithm on the class's samples j, j + k, ...
                std::vector<std::size_t> members;
                for (std::size_t n = j; n < count; n += k) members.push_back(n);
                std::vector<double> best(members.size(), std::numeric_limits<double>::infinity());
                std::vector<bool> done(members.size(), false);
                best[0] = 0;
                for (std::size_t step = 0; step < members.size(); ++step) {
                    std::size_t next = members.size();
                    for (std::size_t i = 0; i < members.size(); ++i)
                        if (!done[i] && (next == members.size() || best[i] < best[next])) next = i;
                    done[next] = true;
                    within = std::max(within, best[next]);
                    for (std::size_t i = 0; i < members.size(); ++i)
                        if (!done[i]) best[i] = std::min(best[i], distance[members[next] * count + members[i]]);
                }
            }
            if (between > within) bands = k;
        }
    }
    result.bands = bands;
    result.centroids.assign(bands * dimension, 0.0);
    for (std::size_t j = 0; j < bands; ++j)
        for (std::size_t c = 0; c < dimension; ++c) {
            double s = 0, co = 0, mean = 0;
            std::size_t members = 0;
            for (std::size_t n = j; n < count; n += bands, ++members) {
                const double v = x[n * dimension + c];
                if (isAngle(angles, c)) { s += std::sin(v); co += std::cos(v); } else mean += v;
            }
            result.centroids[j * dimension + c] = isAngle(angles, c) ? std::atan2(s, co) : mean / double(std::max<std::size_t>(1, members));
        }
    return result;
}

namespace {

// z = [x (n), integral of the angle (1), tangent block V (n x m)], z' = [f, x_angle, Df V].
struct Flow {
    const ODESystem& system;
    std::size_t n, m, angle;
    void operator()(double t, const std::vector<double>& z, std::vector<double>& dz) const {
        system.rhs(t, z.data(), dz.data());
        dz[n] = angle < n ? z[angle] : 0.0;
        if (!m) return;
        const auto a = system.jacobian(t, z.data());
        const double* v = z.data() + n + 1;
        double* dv = dz.data() + n + 1;
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < m; ++j) {
                double s = 0;
                for (std::size_t k = 0; k < n; ++k) s += a[i * n + k] * v[k * m + j];
                dv[i * m + j] = s;
            }
    }
};

void rk4(const Flow& flow, double t, double h, std::vector<double>& z, std::vector<std::vector<double>>& k, std::vector<double>& w) {
    const std::size_t size = z.size();
    flow(t, z, k[0]);
    for (std::size_t q = 0; q < size; ++q) w[q] = z[q] + 0.5 * h * k[0][q];
    flow(t + 0.5 * h, w, k[1]);
    for (std::size_t q = 0; q < size; ++q) w[q] = z[q] + 0.5 * h * k[1][q];
    flow(t + 0.5 * h, w, k[2]);
    for (std::size_t q = 0; q < size; ++q) w[q] = z[q] + h * k[2][q];
    flow(t + h, w, k[3]);
    for (std::size_t q = 0; q < size; ++q) z[q] += h / 6.0 * (k[0][q] + 2 * k[1][q] + 2 * k[2][q] + k[3][q]);
}

// Leading eigenvalue (largest modulus) of a real n x n matrix: closed form for n <= 2, else power
// iteration (a real dominant eigenvalue is assumed).
std::complex<double> leading(const std::vector<double>& a, std::size_t n) {
    if (n == 1) return a[0];
    if (n == 2) {
        const double half = 0.5 * (a[0] + a[3]), det = a[0] * a[3] - a[1] * a[2];
        const std::complex<double> root = std::sqrt(std::complex<double>(half * half - det));
        const auto first = half + root, second = half - root;
        return std::abs(first) >= std::abs(second) ? first : second;
    }
    std::vector<double> v(n, 1.0), next(n);
    double value = 0;
    for (int iteration = 0; iteration < 500; ++iteration) {
        for (std::size_t i = 0; i < n; ++i) { next[i] = 0; for (std::size_t k = 0; k < n; ++k) next[i] += a[i * n + k] * v[k]; }
        double norm = 0, dot = 0;
        for (std::size_t i = 0; i < n; ++i) { norm += next[i] * next[i]; dot += next[i] * v[i]; }
        norm = std::sqrt(norm);
        if (!(norm > 0)) return 0.0;
        double vv = 0; for (const double e : v) vv += e * e;
        value = dot / vv;
        for (std::size_t i = 0; i < n; ++i) v[i] = next[i] / norm;
    }
    return value;
}

double medianOf(std::vector<double> values) {
    if (values.empty()) return 0;
    std::nth_element(values.begin(), values.begin() + std::ptrdiff_t(values.size() / 2), values.end());
    return values[values.size() / 2];
}

}  // namespace

OrbitDynamics orbitDynamics(const ODESystem& system, double driverFrequency, double time, const std::vector<double>& state,
                            std::size_t period, const OrbitDynamicsOptions& options) {
    if (!(driverFrequency > 0)) throw std::invalid_argument("orbit dynamics: the driver frequency must be positive");
    if (options.stepsPerPeriod < 8) throw std::invalid_argument("orbit dynamics: at least 8 steps per period");
    const std::size_t n = state.size();
    const bool floquet = period > 0;
    const std::size_t m = floquet ? n : 1, periods = floquet ? period : std::max<std::size_t>(16, options.lyapunovPeriods);
    const Flow flow{system, n, m, options.angle};
    std::vector<double> z(n + 1 + n * m, 0.0);
    std::copy(state.begin(), state.end(), z.begin());
    if (floquet) for (std::size_t i = 0; i < n; ++i) z[n + 1 + i * n + i] = 1;
    else z[n + 1] = 1;
    std::vector<std::vector<double>> k(4, std::vector<double>(z.size()));
    std::vector<double> w(z.size());
    const double T = 1.0 / driverFrequency, h = T / double(options.stepsPerPeriod);
    const std::size_t half = options.stepsPerPeriod / 2;
    OrbitDynamics result;
    result.kind = floquet ? "floquet" : "lyapunov";
    result.periods = periods;
    const bool hasAngle = options.angle < n;
    double low = hasAngle ? state[options.angle] : 0, high = low, logGrowth = 0;
    std::vector<std::vector<double>> strobe, mirror;
    const std::size_t settle = floquet ? 0 : 8;   // tangent vector aligns before the exponent is averaged
    for (std::size_t p = 0; p < periods; ++p) {
        if (!floquet) strobe.emplace_back(z.begin(), z.begin() + std::ptrdiff_t(n));
        for (std::size_t s = 0; s < options.stepsPerPeriod; ++s) {
            rk4(flow, time + double(p) * T + double(s) * h, h, z, k, w);
            if (hasAngle) { low = std::min(low, z[options.angle]); high = std::max(high, z[options.angle]); }
            if (!floquet && s + 1 == half) {
                std::vector<double> image(z.begin(), z.begin() + std::ptrdiff_t(n));
                for (auto& e : image) e = -e;
                mirror.push_back(std::move(image));
            }
        }
        for (std::size_t q = 0; q < n; ++q)
            if (!std::isfinite(z[q])) throw std::runtime_error("orbit dynamics: the solution is not finite");
        if (!floquet) {
            double norm = 0;
            for (std::size_t i = 0; i < n; ++i) norm += z[n + 1 + i] * z[n + 1 + i];
            norm = std::sqrt(norm);
            if (!(norm > 0)) throw std::runtime_error("orbit dynamics: the tangent vector vanished");
            if (p >= settle) logGrowth += std::log(norm);
            for (std::size_t i = 0; i < n; ++i) z[n + 1 + i] /= norm;
        }
    }
    if (floquet) result.multiplier = leading(std::vector<double>(z.begin() + std::ptrdiff_t(n + 1), z.end()), n);
    else result.exponent = logGrowth / double(periods - settle);
    if (hasAngle) {
        result.meanAngle = wrap(z[n] / (double(periods) * T));
        result.angleSpan = high - low;
        result.winding = (z[options.angle] - state[options.angle]) / (2 * kPi * double(periods));
    }
    if (!floquet && strobe.size() > 2) {
        const auto gap = [&](const std::vector<double>& a, const std::vector<double>& b) {
            double s = 0;
            for (std::size_t c = 0; c < n; ++c) { const double d = c == options.angle ? wrap(a[c] - b[c]) : a[c] - b[c]; s += d * d; }
            return std::sqrt(s);
        };
        std::vector<double> inner, across;
        for (std::size_t i = 0; i < strobe.size(); ++i) {
            double self = std::numeric_limits<double>::infinity(), other = self;
            for (std::size_t j = 0; j < strobe.size(); ++j) {
                if (j != i) self = std::min(self, gap(strobe[i], strobe[j]));
                other = std::min(other, gap(mirror[i], strobe[j]));
            }
            inner.push_back(self); across.push_back(other);
        }
        const double scale = medianOf(inner);
        result.mirrorDistance = scale > 0 ? medianOf(across) / scale : 0.0;
    }
    return result;
}

}  // namespace dynsyslab::core
