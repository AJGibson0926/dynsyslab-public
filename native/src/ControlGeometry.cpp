// A K-ROM's coordinates along a path of states (ControlGeometry.hpp).
#include <dynsyslab/core/ControlGeometry.hpp>

#include <dynsyslab/core/System.hpp>
#include <dynsyslab/numerics/LeastSquares.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

constexpr double kNone = std::numeric_limits<double>::quiet_NaN();

double quantile(std::vector<double> v, double q) {  // linear between order statistics (Hyndman and Fan 1996, definition 7)
    std::sort(v.begin(), v.end());
    const double p = q * double(v.size() - 1);
    const auto low = std::size_t(p), high = std::min(low + 1, v.size() - 1);
    return v[low] + (p - double(low)) * (v[high] - v[low]);
}

// Determinant by elimination with partial pivoting; A is n x n, row-major.
double determinant(std::vector<double> A, std::size_t n) {
    double det = 1;
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t pivot = c;
        for (std::size_t r = c + 1; r < n; ++r) if (std::abs(A[r * n + c]) > std::abs(A[pivot * n + c])) pivot = r;
        if (A[pivot * n + c] == 0) return 0;
        if (pivot != c) { for (std::size_t k = 0; k < n; ++k) std::swap(A[c * n + k], A[pivot * n + k]); det = -det; }
        det *= A[c * n + c];
        for (std::size_t r = c + 1; r < n; ++r) {
            const double f = A[r * n + c] / A[c * n + c];
            for (std::size_t k = c; k < n; ++k) A[r * n + k] -= f * A[c * n + k];
        }
    }
    return det;
}

// The row N with N G = 0, G n x (n - 1), by cofactors.
std::vector<double> annihilator(const std::vector<double>& G, std::size_t n) {
    std::vector<double> N(n);
    double norm = 0;
    for (std::size_t i = 0; i < n; ++i) {
        std::vector<double> minor;
        for (std::size_t r = 0; r < n; ++r)
            if (r != i) for (std::size_t c = 0; c + 1 < n; ++c) minor.push_back(G[r * (n - 1) + c]);
        N[i] = (i % 2 ? -1.0 : 1.0) * determinant(minor, n - 1);
        norm += N[i] * N[i];
    }
    if (!(norm > 0)) return {};
    for (auto& v : N) v /= std::sqrt(norm);
    return N;
}

}  // namespace

namespace {

// Distortion, det J (r == n), the equation's defect and size, B and z at one state.
struct Local {
    std::vector<double> z, J, B;
    double distortion{}, det{}, defect{}, size{}, norm{};
};

Local localGeometry(const KoopmanModel& model, const ODESystem& plant, const std::vector<double>& A, const std::vector<double>& scale,
                    const double* x) {
    const auto n = model.stateDimension(), r = model.splitDimension(), m = model.inputDimension();
    Local out;
    out.z = model.evaluateSplit(x);
    out.J = model.stateJacobianSplit(x);
    const auto G = model.additiveInputMatrix().empty() ? plant.inputMatrix(x) : model.additiveInputMatrix();
    std::vector<double> f(n), gram(n * n);
    plant.rhsWithInput(0, x, 0, f.data());
    double trace = 0;
    for (std::size_t a = 0; a < n; ++a) {
        for (std::size_t b = 0; b < n; ++b)
            for (std::size_t i = 0; i < r; ++i) gram[a * n + b] += out.J[i * n + a] * scale[a] * out.J[i * n + b] * scale[b];
        trace += gram[a * n + a];
    }
    const double volume = std::max(determinant(gram, n), 0.0);
    out.distortion = volume > 0 ? trace / double(n) / std::pow(volume, 1.0 / double(n)) : std::numeric_limits<double>::infinity();
    if (r == n) out.det = determinant(out.J, n);
    out.B.assign(r * m, 0);
    for (std::size_t i = 0; i < r; ++i) {
        for (std::size_t u = 0; u < m; ++u) {
            for (std::size_t a = 0; a < n; ++a) out.B[i * m + u] += out.J[i * n + a] * G[a * m + u];
            out.norm += out.B[i * m + u] * out.B[i * m + u];
        }
        double lie = 0, linear = 0;
        for (std::size_t a = 0; a < n; ++a) lie += out.J[i * n + a] * f[a];
        for (std::size_t j = 0; j < r; ++j) linear += A[i * r + j] * out.z[j];
        out.defect += (lie - linear) * (lie - linear);
        out.size += linear * linear;
    }
    out.norm = std::sqrt(out.norm);
    return out;
}

ControlTube tubeGeometry(const KoopmanModel& model, const ODESystem& plant, const std::vector<double>& A, const std::vector<double>& scale,
                         const std::vector<double>& states, double radius, double orientation) {
    const auto n = model.stateDimension(), r = model.splitDimension(), m = model.inputDimension(), K = states.size() / n;
    std::vector<std::vector<double>> directions;
    for (std::size_t i = 0; i < n; ++i)
        for (const double sign : {1.0, -1.0}) { std::vector<double> d(n, 0.0); d[i] = sign; directions.push_back(d); }
    if (n == 2)
        for (const double a : {1.0, -1.0})
            for (const double b : {1.0, -1.0}) directions.push_back({a * std::sqrt(0.5), b * std::sqrt(0.5)});
    const std::size_t stride = std::max<std::size_t>(1, K / 400);
    ControlTube out;
    out.radius = radius;
    std::vector<double> distortion, ratio;
    double defect = 0, size = 0;
    std::size_t folds = 0, wrong = 0, judged = 0;
    out.inputMapMinimum = std::numeric_limits<double>::infinity();
    for (std::size_t k = 0; k < K; k += stride) {
        const double* x = states.data() + k * n;
        Local at;
        try { at = localGeometry(model, plant, A, scale, x); } catch (const std::exception&) { out.undefined += directions.size(); continue; }
        for (const auto& d : directions) {
            std::vector<double> y(n), step(n), linear(r, 0.0);
            for (std::size_t i = 0; i < n; ++i) { step[i] = radius * scale[i] * d[i]; y[i] = x[i] + step[i]; }
            Local q;
            bool defined = !plant.invalid(0, y.data());
            if (defined) {
                try { q = localGeometry(model, plant, A, scale, y.data()); } catch (const std::exception&) { defined = false; }
                defined = defined && std::isfinite(q.norm) && std::isfinite(q.defect);
            }
            if (!defined) { ++out.undefined; continue; }
            ++out.points;
            distortion.push_back(q.distortion);
            defect += q.defect;
            size += q.size;
            out.inputMapMinimum = std::min(out.inputMapMinimum, q.norm);
            if (r == n && q.det * orientation <= 0) ++folds;
            double change = 0, lin = 0;
            for (std::size_t i = 0; i < r; ++i) {
                for (std::size_t a = 0; a < n; ++a) linear[i] += at.J[i * n + a] * step[a];
                change += (q.z[i] - at.z[i]) * (q.z[i] - at.z[i]);
                lin += linear[i] * linear[i];
            }
            if (lin > 0) ratio.push_back(std::sqrt(change / lin));
            for (std::size_t u = 0; u < m; ++u) {
                double push = 0, expected = 0;
                for (std::size_t i = 0; i < r; ++i) { push += q.B[i * m + u] * (q.z[i] - at.z[i]); expected += at.B[i * m + u] * linear[i]; }
                if (std::abs(expected) < 0.05 * at.norm * std::sqrt(lin)) continue;
                ++judged;
                if (push * expected <= 0) ++wrong;
            }
        }
    }
    if (!out.points) throw std::invalid_argument("control geometry: no state of the tube is defined");
    out.medianDistortion = quantile(distortion, .5);
    out.p95Distortion = quantile(distortion, .95);
    for (double v : distortion) out.meanLogDistortion += std::log(std::min(v, 1e12)) / double(distortion.size());
    out.foldFraction = r == n ? double(folds) / double(out.points) : kNone;
    out.residual = size > 0 ? std::sqrt(defect / size) : kNone;
    out.injectivity = ratio.empty() ? kNone : quantile(ratio, .01);
    out.wrongDirection = judged ? double(wrong) / double(judged) : kNone;
    return out;
}

}  // namespace

ControlGeometry controlGeometry(const KoopmanModel& model, const std::vector<double>& states, const std::vector<double>& times,
                                std::vector<double> scale, const std::vector<double>& tubeRadii,
                                const std::vector<double>& Q, const std::vector<double>& R) {
    const auto n = model.stateDimension(), r = model.splitDimension();
    const auto K = n ? states.size() / n : 0;
    if (K < 3 || states.size() != K * n || (!times.empty() && times.size() != K))
        throw std::invalid_argument("control geometry: at least three states of the model, with one time each when times are given");
    const auto plant = createSystem(model.systemConfiguration());
    if (plant->descriptor().stateDimension != n) throw std::invalid_argument("control geometry: the K-ROM is not on its system's state");
    if (scale.empty()) {
        scale.assign(n, 0);
        for (std::size_t i = 0; i < n; ++i) {
            double mean = 0;
            for (std::size_t k = 0; k < K; ++k) mean += states[k * n + i] / double(K);
            for (std::size_t k = 0; k < K; ++k) scale[i] += std::pow(states[k * n + i] - mean, 2) / double(K);
            scale[i] = scale[i] > 0 ? std::sqrt(scale[i]) : 1;
        }
    }
    if (scale.size() != n || std::any_of(scale.begin(), scale.end(), [](double s) { return !(s > 0); }))
        throw std::invalid_argument("control geometry: one positive scale per state");
    ControlGeometry out;
    out.samples = K;
    out.scale = scale;
    const auto m = model.inputDimension();
    const auto A = model.generatorSplit();
    const bool weighted = !Q.empty() || !R.empty();
    if (weighted && (Q.size() != r * r || R.size() != m * m)) throw std::invalid_argument("control geometry: penalties do not match the K-ROM");
    std::vector<double> distortion, det, norm, sliding, loop;
    std::vector<std::vector<double>> annihilators;
    double defect = 0, size = 0, inputError = 0, inputSize = 0;
    bool oneFree = n == m + 1;
    for (std::size_t k = 0; k < K; ++k) {
        const double* x = states.data() + k * n;
        const auto here = localGeometry(model, *plant, A, scale, x);
        const auto &z = here.z, &J = here.J, &B = here.B;
        const auto G = model.additiveInputMatrix().empty() ? plant->inputMatrix(x) : model.additiveInputMatrix();
        std::vector<double> f(n);
        plant->rhsWithInput(times.empty() ? 0 : times[k], x, 0, f.data());
        distortion.push_back(here.distortion);
        if (r == n) det.push_back(here.det);
        norm.push_back(here.norm);
        if (weighted) {
            std::vector<double> middle(m * m);
            for (std::size_t u = 0; u < m; ++u)
                for (std::size_t w = 0; w < m; ++w)
                    for (std::size_t i = 0; i < r; ++i)
                        for (std::size_t j = 0; j < r; ++j) middle[u * m + w] += B[i * m + u] * Q[i * r + j] * B[j * m + w];
            const auto scaled = numerics::solveLeastSquares(R, m, m, middle, m);
            double trace = 0;
            for (std::size_t u = 0; u < m; ++u) trace += scaled[u * m + u];
            loop.push_back(std::sqrt(std::max(trace, 0.0)));
        }
        defect += here.defect;
        size += here.size;
        if (oneFree) {
            auto N = annihilator(G, n);
            if (N.empty()) { oneFree = false; annihilators.clear(); sliding.clear(); }
            else {
                if (!annihilators.empty()) {
                    double same = 0;
                    for (std::size_t i = 0; i < n; ++i) same += N[i] * annihilators.back()[i];
                    if (same < 0) for (auto& v : N) v = -v;
                }
                annihilators.push_back(std::move(N));
            }
        }
        if (!times.empty()) {  // the inputs that keep the path
            const auto l = k ? k - 1 : 0, h = std::min(k + 1, K - 1);
            const double dt = times[h] - times[l];
            std::vector<double> wantedX(n), wantedZ(r);
            for (std::size_t a = 0; a < n; ++a) wantedX[a] = (states[h * n + a] - states[l * n + a]) / dt - f[a];
            for (std::size_t i = 0; i < r; ++i) {
                for (std::size_t a = 0; a < n; ++a) wantedZ[i] += J[i * n + a] * (states[h * n + a] - states[l * n + a]) / dt;
                for (std::size_t j = 0; j < r; ++j) wantedZ[i] -= A[i * r + j] * z[j];
            }
            const auto exact = numerics::solveLeastSquares(G, n, m, wantedX, 1), krom = numerics::solveLeastSquares(B, r, m, wantedZ, 1);
            for (std::size_t u = 0; u < m; ++u) { inputError += std::pow(krom[u] - exact[u], 2); inputSize += exact[u] * exact[u]; }
        }
    }
    out.medianDistortion = quantile(distortion, .5);
    out.p95Distortion = quantile(distortion, .95);
    out.maximumDistortion = *std::max_element(distortion.begin(), distortion.end());
    for (double d : distortion) out.meanLogDistortion += std::log(d) / double(K);
    out.foldFraction = kNone;
    if (!det.empty()) {
        const auto positive = std::size_t(std::count_if(det.begin(), det.end(), [](double d) { return d > 0; }));
        const auto negative = std::size_t(std::count_if(det.begin(), det.end(), [](double d) { return d < 0; }));
        out.foldFraction = double(std::min(positive, negative) + (K - positive - negative)) / double(K);
    }
    out.slidingMean = out.slidingNegativeFraction = out.growthExponent = kNone;
    if (oneFree && !times.empty()) {
        // e = Z w with N Z = 1 and B' J Z = 0; w' = (N F + N') Z w.
        double sum = 0, low = 0, growth = 0;
        for (std::size_t k = 0; k < K; ++k) {
            const double* x = states.data() + k * n;
            const auto J = model.stateJacobianSplit(x), F = plant->jacobian(times[k], x);
            const auto G = model.additiveInputMatrix().empty() ? plant->inputMatrix(x) : model.additiveInputMatrix();
            const auto& N = annihilators[k];
            std::vector<double> system(n * n), right(n, 0.0);
            for (std::size_t a = 0; a < n; ++a) system[a] = N[a];
            right[0] = 1;
            for (std::size_t u = 0; u < m; ++u)
                for (std::size_t a = 0; a < n; ++a)
                    for (std::size_t i = 0; i < r; ++i) {
                        double b = 0;
                        for (std::size_t c = 0; c < n; ++c) b += J[i * n + c] * G[c * m + u];
                        system[(u + 1) * n + a] += b * J[i * n + a];
                    }
            for (std::size_t u = 0; u < m; ++u) {  // rows of like size
                double large = 0;
                for (std::size_t a = 0; a < n; ++a) large = std::max(large, std::abs(system[(u + 1) * n + a]));
                if (large > 0) for (std::size_t a = 0; a < n; ++a) system[(u + 1) * n + a] /= large;
            }
            const auto Z = numerics::solveLeastSquares(system, n, n, right, 1);
            const auto l = k ? k - 1 : 0, h = std::min(k + 1, K - 1);
            const double dt = times[h] - times[l];
            double rate = 0;
            for (std::size_t a = 0; a < n; ++a) {
                double row = (annihilators[h][a] - annihilators[l][a]) / dt;
                for (std::size_t i = 0; i < n; ++i) row += N[i] * F[i * n + a];
                rate += row * Z[a];
            }
            sliding.push_back(-rate);
            if (k) {
                sum += rate * (times[k] - times[k - 1]);
                low = std::min(low, sum);
                growth = std::max(growth, sum - low);
            }
        }
        out.slidingMean = 0;
        for (double s : sliding) out.slidingMean += s / double(K);
        out.slidingNegativeFraction = double(std::count_if(sliding.begin(), sliding.end(), [](double s) { return s < 0; })) / double(K);
        out.growthExponent = growth;
    }
    out.residual = size > 0 ? std::sqrt(defect / size) : kNone;
    out.feedforwardError = !times.empty() && inputSize > 0 ? std::sqrt(inputError / inputSize) : kNone;
    out.loopRateMinimum = out.loopRateMedian = out.loopRateMaximum = kNone;
    if (!loop.empty()) {
        out.loopRateMinimum = *std::min_element(loop.begin(), loop.end());
        out.loopRateMedian = quantile(loop, .5);
        out.loopRateMaximum = *std::max_element(loop.begin(), loop.end());
    }
    for (const double radius : tubeRadii) {
        if (!(radius > 0) || !std::isfinite(radius)) throw std::invalid_argument("control geometry: tube radii are positive");
        const auto positive = std::size_t(std::count_if(det.begin(), det.end(), [](double d) { return d > 0; }));
        out.tubes.push_back(tubeGeometry(model, *plant, A, scale, states, radius, 2 * positive >= det.size() ? 1.0 : -1.0));
    }
    out.inputMapMinimum = *std::min_element(norm.begin(), norm.end());
    out.inputMapMedian = quantile(norm, .5);
    out.inputMapMaximum = *std::max_element(norm.begin(), norm.end());
    return out;
}

}  // namespace dynsyslab::core
