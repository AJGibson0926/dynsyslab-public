#include <dynsyslab/core/ReferenceLearning.hpp>
#include <dynsyslab/numerics/LeastSquares.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

double rms(const std::vector<double>& e) {
    double sum = 0;
    for (const double v : e) sum += v * v;
    return std::sqrt(sum / double(e.size()));
}

// The numbers the learning changes: offset, S_1, C_1, S_2, ...
double& entry(ReferenceTones& r, std::size_t k) { return k == 0 ? r.offset : k % 2 ? r.sines[(k - 1) / 2] : r.cosines[(k - 1) / 2]; }

// Frequencies a nonlinear response adds to these tones at second and third order.
std::vector<double> combinations(const std::vector<double>& tones) {
    std::vector<double> out;
    for (const double a : tones) {
        for (const double b : tones)
            for (const double w : {a + b, std::abs(a - b), 2 * a + b, std::abs(2 * a - b)}) out.push_back(w);
    }
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end(), [](double a, double b) { return b - a < 1e-9 * b; }), out.end());
    return out;
}
}  // namespace

double ReferenceTones::value(double t) const {
    double sum = offset;
    for (std::size_t j = 0; j < frequencies.size(); ++j) sum += sines[j] * std::sin(frequencies[j] * t) + cosines[j] * std::cos(frequencies[j] * t);
    return sum;
}

std::vector<ReferenceLearningStep> learnReference(const ReferenceTones& start, const std::vector<double>& times,
                                                  const ReferenceTrials& trials, const ReferenceLearningOptions& o) {
    if (start.frequencies.size() != start.sines.size() || start.sines.size() != start.cosines.size())
        throw std::invalid_argument("reference learning: one sine and one cosine amplitude per frequency");
    if (times.empty() || !(o.probe > 0) || !(o.damping > 0)) throw std::invalid_argument("reference learning: needs times, a probe and a damping");
    const auto run = [&](const ReferenceTones& r) {
        auto e = trials({r}).at(0);
        if (!e.empty() && e.size() != times.size()) throw std::invalid_argument("reference learning: one error per time");
        return e;
    };
    auto now = start;
    auto error = run(now);
    if (error.empty()) throw std::runtime_error("reference learning: the run with the first reference failed");
    std::vector<ReferenceLearningStep> steps{{now, rms(error)}};
    double power = 0;
    for (std::size_t j = 0; j < start.sines.size(); ++j) power += (start.sines[j] * start.sines[j] + start.cosines[j] * start.cosines[j]) / 2;
    const double probe = o.probe * (power > 0 ? std::sqrt(power) : std::max(1.0, std::abs(start.offset)));
    const double lowest = start.frequencies.empty() ? 0 : *std::min_element(start.frequencies.begin(), start.frequencies.end());
    const auto candidates = combinations(start.frequencies);
    const std::size_t m = times.size();
    double damping = o.damping;
    for (std::size_t iteration = 1; iteration <= o.iterations; ++iteration) {
        const std::size_t n = 1 + 2 * now.frequencies.size();
        std::vector<ReferenceTones> probes(n, now);
        for (std::size_t k = 0; k < n; ++k) entry(probes[k], k) += probe;
        const auto answers = trials(probes);
        std::vector<double> response(m * n, 0.0), size(n, 0.0);   // a failed probe leaves its number as it is
        double mean = 0;
        for (std::size_t k = 0; k < n; ++k) {
            if (answers.at(k).size() != m) continue;
            for (std::size_t i = 0; i < m; ++i) {
                const double d = (answers[k][i] - error[i]) / probe;
                response[i * n + k] = d;
                size[k] += d * d;
            }
            mean += size[k] / double(n);
        }
        if (!(mean > 0)) break;      // nothing the reference does reaches the output
        bool better = false;
        for (std::size_t attempt = 0; attempt < o.attempts && !better; ++attempt) {
            // min |response step + error|^2 + damping |D step|^2 as one least-squares problem
            std::vector<double> matrix = response, right(m + n, 0.0);
            matrix.resize((m + n) * n, 0.0);
            for (std::size_t i = 0; i < m; ++i) right[i] = -error[i];
            for (std::size_t k = 0; k < n; ++k) matrix[(m + k) * n + k] = std::sqrt(damping * (size[k] + 1e-3 * mean));
            const auto step = numerics::solveLeastSquares(matrix, m + n, n, right, 1);
            auto next = now;
            for (std::size_t k = 0; k < n; ++k) if (size[k] > 0) entry(next, k) += step[k];
            auto after = run(next);
            if (!after.empty() && rms(after) < rms(error)) {
                now = std::move(next);
                error = std::move(after);
                damping /= 3;
                better = true;
            } else damping *= 8;
        }
        if (better) steps.push_back({now, rms(error)});
        const bool grow = o.extraTones && (iteration % 2 == 0 || !better) && iteration < o.iterations;
        std::size_t added = 0;
        if (grow) {                  // the free tones the remaining error contains most of
            std::vector<std::pair<double, double>> strength;
            for (const double w : candidates) {
                std::complex<double> c = 0;
                for (std::size_t i = 0; i < m; ++i) c += error[i] * std::polar(1.0, -w * times[i]);
                strength.push_back({std::abs(c), w});
            }
            std::sort(strength.rbegin(), strength.rend());
            for (const auto& [amount, w] : strength) {
                if (added == o.extraTones) break;
                if (w < o.toneSpacing * lowest) continue;
                if (std::any_of(now.frequencies.begin(), now.frequencies.end(), [&](double v) { return std::abs(v - w) < o.toneSpacing * lowest; })) continue;
                now.frequencies.push_back(w);
                now.sines.push_back(0);
                now.cosines.push_back(0);
                ++added;
            }
        }
        if (!better && !added) break;
    }
    return steps;
}

}  // namespace dynsyslab::core
