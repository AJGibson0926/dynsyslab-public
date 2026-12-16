#include <dynsyslab/core/MovingRiccati.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

namespace dynsyslab::core {
namespace {

double size(const std::vector<double>& m) { double s = 0; for (const double v : m) s += v * v; return std::sqrt(s); }

std::vector<double> product(const std::vector<double>& a, const std::vector<double>& b, std::size_t n) {
    std::vector<double> out(n * n, 0.0);
    for (std::size_t i = 0; i < n; ++i) for (std::size_t k = 0; k < n; ++k) for (std::size_t j = 0; j < n; ++j) out[i * n + j] += a[i * n + k] * b[k * n + j];
    return out;
}

std::vector<double> moved(const std::vector<double>& P, const std::vector<double>& rate, double h) {
    auto out = P;
    for (std::size_t i = 0; i < out.size(); ++i) out[i] += h * rate[i];
    return out;
}

std::runtime_error unbounded(double time) {
    return std::runtime_error("the moving-target gain has no bounded solution near t = " + std::to_string(time)
        + ": the eigenfunctions fold on this target, or the input does not reach the errors over any stretch of time");
}

}  // namespace

MovingRiccati::MovingRiccati(MovingRiccatiProblem problem) : problem_(std::move(problem)) {
    const auto n = problem_.dimension;
    if (!n || problem_.statePenalty.size() != n * n || !problem_.at || !problem_.end || !(problem_.tolerance > 0) || !(problem_.period >= 0))
        throw std::invalid_argument("moving Riccati equation: the problem is incomplete");
}

std::vector<double> MovingRiccati::rate(const RiccatiInstant& at, const std::vector<double>& P) const {   // P'
    const auto n = problem_.dimension;
    const auto PA = product(P, at.A, n), PSP = product(product(P, at.S, n), P, n);
    std::vector<double> out(n * n);
    for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < n; ++j)
        out[i * n + j] = PSP[i * n + j] - PA[i * n + j] - PA[j * n + i] - problem_.statePenalty[i * n + j];
    return out;
}

// Runge-Kutta steps from `from` back to `to`, each a fraction of the fastest rate in play.
MovingRiccati::Stretch MovingRiccati::backward(double from, double to, std::vector<double> P) const {
    const auto n = problem_.dimension;
    Stretch out;
    double t = from;
    auto here = problem_.at(t);
    auto k1 = rate(here, P);
    const auto keep = [&] { out.time.push_back(t); out.P.insert(out.P.end(), P.begin(), P.end()); out.rate.insert(out.rate.end(), k1.begin(), k1.end()); };
    keep();
    const double largest = 1e14 * std::max(size(P), std::numeric_limits<double>::min());
    for (std::size_t count = 0; t > to; ++count) {
        const double fastest = size(here.A) + size(product(here.S, P, n));
        if (!std::isfinite(fastest) || !(size(P) < largest) || count > 2000000) throw unbounded(t);
        double h = std::min(t - to, 0.1 / std::max(fastest, 1e-12));
        if (t - to < 1.5 * h) h = t - to;
        if (!(t - h < t)) throw std::runtime_error("the moving-target gain: the coordinates or their input map are singular on the target near t = " + std::to_string(t));
        const double next = t - h <= to ? to : t - h;
        const auto middle = problem_.at(t - h / 2);
        auto after = problem_.at(next);
        const auto k2 = rate(middle, moved(P, k1, -h / 2)), k3 = rate(middle, moved(P, k2, -h / 2)), k4 = rate(after, moved(P, k3, -h));
        for (std::size_t i = 0; i < P.size(); ++i) P[i] -= h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
        t = next;
        here = std::move(after);
        k1 = rate(here, P);
        keep();
    }
    std::reverse(out.time.begin(), out.time.end());
    const auto turn = [&](std::vector<double>& values) {
        std::vector<double> reversed;
        reversed.reserve(values.size());
        for (std::size_t k = out.time.size(); k-- > 0;) reversed.insert(reversed.end(), values.begin() + std::ptrdiff_t(k * n * n), values.begin() + std::ptrdiff_t((k + 1) * n * n));
        values = std::move(reversed);
    };
    turn(out.P); turn(out.rate);
    return out;
}

MovingRiccati::Stretch MovingRiccati::solve(double start, double stop) const {
    const auto n = problem_.dimension;
    double ahead = length_;
    for (int attempt = 0; attempt < 9; ++attempt, ahead *= 2) {
        const auto guess = problem_.end(stop + ahead).guess;
        auto twice = guess;
        for (double& v : twice) v *= 2;
        const auto one = backward(stop + ahead, stop, guess), two = backward(stop + ahead, stop, twice);
        const std::vector<double> P(one.P.begin(), one.P.begin() + std::ptrdiff_t(n * n));
        double apart = 0;
        for (std::size_t i = 0; i < P.size(); ++i) apart += (P[i] - two.P[i]) * (P[i] - two.P[i]);
        if (std::sqrt(apart) <= problem_.tolerance * size(P)) return backward(stop, start, P);
    }
    throw unbounded(stop);
}

std::vector<double> MovingRiccati::at(double time) const {
    if (!std::isfinite(time)) throw std::invalid_argument("moving Riccati equation: the time must be finite");
    if (problem_.period > 0 && time > problem_.periodicFrom + problem_.period)
        time = problem_.periodicFrom + std::fmod(time - problem_.periodicFrom, problem_.period);
    const std::lock_guard<std::mutex> lock(mutex_);
    if (!begun_) {
        anchor_ = time;
        const double slowest = problem_.end(time).slowest;
        length_ = slowest > 0 && std::isfinite(slowest) ? 8 / slowest : 1.0;
        begun_ = true;
    }
    const auto index = static_cast<long long>(std::floor((time - anchor_) / length_));
    auto found = stretches_.find(index);
    if (found == stretches_.end()) {
        if (stretches_.size() > 4096) stretches_.clear();
        // A target may not be defined before the run, whose start is the first time asked for.
        found = stretches_.emplace(index, solve(anchor_ + double(index) * length_, anchor_ + double(index + 1) * length_)).first;
    }
    const auto& s = found->second;
    const auto n2 = problem_.dimension * problem_.dimension;
    const auto next = std::clamp<std::size_t>(std::size_t(std::upper_bound(s.time.begin(), s.time.end(), time) - s.time.begin()), 1, s.time.size() - 1);
    const double h = s.time[next] - s.time[next - 1], x = std::clamp((time - s.time[next - 1]) / h, 0.0, 1.0);
    const double a = (1 + 2 * x) * (1 - x) * (1 - x), b = x * (1 - x) * (1 - x) * h, c = x * x * (3 - 2 * x), d = x * x * (x - 1) * h;   // cubic Hermite
    std::vector<double> P(n2);
    const double *p = &s.P[(next - 1) * n2], *q = &s.P[next * n2], *u = &s.rate[(next - 1) * n2], *v = &s.rate[next * n2];
    for (std::size_t i = 0; i < n2; ++i) P[i] = a * p[i] + b * u[i] + c * q[i] + d * v[i];
    return P;
}

}  // namespace dynsyslab::core
