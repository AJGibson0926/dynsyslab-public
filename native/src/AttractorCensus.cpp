// Attractor census, entry times, escape rates, uncertainty exponents and transient lifetimes of a period map
// (AttractorCensus.hpp): Kantz & Grassberger 1985; Grebogi, McDonald, Ott & Yorke 1983; McDonald, Grebogi, Ott & Yorke 1985;
// Grebogi, Ott & Yorke 1983; Grebogi, Ott, Romeiras & Yorke 1987.
#include <dynsyslab/core/AttractorCensus.hpp>
#include <dynsyslab/numerics/Eigensystem.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>
#include <thread>

namespace dynsyslab::core {
namespace {
constexpr double kPi = 3.141592653589793238462643383279502884;
double wrapAngle(double a) { return a - 2 * kPi * std::round(a / (2 * kPi)); }

bool isAngle(const TaylorPeriodMap& map, std::size_t c) {
    const auto& a = map.settings().angles;
    return std::find(a.begin(), a.end(), c) != a.end();
}
double distance(const TaylorPeriodMap& map, const std::vector<double>& x, const std::vector<double>& y) {
    double s = 0;
    for (std::size_t c = 0; c < x.size(); ++c) { const double d = isAngle(map, c) ? wrapAngle(x[c] - y[c]) : x[c] - y[c]; s += d * d; }
    return std::sqrt(s);
}
std::vector<double> solve(std::vector<double> a, std::vector<double> b, std::size_t n) {   // partial pivoting
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t p = c;
        for (std::size_t r = c + 1; r < n; ++r) if (std::abs(a[r * n + c]) > std::abs(a[p * n + c])) p = r;
        if (a[p * n + c] == 0) return {};
        if (p != c) { for (std::size_t k = 0; k < n; ++k) std::swap(a[p * n + k], a[c * n + k]); std::swap(b[p], b[c]); }
        for (std::size_t r = c + 1; r < n; ++r) {
            const double f = a[r * n + c] / a[c * n + c];
            for (std::size_t k = c; k < n; ++k) a[r * n + k] -= f * a[c * n + k];
            b[r] -= f * b[c];
        }
    }
    for (std::size_t c = n; c-- > 0;) { for (std::size_t k = c + 1; k < n; ++k) b[c] -= a[c * n + k] * b[k]; b[c] /= a[c * n + c]; }
    return b;
}
// P^p(x) - x (angles wrapped) and the monodromy.
std::vector<double> residual(const TaylorPeriodMap& map, const std::vector<double>& x, std::size_t p, std::vector<double>* m) {
    auto y = map.flow(x, p, m);
    for (std::size_t c = 0; c < x.size(); ++c) y[c] = isAngle(map, c) ? wrapAngle(y[c] - x[c]) : y[c] - x[c];
    return y;
}
double norm(const std::vector<double>& v) { double s = 0; for (const double e : v) s += e * e; return std::sqrt(s); }
}  // namespace

PeriodMapCycle periodMapCycle(const TaylorPeriodMap& map, std::vector<double> x, std::size_t period, const CycleOptions& o) {
    const std::size_t n = map.dimension();
    if (period == 0 || x.size() != n) throw std::invalid_argument("period map cycle: period and state");
    PeriodMapCycle out;
    std::vector<double> m;
    try {
        for (std::size_t it = 0; it <= o.maxIterations; ++it) {
            const auto f = residual(map, x, period, &m);
            out.residual = norm(f);
            out.iterations = it;
            if (!std::isfinite(out.residual)) return out;
            if (out.residual < o.tolerance) { out.converged = true; break; }
            if (it == o.maxIterations) break;
            auto a = m;
            for (std::size_t i = 0; i < n; ++i) a[i * n + i] -= 1;
            std::vector<double> rhs(n);
            for (std::size_t i = 0; i < n; ++i) rhs[i] = -f[i];
            auto dx = solve(a, rhs, n);
            if (dx.empty()) return out;
            const double step = norm(dx), scale = o.stepCap > 0 ? std::min(1.0, o.stepCap / std::max(step, 1e-300)) : 1.0;
            for (std::size_t i = 0; i < n; ++i) x[i] += scale * dx[i];
            for (std::size_t c = 0; c < n; ++c) {
                if (isAngle(map, c)) x[c] = wrapAngle(x[c]);
                else if (std::abs(x[c]) > o.bound) return out;
            }
            if (step < o.stepTolerance) {
                out.residual = norm(residual(map, x, period, &m));
                out.converged = out.residual < 1e-7;
                break;
            }
        }
    } catch (const std::runtime_error&) {
        return out;   // the orbit left every bound: not a cycle
    }
    if (!out.converged) return out;
    // Minimal period and the orbit.
    out.points.push_back(x);
    out.period = period;
    if (o.stateOnly) return out;
    std::vector<double> y = x;
    std::size_t minimal = period;
    for (std::size_t k = 1; k < period; ++k) {
        map.advance(y.data(), 1);
        if (distance(map, y, x) < 1e-7 && period % k == 0) { minimal = k; break; }
        out.points.push_back(y);
    }
    out.points.resize(minimal);
    out.period = minimal;
    residual(map, x, minimal, &out.monodromy);
    out.multipliers = numerics::eigensystem(out.monodromy, n, false).eigenvalues;
    for (const auto& mu : out.multipliers) out.largestMultiplier = std::max(out.largestMultiplier, std::abs(mu));
    return out;
}

std::vector<Attractor> attractorCensus(const TaylorPeriodMap& map, const std::vector<std::vector<double>>& starts,
                                       const CensusOptions& o) {
    std::vector<Attractor> out;
    for (const auto& s : starts) {
        std::vector<double> x = s;
        std::vector<std::vector<double>> tail;
        try {
            map.advance(x.data(), o.settle);
            for (std::size_t i = 0; i <= o.maxPeriod + 2; ++i) { map.advance(x.data(), 1); tail.push_back(x); }
        } catch (const std::runtime_error&) {
            continue;   // escaped to infinity: no attractor from this start
        }
        Attractor found;
        const auto& last = tail.back();
        for (std::size_t p = 1; p <= o.maxPeriod && found.kind.empty(); ++p) {
            if (distance(map, tail[tail.size() - 1 - p], last) >= o.closeReturn) continue;
            const auto c = periodMapCycle(map, last, p);
            if (!c.converged || !(c.largestMultiplier < 1)) continue;
            found = {"periodic", c.period, c.points, c.multipliers, c.largestMultiplier};
        }
        if (found.kind.empty()) {
            found.kind = "chaotic";
            for (std::size_t i = 0; i < o.chaoticSamples; ++i) { map.advance(x.data(), 1); found.points.push_back(x); }
        }
        bool duplicate = false;
        for (const auto& a : out) {
            if (a.kind != found.kind) continue;
            if (found.kind == "periodic") {
                if (a.period != found.period) continue;
                for (const auto& q : a.points) duplicate = duplicate || distance(map, q, found.points[0]) < 1e-6;
            } else {
                double d = std::numeric_limits<double>::infinity();
                for (const auto& q : a.points) d = std::min(d, distance(map, q, found.points.back()));
                duplicate = d < o.chaoticMerge;
            }
            if (duplicate) break;
        }
        if (!duplicate) out.push_back(std::move(found));
    }
    return out;
}

EntryTimes attractorEntryTimes(const TaylorPeriodMap& map, const std::vector<Attractor>& attractors,
                               const std::vector<std::vector<double>>& starts, const EntryOptions& o) {
    EntryTimes out;
    out.time.assign(starts.size(), -1);
    out.label.assign(starts.size(), -1);
    std::vector<std::pair<const std::vector<double>*, int>> marks;
    for (std::size_t a = 0; a < attractors.size(); ++a)
        for (const auto& p : attractors[a].points) marks.emplace_back(&p, int(a));
    const double r = o.radius;
    const auto one = [&](std::size_t i) {
        std::vector<double> y = starts[i];
        long long first = -1;
        std::size_t run = 0;
        int lab = -1;
        try {
            for (std::size_t k = 1; k <= o.maxPeriods; ++k) {
                map.advance(y.data(), 1);
                int hit = -1;
                for (const auto& [p, l] : marks) if (distance(map, y, *p) < r) { hit = l; break; }
                if (hit >= 0 && hit == lab) {
                    if (++run >= o.hold) { out.time[i] = first; out.label[i] = lab; return; }
                } else if (hit >= 0) {
                    lab = hit; first = (long long)k; run = 1;
                    if (o.hold <= 1) { out.time[i] = first; out.label[i] = lab; return; }
                } else {
                    lab = -1; run = 0;
                }
            }
        } catch (const std::runtime_error&) {
        }
    };
    const std::size_t threads = std::max<std::size_t>(1, std::min(o.threads, starts.size()));
    if (threads == 1) { for (std::size_t i = 0; i < starts.size(); ++i) one(i); return out; }
    std::vector<std::thread> pool;
    for (std::size_t t = 0; t < threads; ++t)
        pool.emplace_back([&, t] { for (std::size_t i = t; i < starts.size(); i += threads) one(i); });
    for (auto& th : pool) th.join();
    return out;
}

EscapeRate escapeRate(const std::vector<long long>& times, double lowFraction, double highFraction) {
    EscapeRate out;
    std::vector<long long> t;
    for (const auto v : times) if (v >= 0) t.push_back(v); else ++out.unresolved;
    out.resolved = t.size();
    if (t.empty()) return out;
    std::sort(t.begin(), t.end());
    out.maximum = double(t.back());
    double sum = 0;
    for (const auto v : t) sum += double(v);
    out.mean = sum / double(t.size());
    out.survival.resize(std::size_t(t.back()) + 1);
    std::size_t j = 0;
    for (std::size_t k = 0; k < out.survival.size(); ++k) {
        while (j < t.size() && t[j] <= (long long)k) ++j;
        out.survival[k] = double(t.size() - j) / double(t.size());
    }
    const double low = std::max(lowFraction, 30.0 / double(t.size()));
    double sx = 0, sy = 0, sxx = 0, sxy = 0, m = 0;
    for (std::size_t k = 0; k < out.survival.size(); ++k) {
        const double s = out.survival[k];
        if (!(s < highFraction && s > low)) continue;
        sx += double(k); sy += std::log(s); sxx += double(k) * double(k); sxy += double(k) * std::log(s); m += 1;
    }
    if (m > 5 && m * sxx - sx * sx > 0) out.kappa = -(m * sxy - sx * sy) / (m * sxx - sx * sx);
    return out;
}

std::vector<std::vector<double>> randomStates(const std::vector<double>& low, const std::vector<double>& high, std::size_t count,
                                              std::uint64_t seed) {
    if (low.size() != high.size() || low.empty()) throw std::invalid_argument("random states: box bounds");
    std::mt19937_64 rng(seed);
    std::vector<std::vector<double>> out(count, std::vector<double>(low.size()));
    for (auto& x : out)
        for (std::size_t c = 0; c < low.size(); ++c) x[c] = std::uniform_real_distribution<double>(low[c], high[c])(rng);
    return out;
}

Uncertainty basinUncertainty(const TaylorPeriodMap& map, const std::vector<Attractor>& attractors, const UncertaintyOptions& o) {
    if (o.component >= map.dimension()) throw std::invalid_argument("basin uncertainty: component");
    Uncertainty out;
    out.shifts = o.shifts;
    if (out.shifts.empty()) for (int i = 0; i <= 10; ++i) out.shifts.push_back(std::pow(10.0, -1.0 - 0.5 * i));
    const auto base = randomStates(o.low, o.high, o.samples, o.seed);
    const auto l0 = attractorEntryTimes(map, attractors, base, o.entry).label;
    for (const double e : out.shifts) {
        auto plus = base, minus = base;
        for (auto& x : plus) x[o.component] += e;
        for (auto& x : minus) x[o.component] -= e;
        const auto lp = attractorEntryTimes(map, attractors, plus, o.entry).label;
        const auto lm = attractorEntryTimes(map, attractors, minus, o.entry).label;
        std::size_t c = 0;
        for (std::size_t i = 0; i < base.size(); ++i) c += (lp[i] != l0[i] || lm[i] != l0[i]) ? 1 : 0;
        out.uncertain.push_back(c);
        out.fractions.push_back(double(c) / double(base.size()));
    }
    // Weighted least squares of ln f on ln eps, weights = counts (Poisson), as unc2.py.
    double W = 0, mx = 0, my = 0;
    for (std::size_t i = 0; i < out.shifts.size(); ++i)
        if (out.uncertain[i] >= o.minCount) {
            const double w = double(out.uncertain[i]);
            W += w; mx += w * std::log(out.shifts[i]); my += w * std::log(out.fractions[i]); ++out.pointsUsed;
        }
    if (out.pointsUsed < 3) return out;
    mx /= W; my /= W;
    double sxx = 0, sxy = 0;
    for (std::size_t i = 0; i < out.shifts.size(); ++i)
        if (out.uncertain[i] >= o.minCount) {
            const double w = double(out.uncertain[i]), dx = std::log(out.shifts[i]) - mx;
            sxx += w * dx * dx; sxy += w * dx * (std::log(out.fractions[i]) - my);
        }
    out.exponent = sxy / sxx;
    out.standardError = 1 / std::sqrt(sxx);
    return out;
}

Lifetimes transientLifetimes(const EntryTimes& e) {
    Lifetimes out;
    std::vector<double> t;
    for (const auto v : e.time) if (v >= 0) t.push_back(double(v)); else ++out.unfinished;
    out.finished = t.size();
    if (t.empty()) return out;
    double s = 0, ss = 0;
    for (const double v : t) { s += v; ss += v * v; }
    out.mean = s / double(t.size());
    out.standardError = std::sqrt(std::max(0.0, ss / double(t.size()) - out.mean * out.mean) / double(t.size()));
    std::nth_element(t.begin(), t.begin() + std::ptrdiff_t(t.size() / 2), t.end());
    out.median = t[t.size() / 2];
    return out;
}

}  // namespace dynsyslab::core
