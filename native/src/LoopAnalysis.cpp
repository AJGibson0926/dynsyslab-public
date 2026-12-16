// Feedback analysis with a given controller and root locus; references in LoopAnalysis.hpp.
#include <dynsyslab/core/LoopAnalysis.hpp>
#include <dynsyslab/core/TransferFunction.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using Cx = std::complex<double>;
constexpr double kPi = 3.14159265358979323846;
constexpr std::size_t kMaximumGrid = 2000000;

struct Sample {
    std::vector<Cx> plant, controller;
    Cx loop{};
};

void check(const StateSpaceModel& plant, const FeedbackController& c) {
    if (plant.domain != TimeDomain::continuous) throw std::invalid_argument("feedback analysis is continuous-time");
    if (plant.inputs != 1 || !plant.outputs || !plant.states)
        throw std::invalid_argument("feedback analysis needs a single-input plant with states and outputs");
    const std::size_t p = plant.outputs;
    const auto& r = c.rational;
    if (r.states) {
        if (r.inputs != p || r.outputs != 1) throw std::invalid_argument("controller must map the plant outputs to the input");
    } else if (!r.D.empty() && r.D.size() != p)
        throw std::invalid_argument("static controller gain must have one entry per plant output");
    for (const auto& tap : c.taps) {
        if (!(tap.delay >= 0) || !std::isfinite(tap.delay) || tap.gain.size() != p)
            throw std::invalid_argument("delay taps need a nonnegative delay and one gain per plant output");
        for (double g : tap.gain) if (!std::isfinite(g)) throw std::invalid_argument("delay tap gains must be finite");
    }
    if (!(c.inputDelay >= 0) || !std::isfinite(c.inputDelay)) throw std::invalid_argument("input delay must be nonnegative");
}

Sample evaluate(const StateSpaceModel& plant, const FeedbackController& c, double w) {
    const std::size_t p = plant.outputs;
    Sample s;
    s.plant = frequencyResponse(plant, {w}).response;
    s.controller.assign(p, Cx{});
    if (c.rational.states) s.controller = frequencyResponse(c.rational, {w}).response;
    else for (std::size_t i = 0; i < c.rational.D.size(); ++i) s.controller[i] = c.rational.D[i];
    for (const auto& tap : c.taps) {
        const Cx shift = std::polar(1.0, -w * tap.delay);
        for (std::size_t i = 0; i < p; ++i) s.controller[i] += tap.gain[i] * shift;
    }
    const Cx late = std::polar(1.0, -w * c.inputDelay);
    for (std::size_t i = 0; i < p; ++i) { s.controller[i] *= late; s.loop += s.controller[i] * s.plant[i]; }
    return s;
}

double turn(Cx from, Cx to) { return std::arg(to * std::conj(from)); }

// Frequencies from the low end of the pole-based grid until L has rolled off, fine enough for the delays, then
// refined until neither 1 + L (anywhere) nor L (near the unit circle) turns by more than 0.1 rad per step.
std::vector<double> grid(const StateSpaceModel& plant, const FeedbackController& c,
                         const std::function<Cx(double)>& value, std::size_t points, std::size_t integrators) {
    auto w = logarithmicFrequencyGrid(plant, std::max<std::size_t>(points, 16));
    // With poles at the origin, start where |L| is large so the Nyquist indentation is asymptotic.
    for (int k = 0; integrators && k < 600 && std::abs(value(w.front())) < 1e3; ++k)
        w.insert(w.begin(), w.front() * std::pow(10.0, -1.0 / 50.0));
    double scale = 0;
    if (c.rational.states) {
        for (const auto& pole : systemPoles(c.rational)) scale = std::max(scale, std::abs(pole));
        for (int k = 1; scale > 0 && k <= 100; ++k) {
            const double v = w.back() * std::pow(10.0, 1.0 / 50.0);
            if (v > 100 * scale) break;
            w.push_back(v);
        }
    }
    for (int decade = 0; decade < 12; ++decade) {
        bool settled = true;
        const double start = w.back();
        for (double f : {1.0, 1.3, 1.9, 2.7, 4.1}) settled = settled && std::abs(value(start * f)) <= 1e-3;
        if (settled) break;
        for (int k = 1; k <= 50; ++k) w.push_back(start * std::pow(10.0, k / 50.0));
    }
    double delay = c.inputDelay, longest = 0;
    for (const auto& tap : c.taps) longest = std::max(longest, tap.delay);
    delay += longest;
    if (delay > 0) {
        double top = w.front();
        for (double v : w) if (std::abs(value(v)) > 1e-2) top = v;
        const double step = 0.5 / delay;
        if (2 * top / step > double(kMaximumGrid)) throw std::invalid_argument("delays too long to resolve this loop");
        for (double v = step; v < 2 * top; v += step) w.push_back(v);
        std::sort(w.begin(), w.end());
        w.erase(std::unique(w.begin(), w.end()), w.end());
    }
    std::vector<double> out{w.front()};
    Cx last = value(w.front());
    for (std::size_t i = 1; i < w.size(); ++i) {
        std::vector<std::pair<double, Cx>> stack{{w[i], value(w[i])}};
        while (!stack.empty()) {
            const auto [v, l] = stack.back();
            const bool sharp = std::abs(turn(1.0 + last, 1.0 + l)) > 0.1 ||
                (std::abs(l) > 0.3 && std::abs(l) < 3.0 && std::abs(turn(last, l)) > 0.1);
            if (sharp && v - out.back() > 1e-9 * v) {
                const double mid = 0.5 * (v + out.back());
                stack.emplace_back(mid, value(mid));
                continue;
            }
            out.push_back(v); last = l; stack.pop_back();
            if (out.size() > kMaximumGrid) throw std::invalid_argument("loop response needs too fine a frequency grid");
        }
    }
    return out;
}

StateSpaceModel closed(const StateSpaceModel& loop, double k) {
    auto c = loop;
    const double d = loop.D.empty() ? 0.0 : loop.D[0];
    if (std::abs(1.0 + k * d) < 1e-12) throw std::invalid_argument("loop is ill-posed (1 + k D = 0)");
    for (std::size_t i = 0; i < c.states; ++i)
        for (std::size_t j = 0; j < c.states; ++j) c.A[i * c.states + j] -= loop.B[i] * k / (1.0 + k * d) * loop.C[j];
    return c;
}

double abscissa(const std::vector<Cx>& poles) {
    double a = -std::numeric_limits<double>::infinity();
    for (const auto& p : poles) a = std::max(a, p.real());
    return a;
}
}  // namespace

FeedbackController staticController(const std::vector<double>& gain) {
    FeedbackController c;
    c.rational.inputs = gain.size(); c.rational.outputs = 1; c.rational.D = gain;
    return c;
}

StateSpaceModel transferFunctionModel(const std::vector<double>& numerator, const std::vector<double>& denominator) {
    if (denominator.empty() || denominator.front() == 0.0) throw std::invalid_argument("denominator must lead with a nonzero coefficient");
    if (numerator.empty() || numerator.size() > denominator.size()) throw std::invalid_argument("transfer function must be proper");
    const std::size_t n = denominator.size() - 1;
    std::vector<double> a, b(n + 1, 0.0);
    for (double v : denominator) a.push_back(v / denominator.front());
    for (std::size_t i = 0; i < numerator.size(); ++i) b[n + 1 - numerator.size() + i] = numerator[i] / denominator.front();
    const double d = b[0];
    if (!n) { StateSpaceModel g; g.inputs = g.outputs = 1; g.D = {d}; return g; }
    std::vector<double> A(n * n, 0.0), B(n, 0.0), C(n);
    for (std::size_t j = 0; j < n; ++j) { A[j] = -a[j + 1]; C[j] = b[j + 1] - d * a[j + 1]; }
    for (std::size_t i = 1; i < n; ++i) A[i * n + i - 1] = 1.0;
    B[0] = 1.0;
    return makeStateSpace(std::move(A), std::move(B), std::move(C), {d}, n, 1, 1);
}

StateSpaceModel pidModel(double kp, double ki, double kd, double tf) {
    if (!(tf >= 0) || (kd != 0.0 && tf == 0.0)) throw std::invalid_argument("PID derivative needs a positive filter time");
    if (kd != 0.0 && ki != 0.0) return transferFunctionModel({kp * tf + kd, kp + ki * tf, ki}, {tf, 1.0, 0.0});
    if (kd != 0.0) return transferFunctionModel({kp * tf + kd, kp}, {tf, 1.0});
    if (ki != 0.0) return transferFunctionModel({kp, ki}, {1.0, 0.0});
    return transferFunctionModel({kp}, {1.0});
}

StateSpaceModel zeroPoleGainModel(const std::vector<Cx>& zeros, const std::vector<Cx>& poles, double gain) {
    auto numerator = polynomialFromRoots(zeros);
    for (double& v : numerator) v *= gain;
    return transferFunctionModel(numerator, polynomialFromRoots(poles));
}

std::vector<double> zieglerNichols(const std::string& type, double ku, double tu) {
    if (!(ku > 0) || !(tu > 0)) throw std::invalid_argument("Ziegler-Nichols needs positive ultimate gain and period");
    if (type == "p") return {0.5 * ku, 0.0, 0.0};
    if (type == "pi") return {0.45 * ku, 0.54 * ku / tu, 0.0};
    if (type == "pid") return {0.6 * ku, 1.2 * ku / tu, 0.075 * ku * tu};
    throw std::invalid_argument("Ziegler-Nichols type is p, pi or pid");
}

StateSpaceModel referenceLoop(const StateSpaceModel& plant, const FeedbackController& c,
                              const std::vector<double>& w) {
    check(plant, c);
    const std::size_t n = plant.states, p = plant.outputs, m = c.rational.states, N = n + m;
    if (!c.taps.empty() || c.inputDelay != 0.0) throw std::invalid_argument("step responses need a delay-free controller");
    for (double d : plant.D) if (d != 0.0) throw std::invalid_argument("step responses need a plant without feedthrough");
    if (w.size() != p) throw std::invalid_argument("reference weights need one entry per plant output");
    std::vector<double> Dc = c.rational.D;
    Dc.resize(p, 0.0);
    // u = Cc xc + Dc (w r - C x) = Ux [x; xc] + Ur r
    std::vector<double> Ux(N, 0.0);
    double Ur = 0.0;
    for (std::size_t i = 0; i < p; ++i) {
        Ur += Dc[i] * w[i];
        for (std::size_t j = 0; j < n; ++j) Ux[j] -= Dc[i] * plant.C[i * n + j];
    }
    for (std::size_t j = 0; j < m; ++j) Ux[n + j] = c.rational.C[j];
    std::vector<double> A(N * N, 0.0), B(N * 2, 0.0), C((p + 1) * N, 0.0), D((p + 1) * 2, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < N; ++j) A[i * N + j] = (j < n ? plant.A[i * n + j] : 0.0) + plant.B[i] * Ux[j];
        B[i * 2] = plant.B[i] * Ur;
        B[i * 2 + 1] = plant.B[i];
    }
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t r = 0; r < p; ++r) {
            const double bc = c.rational.B[i * p + r];
            B[(n + i) * 2] += bc * w[r];
            for (std::size_t j = 0; j < n; ++j) A[(n + i) * N + j] -= bc * plant.C[r * n + j];
        }
        for (std::size_t j = 0; j < m; ++j) A[(n + i) * N + n + j] = c.rational.A[i * m + j];
    }
    for (std::size_t r = 0; r < p; ++r)
        for (std::size_t j = 0; j < n; ++j) C[r * N + j] = plant.C[r * n + j];
    for (std::size_t j = 0; j < N; ++j) C[p * N + j] = Ux[j];
    D[p * 2] = Ur;
    D[p * 2 + 1] = 1.0;  // the recorded u is the plant input, disturbance included
    return makeStateSpace(std::move(A), std::move(B), std::move(C), std::move(D), N, 2, p + 1);
}

namespace {
// Closed-loop poles of a strictly proper loop with a delay: Newton's method on det M(s) = 0, M = sI - A + B C e^{-sT}, whose
// step is -1 / trace(M^-1 M') (Jacobi's formula), following each delay-free pole while T grows from 0 in small steps. A real
// pole may meet another real one and leave the axis, which real iterates cannot follow: each stage starts just off the axis.
std::vector<Cx> delayedPoles(const StateSpaceModel& loop, std::vector<Cx> poles, double delay) {
    const std::size_t n = loop.states;
    std::vector<Cx> found;
    const auto listed = [&](Cx s) {
        return std::any_of(found.begin(), found.end(), [&](Cx other) { return std::abs(other - s) < 1e-7 * std::max(1.0, std::abs(s)); });
    };
    for (auto pole : poles) {
        constexpr int stages = 32;
        bool converged = false;
        for (int stage = 1; stage <= stages; ++stage) {
            const double T = delay * stage / stages;
            Cx s = pole;
            if (s.imag() == 0) s += Cx(0, 1e-3 * std::max(1.0, std::abs(s)));
            converged = false;
            for (int step = 0; step < 60; ++step) {
                const Cx phase = std::exp(-s * T);
                // [M | M'] reduced by Gauss-Jordan elimination; the trace of the right block is the sum wanted.
                std::vector<Cx> M(2 * n * n);
                for (std::size_t i = 0; i < n; ++i)
                    for (std::size_t j = 0; j < n; ++j) {
                        const double bc = loop.B[i] * loop.C[j], unit = i == j;
                        M[i * 2 * n + j] = s * unit - loop.A[i * n + j] + bc * phase;
                        M[i * 2 * n + n + j] = unit - T * bc * phase;
                    }
                bool root = false;
                for (std::size_t k = 0; k < n && !root; ++k) {
                    std::size_t pivot = k;
                    for (std::size_t i = k + 1; i < n; ++i) if (std::abs(M[i * 2 * n + k]) > std::abs(M[pivot * 2 * n + k])) pivot = i;
                    if (std::abs(M[pivot * 2 * n + k]) < 1e-300) { root = true; break; }
                    for (std::size_t j = 0; j < 2 * n; ++j) std::swap(M[k * 2 * n + j], M[pivot * 2 * n + j]);
                    const Cx scale = 1.0 / M[k * 2 * n + k];
                    for (std::size_t j = k; j < 2 * n; ++j) M[k * 2 * n + j] *= scale;
                    for (std::size_t i = 0; i < n; ++i) if (i != k) {
                        const Cx factor = M[i * 2 * n + k];
                        for (std::size_t j = k; j < 2 * n; ++j) M[i * 2 * n + j] -= factor * M[k * 2 * n + j];
                    }
                }
                if (root) { converged = true; break; }
                Cx trace = 0;
                for (std::size_t i = 0; i < n; ++i) trace += M[i * 2 * n + n + i];
                const Cx move = 1.0 / trace;
                if (!std::isfinite(move.real()) || !std::isfinite(move.imag())) break;
                s -= move;
                if (std::abs(move) < 1e-11 * std::max(1.0, std::abs(s))) { converged = true; break; }
            }
            if (!converged) break;
            pole = std::abs(s.imag()) < 1e-8 * std::max(1.0, std::abs(s)) ? Cx(s.real(), 0) : s;
        }
        if (!converged) continue;  // not listed rather than listed wrongly
        if (!listed(pole)) found.push_back(pole);
        if (pole.imag() != 0 && !listed(std::conj(pole))) found.push_back(std::conj(pole));
    }
    return found;
}
}  // namespace

FeedbackAnalysis analyzeFeedback(const StateSpaceModel& plant, const FeedbackController& c, std::size_t points) {
    check(plant, c);
    const std::size_t p = plant.outputs;
    FeedbackAnalysis out;
    out.outputs = p;
    out.rational = c.taps.empty() && c.inputDelay == 0.0;
    const auto value = [&](double w) { return evaluate(plant, c, w).loop; };
    std::vector<Cx> poles = systemPoles(plant);
    if (c.rational.states) {
        out.controllerPoles = systemPoles(c.rational);
        poles.insert(poles.end(), out.controllerPoles.begin(), out.controllerPoles.end());
    }
    bool onAxis = false;
    std::size_t integrators = 0;
    for (const auto& s : poles) {
        const double band = 1e-9 * std::max(1.0, std::abs(s));
        if (s.real() > band) ++out.openLoopUnstablePoles;
        else if (s.real() >= -band) {
            if (std::abs(s) <= 1e-7) ++integrators;
            else onAxis = true;
        }
    }
    const auto w = grid(plant, c, value, points, integrators);

    // L(inf) and L(0) close the Nyquist curve.
    double direct = 0;
    for (std::size_t i = 0; i < p; ++i)
        direct += (c.rational.D.empty() ? 0.0 : c.rational.D[i]) * (plant.D.empty() ? 0.0 : plant.D[i]);
    double delayedDirect = 0;
    for (const auto& tap : c.taps) for (std::size_t i = 0; i < p; ++i)
        delayedDirect += std::abs(tap.gain[i] * (plant.D.empty() ? 0.0 : plant.D[i]));
    if (!out.rational && (std::abs(direct) > 0 || delayedDirect > 0))
        throw std::invalid_argument("a delayed loop must be strictly proper");
    out.loop = marginsFromResponse(value, w, direct);

    for (std::size_t k = 0; k < w.size(); ++k) {
        const auto s = evaluate(plant, c, w[k]);
        const Cx S = 1.0 / (1.0 + s.loop);
        out.sensitivity.push_back(S);
        out.complementarySensitivity.push_back(s.loop * S);
        for (std::size_t i = 0; i < p; ++i) {
            out.plant.push_back(s.plant[i]);
            out.controller.push_back(s.controller[i]);
            out.loadSensitivity.push_back(s.plant[i] * S);
            out.controlSensitivity.push_back(s.controller[i] * S);
        }
    }

    if (c.taps.empty()) {
        auto compensator = c.rational;
        if (!compensator.states) {
            compensator.D.resize(p, 0.0);
            compensator.inputs = p; compensator.outputs = 1;
        }
        if (compensator.D.empty()) compensator.D.assign(p, 0.0);
        for (double& v : compensator.C) v = -v;  // outputFeedbackInputLoop takes u = C_K y
        for (double& v : compensator.D) v = -v;
        out.loopModel = outputFeedbackInputLoop(plant, compensator);
        const auto tf = transferFunction(out.loopModel, 0, 0);
        out.openLoopPoles = tf.poles;
        out.openLoopZeros = tf.zeros;
        if (!out.rational) out.closedLoopPoles = delayedPoles(out.loopModel, systemPoles(closed(out.loopModel, 1.0)), c.inputDelay);
    } else out.openLoopPoles = poles;
    if (out.rational) {
        out.closedLoopPoles = systemPoles(closed(out.loopModel, 1.0));
        bool marginal = false;  // a pole on the imaginary axis: not unstable, not asymptotically stable
        for (const auto& s : out.closedLoopPoles) {
            const double band = 1e-9 * std::max(1.0, std::abs(s));
            out.closedLoopUnstablePoles += s.real() > band;
            marginal = marginal || std::abs(s.real()) <= band;
        }
        out.loop.closedLoopStable = out.closedLoopUnstablePoles == 0 && !marginal;
    } else {
        if (onAxis) throw std::invalid_argument("delayed loop with an open-loop pole on the imaginary axis away from zero");
        // Z = P - (change of arg(1 + L(jw)) over 0 < w < inf) / pi.
        // Poles at the origin are indented to the right: their quarter circle turns 1 + L by -m pi / 2.
        if (integrators && std::abs(out.loop.response.front()) < 1e2)
            throw std::invalid_argument("delayed loop whose integrator is cancelled: remove the common pole and zero");
        Cx last = integrators ? 1.0 + out.loop.response.front() : 1.0 + Cx(evaluate(plant, c, 0.0).loop.real(), 0.0);
        double change = -double(integrators) * kPi / 2.0;
        if (integrators) {
            // The quarter circles end where L is its integrators alone, (along +-1/(j w)^m); the lowest frequency of the
            // curve need not be low enough for that, so go on down until 1 + L has that direction.
            std::vector<Cx> below;
            double at = w.front();
            const auto off = [&](Cx z) { return integrators % 2 ? std::abs(z.real()) / std::abs(z) : std::abs(z.imag()) / std::abs(z); };
            for (int k = 0; k < 60 && off(below.empty() ? last : below.back()) > 0.02; ++k) below.push_back(1.0 + evaluate(plant, c, at /= 2).loop);
            if (!below.empty()) {
                const Cx first = last;
                last = below.back();
                for (auto z = below.rbegin(); z != below.rend(); ++z) { change += turn(last, *z); last = *z; }
                change += turn(last, first);
                last = first;
            }
        }
        for (const auto& l : out.loop.response) { change += turn(last, 1.0 + l); last = 1.0 + l; }
        change += turn(last, Cx(1.0, 0.0));
        const double z = double(out.openLoopUnstablePoles) - change / kPi;
        if (std::abs(z - std::round(z)) > 0.05 || z < -0.5)
            throw std::runtime_error("Nyquist encirclement count did not close (loop passes too near -1)");
        out.closedLoopUnstablePoles = static_cast<std::size_t>(std::llround(std::max(z, 0.0)));
        out.loop.closedLoopStable = out.closedLoopUnstablePoles == 0;
    }
    if (!out.loop.closedLoopStable) out.loop.delayMargin = 0.0;
    return out;
}

RootLocus rootLocus(const StateSpaceModel& loop, std::vector<double> gains) {
    if (loop.inputs != 1 || loop.outputs != 1 || !loop.states) throw std::invalid_argument("root locus needs a SISO loop with states");
    if (gains.empty()) {
        gains.push_back(0.0);
        for (int k = 0; k < 400; ++k) gains.push_back(std::pow(10.0, -3.0 + 6.0 * k / 399.0));
    }
    for (double k : gains) if (!(k >= 0) || !std::isfinite(k)) throw std::invalid_argument("root locus gains must be nonnegative");
    std::sort(gains.begin(), gains.end());
    RootLocus out;
    out.gains = gains;
    out.order = loop.states;
    const auto poles = [&](double k) { return systemPoles(closed(loop, k)); };
    std::vector<Cx> previous, before;
    for (double k : gains) {
        auto now = poles(k);
        if (!previous.empty()) {  // greedy match to each branch's linear prediction
            std::vector<Cx> ordered(now.size());
            for (std::size_t i = 0; i < previous.size(); ++i) {
                const Cx guess = before.empty() ? previous[i] : previous[i] + 0.5 * (previous[i] - before[i]);
                const auto best = std::min_element(now.begin(), now.end(),
                    [&](Cx a, Cx b) { return std::abs(a - guess) < std::abs(b - guess); });
                ordered[i] = *best;
                now.erase(best);
            }
            now = std::move(ordered);
        }
        out.poles.insert(out.poles.end(), now.begin(), now.end());
        before = previous;
        previous = std::move(now);
    }
    const auto stable = [&](double k) { return abscissa(poles(k)) < 0; };
    const auto crossing = [&](double a, double b) {
        const bool at = stable(a);
        for (int i = 0; i < 60; ++i) { const double m = 0.5 * (a + b); if (stable(m) == at) a = m; else b = m; }
        return 0.5 * (a + b);
    };
    bool inside = stable(gains.front());
    double start = gains.front();
    for (std::size_t i = 1; i < gains.size(); ++i) {
        const bool now = stable(gains[i]);
        if (now == inside) continue;
        const double k = crossing(gains[i - 1], gains[i]);
        if (inside) out.stableGains.emplace_back(start, k); else start = k;
        inside = now;
    }
    if (inside) out.stableGains.emplace_back(start, gains.back());
    return out;
}

}  // namespace dynsyslab::core
