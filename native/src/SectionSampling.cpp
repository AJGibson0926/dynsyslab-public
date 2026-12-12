// Stroboscopic and Poincare section samples of a forced orbit (core/SectionSampling.hpp).
#include <dynsyslab/core/SectionSampling.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

// Output grid of cycles [firstCycle, firstCycle + cycles): samplesPerCycle points per cycle, both ends.
// Times are computed from the cycle index so that block boundaries coincide exactly.
std::vector<double> cycleGrid(double t0, double period, std::size_t firstCycle, std::size_t cycles,
                              std::size_t perCycle) {
    std::vector<double> grid(cycles * perCycle + 1);
    for (std::size_t k = 0; k < grid.size(); ++k)
        grid[k] = t0 + period * (static_cast<double>(firstCycle * perCycle + k) / static_cast<double>(perCycle));
    return grid;
}

// Adaptive transient (SectionSampling.hpp, TransientConvergence): keeps the last stroboscopic states and
// reports the smallest period p <= maximumPeriod that every state of the confirmation window repeats.
class ConvergenceDetector {
public:
    ConvergenceDetector(const TransientConvergence& rule, std::size_t dimension)
        : rule_(rule), dimension_(dimension),
          keep_(std::max<std::size_t>(1, rule.maximumPeriod) + std::max(rule.maximumPeriod, rule.confirmCycles)) {}

    // The state at whole cycle `cycle`; returns the period found, 0 while not converged.
    std::size_t add(std::size_t cycle, const double* state) {
        history_.emplace_back(state, state + dimension_);
        if (history_.size() > keep_) history_.erase(history_.begin());
        if (cycle < rule_.minimumCycles) return 0;
        for (std::size_t period = 1; period <= rule_.maximumPeriod; ++period) {
            const std::size_t window = std::max(period, rule_.confirmCycles);
            if (history_.size() < window + period) break;
            bool repeats = true;
            for (std::size_t back = 0; repeats && back < window; ++back) {
                const auto& now = history_[history_.size() - 1 - back];
                const auto& before = history_[history_.size() - 1 - back - period];
                for (std::size_t i = 0; repeats && i < dimension_; ++i) {
                    const double wrap = i < rule_.wrapPeriods.size() ? rule_.wrapPeriods[i] : 0.0;
                    const double difference = wrapToPeriod(now[i] - before[i], wrap);
                    // The scale of a wrapped component is its wrapped value (a rotating angle grows).
                    const double scale = std::abs(wrapToPeriod(now[i], wrap));
                    repeats = std::abs(difference) <= rule_.tolerance * (1.0 + scale);
                }
            }
            if (repeats) return period;
        }
        return 0;
    }

private:
    TransientConvergence rule_;
    std::size_t dimension_;
    std::size_t keep_;
    std::vector<std::vector<double>> history_;
};

void accumulate(IntegrationStatistics& total, const IntegrationStatistics& part) {
    total.acceptedSteps += part.acceptedSteps; total.rejectedSteps += part.rejectedSteps;
    total.rightHandSideCalls += part.rightHandSideCalls; total.controllerCalls += part.controllerCalls;
    total.methodSwitches += part.methodSwitches;
}

// One short integration from (t0, x0) to t1 > t0 with the run's method and tolerances.
std::vector<double> advance(ODESystem& system, const std::vector<double>& x0, double t0, double t1,
                            const IntegrationOptions& base, const ExecutionContext* execution) {
    IntegrationOptions options = base;
    options.initialTime = t0; options.finalTime = t1; options.outputTimes = {t0, t1};
    options.outputStep = t1 - t0; options.checkpoint = {}; options.checkpointInterval = 0.0;
    const auto solution = integrate(system, x0, 1, options, {}, {}, execution);
    const auto* end = solution.state(0, solution.sampleCount - 1);
    return {end, end + x0.size()};
}

// Crossing of x[c] = value inside (ta, tb]: a cubic Hermite guess from the sampled states and vector
// fields (Hairer, Norsett & Wanner 1993, sec. II.6), then Newton steps on g(t) = x_c(t) - value along
// the integrated flow, g'(t) = f_c(t, x(t)) (Shampine & Thompson 2000).
std::pair<double, std::vector<double>> locateCrossing(ODESystem& system, double ta, const double* xa,
    double tb, const double* xb, std::size_t dimension, const SectionSampling& sampling,
    const IntegrationOptions& options, const ExecutionContext* execution) {
    const std::size_t c = sampling.component;
    std::vector<double> fa(dimension), fb(dimension);
    system.rhs(ta, xa, fa.data());
    system.rhs(tb, xb, fb.data());
    const double h = tb - ta;
    const auto hermite = [&](double s, std::size_t i) {
        const double s2 = s * s, s3 = s2 * s;
        return (2 * s3 - 3 * s2 + 1) * xa[i] + (s3 - 2 * s2 + s) * h * fa[i]
             + (-2 * s3 + 3 * s2) * xb[i] + (s3 - s2) * h * fb[i];
    };
    // Illinois regula falsi on the bracketing cubic.
    double s0 = 0.0, s1 = 1.0, g0 = xa[c] - sampling.value, g1 = xb[c] - sampling.value;
    double s = g1 == 0.0 ? 1.0 : 0.5;
    if (g1 != 0.0) {
        int side = 0;
        for (int iteration = 0; iteration < 80; ++iteration) {
            s = (s0 * g1 - s1 * g0) / (g1 - g0);
            if (!(s > s0 && s < s1)) s = 0.5 * (s0 + s1);
            const double g = hermite(s, c) - sampling.value;
            if (g == 0.0 || s1 - s0 < 1e-15) break;
            if ((g > 0) == (g1 > 0)) { s1 = s; g1 = g; if (side == -1) g0 *= 0.5; side = -1; }
            else { s0 = s; g0 = g; if (side == 1) g1 *= 0.5; side = 1; }
        }
    }
    std::vector<double> start(xa, xa + dimension), state(dimension), field(dimension);
    double t = ta + s * h;
    for (int newton = 0; newton < 5; ++newton) {
        state = t - ta > 1e-14 * h ? advance(system, start, ta, t, options, execution) : start;
        system.rhs(t, state.data(), field.data());
        if (!(std::abs(field[c]) > 0.0)) break;
        const double step = -(state[c] - sampling.value) / field[c];
        const double next = std::clamp(t + step, ta, tb);
        if (std::abs(next - t) <= 1e-13 * h) { t = next; break; }
        t = next;
    }
    if (t - ta > 1e-14 * h) state = advance(system, start, ta, t, options, execution);
    else state = start;
    return {t, std::move(state)};
}

bool crosses(double before, double after, int direction) {
    const bool up = before < 0.0 && after >= 0.0, down = before > 0.0 && after <= 0.0;
    return direction > 0 ? up : direction < 0 ? down : up || down;
}

}  // namespace

double wrapToPeriod(double x, double period) {
    if (!(period > 0.0) || !std::isfinite(x)) return x;
    return x - period * std::floor(x / period + 0.5);
}

SectionSamples sampleSection(ODESystem& system, const std::vector<double>& initialState, double initialTime,
                             const IntegrationOptions& options, const SectionSampling& sampling,
                             const ExecutionContext* execution, const std::function<void(double)>& progress) {
    const std::size_t dimension = system.descriptor().stateDimension;
    if (initialState.size() != dimension) throw std::invalid_argument("section sampling: initial state dimension");
    if (!(sampling.period > 0.0) || !std::isfinite(sampling.period))
        throw std::invalid_argument("section sampling needs a positive forcing period");
    if (sampling.retainedCycles < 1) throw std::invalid_argument("section sampling needs retained cycles");
    if (sampling.samplesPerCycle < 1 || sampling.cyclesPerBlock < 1)
        throw std::invalid_argument("section sampling needs samples per cycle and cycles per block >= 1");
    if (sampling.mode == SectionMode::poincare && sampling.component >= dimension)
        throw std::invalid_argument("Poincare section component lies outside the state");
    // Integrations are cancelled through the caller's probe, but report no progress of their own.
    ExecutionContext quiet;
    if (execution) { quiet.limits = execution->limits; quiet.cancellation = execution->cancellation; }
    const ExecutionContext* probe = execution ? &quiet : nullptr;

    SectionSamples result;
    // The transient's end moves earlier when an adaptive transient converges; the retained cycles follow it.
    std::size_t transientEnd = sampling.transientCycles;
    std::size_t total = transientEnd + sampling.retainedCycles;
    const std::size_t spc = sampling.samplesPerCycle;
    const bool adaptive = sampling.convergence.enabled && transientEnd > 0;
    ConvergenceDetector detector(sampling.convergence, dimension);
    if (adaptive) (void)detector.add(0, initialState.data());
    std::vector<double> state = initialState;
    double time = initialTime;
    for (std::size_t cycle = 0; cycle < total;) {
        if (execution) execution->checkpoint();
        // Blocks never straddle the transient/retained boundary; a converging transient uses short blocks.
        const std::size_t boundary = cycle < transientEnd ? transientEnd : total;
        const bool retained = cycle >= transientEnd;
        const std::size_t blockCycles = adaptive && !retained
            ? std::min(sampling.cyclesPerBlock, std::max<std::size_t>(1, sampling.convergence.checkBlockCycles))
            : sampling.cyclesPerBlock;
        const std::size_t cycles = std::min(blockCycles, boundary - cycle);
        IntegrationOptions block = options;
        block.outputTimes = cycleGrid(initialTime, sampling.period, cycle, cycles, spc);
        block.initialTime = block.outputTimes.front(); block.finalTime = block.outputTimes.back();
        block.outputStep = sampling.period / static_cast<double>(spc);
        block.checkpoint = {}; block.checkpointInterval = 0.0;
        block.truncateOnFailure = false; block.keepPartialHistoryOnFailure = true;
        NativeSolution solution;
        try { solution = integrate(system, state, 1, block, {}, {}, probe); }
        catch (const ExecutionCancelled&) { throw; }
        catch (const IntegrationFailure& failure) {
            solution = failure.partial();
            result.termination = failure.what();
        } catch (const std::exception& error) {
            result.termination = error.what();
        }
        accumulate(result.statistics, solution.statistics);
        const std::size_t rows = solution.trajectoryCount == 0 ? 0
            : (result.termination.empty() ? solution.sampleCount
               : (solution.completedSamples.empty() ? 0 : solution.completedSamples.front()));
        if (retained) {
            for (std::size_t k = 1; k < rows; ++k) {
                const double* before = solution.state(0, k - 1);
                const double* after = solution.state(0, k);
                if (sampling.mode == SectionMode::stroboscopic) {
                    if (k % spc) continue;
                    result.times.push_back(solution.time[k]);
                    result.states.insert(result.states.end(), after, after + dimension);
                } else if (crosses(before[sampling.component] - sampling.value,
                                   after[sampling.component] - sampling.value, sampling.direction)) {
                    auto [at, crossing] = locateCrossing(system, solution.time[k - 1], before, solution.time[k],
                                                         after, dimension, sampling, block, probe);
                    result.times.push_back(at);
                    result.states.insert(result.states.end(), crossing.begin(), crossing.end());
                }
            }
        } else if (adaptive) {
            // Check each whole cycle of the block; on convergence the transient ends at that cycle and
            // the rest of the block is discarded (at most checkBlockCycles - 1 cycles).
            std::size_t converged = 0, at = 0;
            for (std::size_t k = spc; k < rows && !converged; k += spc) {
                at = cycle + k / spc;
                converged = detector.add(at, solution.state(0, k));
            }
            if (converged) {
                const std::size_t row = (at - cycle) * spc;
                const double* settled = solution.state(0, row);
                state.assign(settled, settled + dimension);
                time = solution.time[row];
                transientEnd = at;
                total = transientEnd + sampling.retainedCycles;
                result.convergedPeriod = converged;
                result.termination.clear();  // a failure later in the block lies in the discarded part
                cycle = at;
                result.cyclesCompleted = cycle;
                if (progress) progress(static_cast<double>(cycle) / static_cast<double>(total));
                continue;
            }
        }
        if (rows > 0) {
            const double* last = solution.state(0, rows - 1);
            state.assign(last, last + dimension);
            time = solution.time[rows - 1];
            result.cyclesCompleted = cycle + (rows - 1) / spc;
        }
        if (!result.termination.empty()) break;
        cycle += cycles;
        result.cyclesCompleted = cycle;
        if (progress) progress(static_cast<double>(cycle) / static_cast<double>(total));
    }
    result.transientCycles = std::min(transientEnd, result.cyclesCompleted);
    result.finalState = std::move(state);
    result.finalTime = time;
    return result;
}

}  // namespace dynsyslab::core
