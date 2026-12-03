// Laplace averages along trajectories (LaplaceAverage.hpp).
#include <dynsyslab/core/LaplaceAverage.hpp>

#include <dynsyslab/core/Integrator.hpp>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <thread>

namespace dynsyslab::core {

std::complex<double> laplaceAverage(ODESystem& system, const Observable& g, const LaplaceAverageOptions& o, const double* state) {
    const std::complex<double> none(std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN());
    const auto n = system.descriptor().stateDimension;
    IntegrationOptions io;
    io.finalTime = o.start + o.duration;
    io.outputStep = o.step;
    io.relativeTolerance = o.relativeTolerance;
    io.absoluteTolerance = o.absoluteTolerance;
    io.method = IntegrationMethod::dormandPrince853;
    io.truncateOnFailure = true;
    NativeSolution solved;
    try { solved = integrate(system, std::vector<double>(state, state + n), 1, io); } catch (const std::exception&) { return none; }
    if (solved.completedSamples.empty() || solved.completedSamples[0] < solved.sampleCount) return none;
    std::complex<double> sum = 0;
    double weight = 0;
    for (std::size_t k = 0; k < solved.sampleCount; ++k) {
        const double s = (solved.time[k] - o.start) / o.duration;
        if (s <= 0 || s >= 1) continue;
        const double w = std::exp(-1 / (s * (1 - s)));
        sum += w * (g.evaluate(solved.state(0, k)).front() - o.offset) * std::exp(-o.rate * solved.time[k]);
        weight += w;
    }
    return weight > 0 ? sum / weight : none;
}

GridField laplaceAverageField(const SystemConfiguration& configuration, const std::string& observable,
                              const LaplaceAverageOptions& options, DomainGrid grid) {
    if (!(options.duration > 0) || !(options.step > 0) || options.start < 0)
        throw std::invalid_argument("Laplace average: duration and step must be positive");
    if (createSystem(configuration)->observableCatalog().at(observable).outputDimension() != 1)
        throw std::invalid_argument("Laplace average: the measurement must be scalar");
    const auto points = grid.points();
    const std::size_t count = grid.size(), n = grid.dimension();
    std::vector<std::complex<double>> values(count);
    std::atomic<std::size_t> next{0};
    const auto work = [&] {
        const auto system = createSystem(configuration);
        const auto catalog = system->observableCatalog();
        const auto& g = catalog.at(observable);
        for (std::size_t k; (k = next++) < count;) values[k] = laplaceAverage(*system, g, options, points.data() + k * n);
    };
    std::vector<std::thread> threads;
    const auto workers = std::max(1u, std::min(16u, std::thread::hardware_concurrency()));
    for (unsigned t = 1; t < workers; ++t) threads.emplace_back(work);
    work();
    for (auto& t : threads) t.join();
    std::size_t at = 0;  // evaluateOnGrid visits the points in order
    return evaluateOnGrid([&](const double*) { return std::vector<std::complex<double>>{values[at++]}; }, 1, std::move(grid));
}

}  // namespace dynsyslab::core
