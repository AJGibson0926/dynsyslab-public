#pragma once
#include <dynsyslab/core/HistoryObservation.hpp>
#include <dynsyslab/core/InputAffineSensor.hpp>
#include <dynsyslab/core/Integrator.hpp>
#include <dynsyslab/core/KoopmanModel.hpp>
#include <dynsyslab/core/LQR.hpp>
#include <dynsyslab/core/System.hpp>
#include <memory>
namespace dynsyslab::workflow::detail {
// Simulator measurement adapter only: the controller receives coordinates, not x.
// With `sensor` (settings "sensor_feedthrough", SensorBinding.hpp) each sample is the raw sensor
// y = h(x) + d u_prev s(x), u_prev the input this law returned at the previous sample (the held input
// under a sampled clock; Astrom & Murray, Feedback Systems, 2008). Without it, y = h(x).
dynsyslab::core::ScalarControlLaw historyControlLaw(
    dynsyslab::core::ScalarControlLaw coordinateLaw,
    dynsyslab::core::FrozenHistoryTransform transform,
    dynsyslab::core::Observable measurement,std::size_t streams,double warmupInput,
    std::shared_ptr<const dynsyslab::core::InputAffineSensor> sensor={});
template<class Controller>
dynsyslab::core::ScalarControlLaw coordinateControllerBank(
    const Controller& prototype,std::size_t count) {
    auto controllers=std::make_shared<std::vector<Controller>>(count,prototype);
    return [controllers](std::size_t stream,double time,const double* q) {
        return controllers->at(stream).valueFromCoordinates(time,q).front();
    };
}

// d(xi)/d(y_newest) for xi = (U^T h)/sigma with h ordered oldest to newest.
std::vector<double> newestSampleWeights(const dynsyslab::core::FrozenHistoryTransform& transform);

// control_representation "history_exact": state-informed input map
//   B_psi = grad_xi psi(xi) * m_newest * (dy/dx g(x)),
// the history-coordinate analogue of the exact state-Jacobian map. The law
// still forms xi causally from the measured observable; it additionally reads
// the simulator state for L_g y, so it is not a measurement-only controller.
dynsyslab::core::ScalarControlLaw historyExactControlLaw(
    std::shared_ptr<const dynsyslab::core::KoopmanLQRController> controller,
    std::shared_ptr<const dynsyslab::core::KoopmanModel> model,
    dynsyslab::core::FrozenHistoryTransform transform,
    dynsyslab::core::Observable measurement,
    std::shared_ptr<const dynsyslab::core::ODESystem> system,
    std::size_t streams,double warmupInput);

// The history_exact law as a function of the coordinates and the state, without the measured window, and its map's first
// mode: for first-order analysis (tracking_prediction, HistoryTrackingPrediction.hpp).
struct HistoryExactParts {
    std::function<double(double, const double*, const double*)> law;
    std::function<std::complex<double>(const double*, const double*)> inputMap;
};
HistoryExactParts historyExactParts(std::shared_ptr<const dynsyslab::core::KoopmanLQRController> controller,
    std::shared_ptr<const dynsyslab::core::KoopmanModel> model, dynsyslab::core::FrozenHistoryTransform transform,
    dynsyslab::core::Observable measurement, std::shared_ptr<const dynsyslab::core::ODESystem> system);

// KLQR on a causal-history K-ROM whose constant map carries an input memory (input_map "input_memory"): the
// estimate psihat = psi(xi) read from the measured window misses the effect of the inputs inside the window,
// psihat_k = psi_k + sum_l F_l u_{k-l}; the law subtracts that sum with the inputs it applied, then feeds back.
// Measurement-only (research/rpe-echo-xi-koopman-2026-12-03/REPORT.md, sec. 4).
dynsyslab::core::ScalarControlLaw historyMemoryControlLaw(
    std::shared_ptr<const dynsyslab::core::KoopmanLQRController> controller,
    std::shared_ptr<const dynsyslab::core::KoopmanModel> model,
    dynsyslab::core::FrozenHistoryTransform transform,
    dynsyslab::core::Observable measurement,
    std::vector<std::complex<double>> memory,
    std::size_t streams,double warmupInput);

// History-coordinate reference: xi_ref(t_k) is the frozen projection of the
// measured observable along the state target, sampled on the transform clock.
// Before t = 0 the state target is evaluated at t = 0 (its rest/initial state).
dynsyslab::core::StateTargetFunction historyCoordinateTarget(
    dynsyslab::core::StateTargetFunction stateTarget,
    dynsyslab::core::FrozenHistoryTransform transform,
    dynsyslab::core::Observable measurement);
}
