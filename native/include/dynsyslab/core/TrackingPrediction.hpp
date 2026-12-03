#pragma once
// What a feedback law will do on a known plant along a target, before it is run. The law u(t, x) is any memoryless policy (KLQR,
// KMPC, LQR, SDRE, with its feedforward, twist and cap), the plant x' = f(t, x, u).
//
//   first order  Along the target the law is u = u(t, x_d) - k(t) e, e = x - x_d, with the equivalent gains k = -du/dx. Everything
//                the eigenpairs, Q and R do to first order is in k and in u(t, x_d). e' = A e + d, A = df/dx + df/du du/dx,
//                d = f(x_d, u(t, x_d)) - x_d', is integrated exactly on each step. A clock holds u over each interval.
//   loop         damping D = tr(df/du k), the rate the feedback adds (one conjugate pair, scalar Q and R: in closed form in
//                docs/architecture/TRACKING_PREDICTION.md). With a clock T, D T < 2 (exact when frozen). Two states, one input: slow rate s, the decay
//                along the error direction the input leaves free once the fast one is gone (k e = 0); s < 0 grows.
//   exponent     the mean growth rate of e' = A e after the settling time. Negative: the target is exponentially attracting for
//                errors small enough. Positive: it is not.
//   bound        delta(t) with |e - e_1| <= delta for every run that starts within `initialRadius` (per state, in `scale`) of the
//                initial state, with any unknown input up to `disturbance`; e_1 is the first-order error. No run is computed
//                (TrackingBound.cpp; numerical: the remainder is sampled, time is stepped). Up to six states, without a clock.
//   path         the run from the initial state itself (CVODE BDF).
//   tube         a radius rho(t) that no run leaves which starts within rho(0) of the path, with any unknown extra input of size
//                `disturbance`: V = (x - x_p)' W^-1 (x - x_p), W' = A W + W A' + N along the path, and rho' is the largest
//                d(sqrt V)/dt on the tube's boundary (comparison principle; funnels of Tobenkin, Manchester & Tedrake 2011,
//                IFAC Proc. 44:9218-9223; Majumdar & Tedrake 2017, Int. J. Robot. Res. 36:947-982; contraction, Lohmiller & Slotine
//                1998, Automatica 34:683-696). The boundary is sampled, not enclosed by interval arithmetic, so it is a numerical
//                certificate. Up to two states, without a clock.
#include <dynsyslab/core/Integrator.hpp>

#include <functional>
#include <string>
#include <vector>

namespace dynsyslab::core {

struct TrackingOptions {
    double start{}, stop{30}, step{0.005};
    double settle{10};                  // errors and the exponent count from start + settle
    std::vector<double> initialState;
    std::vector<double> scale;          // one positive unit per state; empty: the target's rms deviation
    bool path{true}, tube{true}, bound{true};
    double initialRadius{1e-6};         // of the tube, in units of `scale`
    double disturbance{};               // size of an unknown input added to the law's, in input units
    std::size_t directions{32};         // points on the boundary of a two-state tube
};

struct TrackingPrediction {
    std::vector<double> time, target, targetRate;      // K, K x n, K x n
    std::vector<double> gains, inputError, unreachable;// K x m x n, K x m (law's input minus the one that keeps x_d, least squares), K (|d| left)
    std::vector<double> damping, slowRate;             // K; slowRate empty unless two states and one input
    std::vector<double> firstOrder;                    // K x n: e
    double exponent{};
    std::vector<double> offset;                        // K x n: delta; NaN after it ends
    double offsetEnd{};                                // NaN when it lasts
    bool hasOffset{};
    std::vector<double> scale;
    double sampleTime{};                               // 0 without a clock
    std::vector<double> path;                          // K x n, NaN after a failure
    std::string pathFailure;
    std::vector<double> radius, halfWidth;             // K, K x n, NaN after the tube ends
    double tubeEnd{};                                  // NaN when it lasts
    bool hasTube{};
};

// The policy is evaluated at trajectory 0. Throws when the law or the plant is undefined on the target itself.
[[nodiscard]] TrackingPrediction predictTracking(ODESystem& plant, const ControlPolicy& policy,
                                                 const std::function<std::vector<double>(double)>& target, const TrackingOptions& options);

}  // namespace dynsyslab::core
