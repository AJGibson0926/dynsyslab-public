#pragma once
// A tracking certificate for a law that acts on one complex coordinate z(x) of a two-state plant, with the loop linearised
// along the target as its nominal loop (docs/architecture/TRACKING_PREDICTION.md, statement 14). It covers what the one-pair
// certificate (OnePairCertificate.hpp) cannot: z = psi / c(x), the eigenfunction without its twist, whose rate mu(x) depends on the
// state, and a loop rate that depends on the state.
//
// Plant x' = f(x) + g(x) u, law u(t, x), target x_d(t), z_d = z(x_d), b_d = (grad z . g)(x_d), nu = (z(x) - z_d)/b_d. Write
// nu' = F(t, nu) along the closed loop. With N(t) the derivative of F in nu on the target (a real 2 x 2 matrix) and Phi its
// transition matrix,
//
//     nu' = N(t) nu + v,   |v| <= delta |nu| + etaMax in the tube |nu| <= r,
//     etaMax = sup_t |F(t, 0)|,   delta = sup |F(t, nu) - F(t, 0) - N(t) nu| / |nu|,
//     G = sup_t int |Phi(t, s)| ds,   K = sup_t |Phi(t, start)|.
//
// If G delta < 1 and B = (K |nu(start)| + G etaMax)/(1 - G delta) < r, the run stays in the tube and |nu| <= B. With exact
// feedforward on a reachable target etaMax = 0, and delta is of the order of r, so the condition holds for every small enough
// start when the linearised loop decays. For a periodic target it decays exactly when both Floquet multipliers of N lie inside the unit
// circle. Small gain with a time-varying nominal loop: Desoer & Vidyasagar 1975, Feedback Systems, ch. 3; linearisation along a
// trajectory: Khalil 2002, Nonlinear Systems, thms 4.13 and 4.15. The inequality is checked in Lean (research/lean-one-pair-certificate).
// The suprema are sampled along rays and the derivatives are differences, so this is a numerical certificate.
#include <dynsyslab/core/OnePairCertificate.hpp>

#include <array>

namespace dynsyslab::core {

// `input.psi` is z and `input.inputMap` is grad z . g; `lambda` and `loopRate` (the fastest rate expected, for the time step) may
// be zero. `period` > 0: the target and the law repeat after it, and the Floquet multipliers are computed.
struct LinearizedCertificateInput : OnePairCertificateInput { double period{}; };

struct LinearizedCertificate {
    bool certified{};
    std::string reason;                                   // why not, when not
    double gain{}, peak{}, decayRate{};                   // G, K, and the linearised loop's mean decay over the run
    double delta{}, etaMax{}, radius{};                   // at the last radius tried
    double nuStart{}, nuBound{};                          // |nu(start)| and B
    double nuAllowed{};                                   // the largest |nu(start)| any radius tried would certify
    std::array<std::complex<double>, 2> multipliers{};    // of a periodic target
    bool hasMultipliers{};
    std::vector<double> time, nonlinearity, forcing;      // per time: the suprema behind delta and etaMax
    std::vector<double> halfWidth;                        // K x n: the reach of |nu| <= B in each state
};

[[nodiscard]] LinearizedCertificate certifyLinearized(const ODESystem& plant, const LinearizedCertificateInput& input);

}  // namespace dynsyslab::core
