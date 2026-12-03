#pragma once
// A tracking certificate for KLQR on one eigenpair, from the closed-loop equation of the error measured in units of the input
// direction (docs/architecture/TRACKING_PREDICTION.md, statement 13).
//
// Plant x' = f(x) + g(x) u (scalar u), eigenfunction psi with eigenvalue lambda = sigma + i omega, input map b(x) = grad psi . g,
// target x_d(t), psi_d = psi(x_d), b_d = b(x_d). Law u = u_ff - Re[(p - i m)(psi - psi_d)/b(x)] at a fixed loop rate w
// (rho = w^2, a0 = |lambda| sqrt(|lambda|^2 + rho), a1 = sqrt(rho + 2 a0 + 2(sigma^2 - omega^2)), p = a1 + 2 sigma,
// m = (a0 - |lambda|^2 + sigma p)/omega; Kalman 1964, J. Basic Eng. 86:51-60). With nu = (psi - psi_d)/b_d and
// beta = b(x)/b_d, along every closed-loop trajectory, exactly,
//
//     nu' = A0 nu - (b_d'/b_d) nu - Delta + eta,   A0 nu = lambda nu - Re[(p - i m) nu],   |Delta| = |sin arg beta| |p - i m| |nu|,
//
// where A0 (poles s^2 + a1 s + a0) is the design loop and eta = (b(x) u_ff + lambda psi_d + residual - psi_d')/b_d; for an
// exact eigenfunction and a reachable target eta = beta u_ff - u_d, so (beta - 1) u_d with exact feedforward.
// With delta = sup(|b_d'/b_d| + |p - i m| sup|sin arg beta|) and etaMax = sup|eta| over the tube {|nu| <= r}, three bounds:
//   small gain: |nu| <= (K0 |nu0| + G etaMax)/(1 - G delta) when G delta < 1, G and K0 the L1 norm and peak of exp(A0 t)
//     (Desoer & Vidyasagar 1975, Feedback Systems, ch. 3);
//   time-varying small gain: the same with the transition matrix of A0 - b_d'/b_d and only the spread as perturbation;
//   Lyapunov: with A0' P + P A0 = -I and delta < gamma = 1/(2|P|), |nu| <= sqrt(cond P) max(|nu0|, mu),
//     mu = 4|P| etaMax/(1 - 2|P| delta) (Khalil 2002, Nonlinear Systems, thm 4.18).
// The tube must lie in the domain where psi is trusted and be star-shaped about x_d, and the bound must be below r (checked
// here). The suprema are sampled (rays from x_d, bisection), so this is a numerical certificate, as statement 9's tube; the
// inequalities are theorems (proof: statement 13 of docs/architecture/TRACKING_PREDICTION.md). Two states only.
#include <dynsyslab/core/Integrator.hpp>
#include <dynsyslab/core/System.hpp>

#include <complex>
#include <functional>
#include <string>
#include <vector>

namespace dynsyslab::core {

struct OnePairCertificateInput {
    std::function<std::complex<double>(const double*)> psi, inputMap;   // psi(x) and b(x) = grad psi . g
    std::complex<double> lambda;
    double loopRate{};
    std::function<std::vector<double>(double)> target;
    ScalarControlLaw law;                                                 // the deployed u(t, x)
    double start{}, stop{30}, step{0.05};
    std::vector<double> initialState, scale;                              // scale: one unit per state for the rays
    std::vector<double> lower, upper;                                     // the domain where psi is trusted
    std::size_t rays{24};
};

struct OnePairCertificate {
    double gamma{}, delta{}, etaMax{}, nuStart{}, nuUltimate{}, radius{}, decayRate{}, gain{};   // gain: G of the small-gain bound
    double varyingGain{}, spread{};   // G of the loop with the target's turning included; |p - im| sup |sin arg beta| on the tube
    bool certified{};
    std::string reason;                                                   // why not, when not
    std::vector<double> time, turning, forcing;                           // per time: sup |b'/b|, sup |eta| on the tube
    std::vector<double> halfWidth;                                        // K x n: the tube's reach in each state at the ultimate radius
    std::vector<double> design;                                           // p, m, a0, a1
};

[[nodiscard]] OnePairCertificate certifyOnePair(const ODESystem& plant, const OnePairCertificateInput& input);

}  // namespace dynsyslab::core
