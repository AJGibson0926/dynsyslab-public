#pragma once
// The loop linearised along its moving target, and whether its errors decay: what loops frozen at single times cannot say.
// Over one turn of a periodic target the monodromy matrix decides (Floquet 1883; Hartman 1964, Ordinary Differential Equations, ch.
// IV); over any other stretch only the mean rate log|Phi| / T is known. Shared by controller_floquet and controller_loops.
#include "ControllerLoopsSetup.hpp"

#include <complex>
#include <functional>
#include <string>
#include <vector>

namespace dynsyslab::workflow::postprocess_detail {

struct MovingLoop {
    double start{}, span{}, interval{};                   // interval: one step of the product
    std::size_t steps{}, size{};
    std::vector<double> product;                          // Phi(start + span, start) = exp(logarithm) * product, |product| = 1
    double logarithm{};
    std::vector<std::complex<double>> multipliers;        // eigenvalues of Phi, the largest first
    double leadingExponent() const;                       // log|largest multiplier| / span: the rate over a whole period
    double meanRate() const { return logarithm / span; }  // log|Phi| / span
};

// `steps` 0 chooses them. A sampled state law: steps of its clock rounded to divide the span, with the input held between them; a continuous one:
// Runge-Kutta steps set by the loop's own rate; a window law: the transform's sample interval. `seen` gets the time since
// the start and |Phi| after each step.
[[nodiscard]] MovingLoop movingLoop(const ControllerLoopSource& source, double start, double span, std::size_t steps = 0,
                                    const std::function<void(double, double)>& seen = {});

}  // namespace dynsyslab::workflow::postprocess_detail
