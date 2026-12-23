#pragma once
// A certificate that the period of the undamped bubble grows with its energy (the twist condition of its period map).
//
// Model, in units with a rest radius of 1 and a net ambient pressure of 1 (Plesset & Prosperetti, Annu. Rev. Fluid Mech. 9:145, 1977):
//     r r'' + (3/2) r'^2 = (1 + c) r^(-3 kappa) - 1 - c / r,     c = 2 sigma / (R0 (p_inf - p_v)).
// With q = (2/5) r^(5/2) it is a particle in a potential, q'' = -V'(q). Writing V(X(u)) = u^2 / 2, the period of the orbit of
// energy h^2 / 2 is T(h) = 2 int X'(h sin phi) dphi over [-pi/2, pi/2] (Urabe,
// J. Math. Mech. 10:569, 1961), so T' > 0 when D(u) = X''(u) - X''(-u) > 0 for every u > 0. D is certified in three regions with
// outward-rounded intervals: X''' > 0 near the rest radius; boxes of the larger radius r+ with their equal-energy partners up to `reach`
// (Taylor models with a Lagrange remainder); and a comparison of the leading powers beyond it.
// Consequence: the undamped bubble has a continuous Koopman spectrum on every energy band (no two nearby orbits keep their phase).
#include <dynsyslab/numerics/Interval.hpp>

#include <cstddef>
#include <string>

namespace dynsyslab::core {

struct BubbleTwistSettings {
    double centre = 0.02;             // half width in q of the region around rest
    double reach = 50;                // the largest radius treated by boxes
    std::size_t boxes = 2000;         // starting boxes of the middle region; each is halved until it is decided
    std::size_t threads = 0;          // 0: half the cores
};

struct BubbleTwistCertificate {
    bool proved{};
    std::string failure;              // where it stopped, when not proved (which does not show that the period is not monotone)
    double centreEnergy{};            // energies the centre covers
    double centreMargin{};            // smallest 3 u''^2 - u' u''' found there
    double middleFrom{}, middleMargin{};   // where the boxes begin; the smallest D over them
    std::size_t middleBoxes{};
    double tailPartner{};             // the smaller radius of every orbit beyond the reach lies below this
    double tailLeft{}, tailRight{};   // the tail inequality: left > right
};

// kappa > 1 and c >= 0 as intervals: the statement holds for every pair of values in them.
[[nodiscard]] BubbleTwistCertificate certifyBubbleTwist(numerics::Interval kappa, numerics::Interval c, const BubbleTwistSettings& = {});
// "4/3", "0.145" or "2": the smallest interval of doubles known to contain the rational number.
[[nodiscard]] numerics::Interval rationalInterval(const std::string& text);

}  // namespace dynsyslab::core
