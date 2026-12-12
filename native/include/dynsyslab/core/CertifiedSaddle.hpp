#pragma once
// Computer-assisted enclosure of a saddle periodic orbit of the driven sine oscillator (ValidatedOscillator.hpp) and of its
// Floquet multipliers, over a whole amplitude interval when asked.
//
//  - Orbit: the Krawczyk test for multiple shooting (Krawczyk 1969, Computing 4:187; Moore 1977, SIAM J. Numer. Anal. 14:611),
//    as in CertifiedFlips.hpp; it does not need stability, so it proves saddles as well as sinks. With an amplitude interval,
//    certifyOrbitOverRange proves one orbit for every amplitude and encloses it in a hull of boxes.
//  - Multipliers: D P^p is enclosed over those boxes (encloseMonodromy); det D P^p is intersected with Liouville's exact
//    exp(-beta 2 pi p / omega). The characteristic polynomial z^2 - tr z + det then gives the multipliers in interval
//    arithmetic: a_u = tr/2 + sgn(tr) sqrt(tr^2/4 - det) and a_s = det / a_u. A saddle is proved when the discriminant is
//    positive, |a_u| > 1 and |a_s| < 1 throughout.
//  - Crisis exponent: the enclosure of chi = 1/2 + ln|a_u| / |ln|a_s||, the critical exponent of crisis-induced intermittency
//    mediated by this orbit (Grebogi, Ott, Romeiras & Yorke 1987, Phys. Rev. A 36:5365). The enclosure is rigorous for the
//    number; that this number is the exponent of a given crisis is the GORY scaling theory, not proved here.
// Rigour rests on outward-rounded interval arithmetic and the library accuracy assumption of numerics/Interval.hpp.
#include <dynsyslab/core/CertifiedFlips.hpp>

#include <array>
#include <vector>

namespace dynsyslab::core {

struct SaddleCertificate {
    bool orbitProved{};                       // a unique orbit in the boxes, for every amplitude in osc.amplitude
    bool saddleProved{};                      // real multipliers, |a_u| > 1 > |a_s|, for every amplitude
    double radius{};                          // box half-width used (thin amplitude)
    std::vector<numerics::IVec2> boxes;       // encloses the orbit's points (over the whole interval when it has width)
    numerics::Interval trace{}, determinant{}, unstable{}, stable{}, crisisExponent{};
};

// seed: numerical cycle points x_0..x_{p-1}; winding w_i: P(x_i) = x_{i+1} + 2 pi w_i in the angle.
[[nodiscard]] SaddleCertificate certifySaddle(const DrivenSineOscillator& osc, const std::vector<std::array<double, 2>>& seed,
                                              const std::vector<int>& winding);

}  // namespace dynsyslab::core
