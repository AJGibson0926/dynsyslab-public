#pragma once
// Poincare sections of a periodically driven system at any drive phase, with the periodic orbits (stable and unstable) that
// shape them: the data behind the Viewer's torus + section pane of the bifurcation diagram (contract
// "dynsyslab.torus-sections/1", docs/architecture/TORUS_SECTIONS.md).
//
//  - recordSectionGrid: settle the stroboscopic map, then sample the flow at M drive phases for K periods (SectionGrid.hpp).
//    The section at phase phi is the return map P_phi of the flow sampled at t = phi T + n T (Kuznetsov, Elements of Applied
//    Bifurcation Theory, 3rd ed., 2004, sec. 1.4).
//  - sectionOrbits: every coexisting attractor's periodic orbit by multiple-shooting Newton on P (Parker & Chua, Practical
//    Numerical Algorithms for Chaotic Systems, 1989, ch. 4; Keller 1968), and the unstable orbits (saddles and sources) of low
//    period by Newton from a grid of seeds (ForcedOrbitShooting.hpp). Each carries its Floquet multipliers, the real
//    eigen-directions of the monodromy transported along the orbit, and the kind of bifurcation its critical multiplier
//    indicates: -1 flip (period doubling, Feigenbaum 1978), +1 fold or pitchfork, a complex pair on the unit circle
//    Neimark-Sacker (Kuznetsov 2004, sec. 4.3, 4.4).
// Numerical evidence: no interval enclosure.
#include <dynsyslab/core/ForcedOrbitShooting.hpp>
#include <dynsyslab/core/SectionGrid.hpp>

#include <complex>
#include <optional>
#include <string>
#include <vector>

namespace dynsyslab::core {

// The flow from `start` (at drive phase 0), after `settlePeriods` applications of P, over `periods` forcing periods at
// `phases` samples per period (settings.stepsPerPeriod must be a multiple of `phases`). Angle components are settings.angles.
[[nodiscard]] SectionGrid recordSectionGrid(const ODESystem& system, const SinusoidalDriver& driver,
                                            const StroboscopicSettings& settings, std::vector<double> start,
                                            std::size_t settlePeriods, std::size_t periods, std::size_t phases, double wrap);

// The attractor a start settles on. The map is iterated until its images recur; Newton's method (multiple shooting) then gives
// the periodic orbit itself, at its minimal period, so an orbit that converges slowly (near a flip or a fold) is not left as a
// cloud of transients. `orbit` is empty when no attracting cycle up to `maxPeriod` is found within `maxPeriods` (chaotic or
// quasi-periodic, or not settled yet); `state` is the last image either way.
struct SettledAttractor {
    std::vector<double> state;
    std::optional<ForcedOrbit> orbit;
    std::size_t periods{};                // applications of the map
};
[[nodiscard]] SettledAttractor settleAttractor(const ODESystem& system, const SinusoidalDriver& driver,
                                               const StroboscopicSettings& settings, std::vector<double> start,
                                               std::size_t maxPeriods = 400, std::size_t maxPeriod = 32,
                                               double wrap = 6.283185307179586, double tolerance = 1e-10);
// The section grid of a periodic orbit over at least `periods` periods: one turn is integrated and repeated.
[[nodiscard]] SectionGrid recordOrbitGrid(const ODESystem& system, const SinusoidalDriver& driver, const StroboscopicSettings& settings,
                                          const ForcedOrbit& orbit, std::size_t periods, std::size_t phases, double wrap);

// How far apart two solutions of P^p(x) = x to within `tolerance` can lie and still be one orbit: tolerance / |1 - mu| for the
// multiplier mu nearest to +1, between 1e-5 and 2e-3. At a fold or a pitchfork mu = 1 and the equation is flat along the
// critical direction (residual of third order at a pitchfork), so Newton's method stops anywhere on a short piece of it.
[[nodiscard]] double orbitUncertainty(const ForcedOrbit& orbit, double tolerance = 1e-10);
[[nodiscard]] bool sameForcedOrbit(const ForcedOrbit& a, const ForcedOrbit& b, const StroboscopicSettings& settings, double wrap,
                                   double tolerance = 1e-10);

// "flip", "fold" or "neimark-sacker": which critical value the multipliers are nearest to (within `tolerance` of -1, +1 or
// the unit circle with a nonzero imaginary part); empty when none is. Instability through a multiplier below -1, above +1 or
// a complex pair outside the circle is named the same way by `instabilityKind`.
[[nodiscard]] std::string criticalMultiplierKind(const std::vector<std::complex<double>>& multipliers, double tolerance);
[[nodiscard]] std::string instabilityKind(const std::vector<std::complex<double>>& multipliers);

struct SectionDirection {
    double multiplier{};     // real multiplier of this eigen-direction
    SectionGrid field;       // the direction's vector along the orbit over `period` periods (unit at the orbit's first point)
};

struct SectionOrbit {
    ForcedOrbit orbit;
    std::string stability;   // "sink", "saddle", "source" or "nonhyperbolic" (orbitStability)
    std::string critical;    // criticalMultiplierKind
    std::string instability; // instabilityKind: how it is unstable, "" for a sink
    std::vector<SectionDirection> directions;
    SectionGrid loop;        // the orbit over orbit.period periods
    bool attractor{};        // found by settling a trajectory (attracting), not by the seed search
    bool partner{};          // given as one (SectionOrbitOptions::partners)
};

struct SectionOrbitOptions {
    std::size_t phases{128};
    std::size_t settlePeriods{600};
    std::size_t maxAttractorPeriod{32};
    bool search{true};                    // also look for unstable orbits from a grid of seeds
    std::size_t maxSearchPeriod{2};
    std::size_t seedAngles{10}, seedRates{6};
    double rateMargin{1.3};               // the seed box spans the attractors' rates times this margin (plus 1.5 absolute)
    double wrap{6.283185307179586};
    double criticalTolerance{0.12};
    double tolerance{1e-10};
    std::vector<ForcedOrbit> known;       // attracting orbits already found (settleAttractor); not settled again
    std::vector<ForcedOrbit> partners;    // other orbits already found (OrbitBranches.hpp), solved again with these settings
};

// The periodic orbits near the given starts: each start is settled (its attractor's orbit is found when that attractor is
// periodic), duplicates are merged, and the seed search adds the other cycles up to maxSearchPeriod.
[[nodiscard]] std::vector<SectionOrbit> sectionOrbits(const ODESystem& system, const SinusoidalDriver& driver,
                                                      const StroboscopicSettings& settings,
                                                      const std::vector<std::vector<double>>& starts,
                                                      const SectionOrbitOptions& options = {});

}  // namespace dynsyslab::core
