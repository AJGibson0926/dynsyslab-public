#pragma once
// The bifurcations of the period map P next to a periodic orbit: where the orbit, followed in one parameter, flips, folds or
// forks, and the orbits it meets there, stable and unstable (docs/architecture/TORUS_SECTIONS.md).
//
// A period-p orbit solves F(x, m) = P_m^p(x) - x = 0. The curve of solutions is followed in (x, m) by pseudo-arclength
// continuation (Keller 1977, in Applications of Bifurcation Theory, Academic Press), which turns round a fold instead of
// stopping at it. On it (Kuznetsov, Elements of Applied Bifurcation Theory, 3rd ed., 2004, sec. 4.3-4.5, 10.2)
//   - det(DP^p + I) = 0 (a multiplier -1) is a flip: an orbit of period 2p starts there;
//   - a turn of m is a fold (saddle-node), where the orbit meets its partner and both vanish, unless another orbit passes
//     through the point: then the followed orbit is a branch born there, of period p from one of period p (a pitchfork, the
//     symmetry breaking of the driven pendulum) or of period p from one of period p/2 (that orbit's flip);
//   - det(DP^p - I) = 0 without a turn is the pitchfork seen from the orbit that passes through.
// Past a fold the curve comes back to the start's parameter on the partner orbit; past a fork it does so on the mirror image,
// and the orbit that passes through is followed back as well. Where the followed orbit loses its stability to a flip or a
// fork, the orbit born there is followed next, so a cascade is listed as far as the window goes.
// Numerical evidence, no certificate (CertifiedFlips.hpp proves flips of the driven pendulum).
#include <dynsyslab/core/ForcedOrbitShooting.hpp>

#include <string>
#include <vector>

namespace dynsyslab::core {

struct OrbitBifurcation {
    std::string kind;          // "flip", "fold" or "pitchfork"
    double parameter{};
    ForcedOrbit orbit;         // at the bifurcation: the orbit whose multiplier is -1 (flip) or +1
};

struct OrbitBranches {
    std::vector<OrbitBifurcation> bifurcations;   // by parameter
    std::vector<ForcedOrbit> partners;            // orbits at the start's parameter met on the way: a fold's other orbit, the
                                                  // mirror image, the unstable orbit a doubled or forked one was born from
};

struct OrbitBranchOptions {
    double window{};                    // followed from parameter - window to parameter + window
    double tolerance{1e-10};
    double firstStep{2e-3}, largestStep{0.05}, smallestStep{1e-7};   // arclength, the parameter in units of the window
    std::size_t maxPeriods{30000};      // applications of P in all
    std::size_t maxPeriod{32};          // the longest orbit followed
    double wrap{6.283185307179586};
};

// `orbit` is a periodic orbit of family(parameter).
[[nodiscard]] OrbitBranches orbitBranches(const DrivenFamily& family, const StroboscopicSettings& settings, const ForcedOrbit& orbit,
                                          double parameter, const OrbitBranchOptions& options);

// The curve of period-p orbits through the orbit of `state` at `parameter`, across [first, last] and round its folds, in the order
// of its arclength. Folds and flips are points of it, and where both fall into one step so is a point between them: the short
// attracting stretch of a narrow window is not stepped over. options.window is not used.
struct OrbitCurvePoint {
    double parameter{};
    std::vector<double> state;
    double largest{};        // spectral radius of DP^p: attracting below 1
    bool turn{};             // the curve turns here
};
[[nodiscard]] std::vector<OrbitCurvePoint> orbitCurve(const DrivenFamily& family, const StroboscopicSettings& settings, const std::vector<double>& state,
                                                      std::size_t period, double parameter, double first, double last, const OrbitBranchOptions& options);
// The points of the period-p orbit at `to` that continues the one of `state` at `from`; empty when Newton's method does not reach it.
[[nodiscard]] std::vector<std::vector<double>> orbitNear(const DrivenFamily& family, const StroboscopicSettings& settings, const std::vector<double>& state,
                                                         std::size_t period, double from, double to, const OrbitBranchOptions& options);

}  // namespace dynsyslab::core
