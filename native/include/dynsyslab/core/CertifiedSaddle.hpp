#pragma once
// Computer-assisted enclosure of a saddle periodic orbit of the driven sine oscillator (ValidatedOscillator.hpp) and of its
// Floquet multipliers, over a whole amplitude interval, or a whole (damping, amplitude) box, when asked.
//
//  - Orbit: the Krawczyk test for multiple shooting (Krawczyk 1969, Computing 4:187; Moore 1977, SIAM J. Numer. Anal. 14:611),
//    as in CertifiedFlips.hpp; it does not need stability, so it proves saddles as well as sinks. With an amplitude interval,
//    certifyOrbitOverRange proves one orbit for every amplitude and encloses it in a hull of boxes. With a damping interval
//    too, certifyOrbitOverBox moves the boxes along both numerical tangents, x = xhat + t_A (A - A0) + t_b (beta - beta0) + Y,
//    and bounds the residual's parameter dependence by the mean-value theorem with validated dP/dA and dP/dbeta. A strongly
//    unstable orbit is shot in k segments per forcing period (multiple shooting), so each segment's map expands far less
//    than P and the Krawczyk test holds on far larger parameter cells.
//  - Multipliers: D P^p is enclosed over those boxes (encloseMonodromy, Lohner 1987, "Enclosing the solutions of ordinary
//    initial and boundary value problems", Computer Arithmetic, Teubner); det D P^p is intersected with Liouville's exact
//    exp(-beta 2 pi p / omega). The characteristic polynomial z^2 - tr z + det then gives the multipliers in interval
//    arithmetic: a_u = tr/2 + sgn(tr) sqrt(tr^2/4 - det) and a_s = det / a_u. A saddle is proved when the discriminant is
//    positive, |a_u| > 1 and |a_s| < 1 throughout.
//  - Crisis exponent: the enclosure of chi = 1/2 + r, r = ln|a_u| / |ln|a_s||, the critical exponent of crisis-induced
//    intermittency mediated by this orbit (Grebogi, Ott, Romeiras & Yorke 1987, Phys. Rev. A 36:5365). The enclosure is
//    rigorous for the number; that this number is the exponent of a given crisis is the GORY scaling theory, not proved here.
//  - Damping sensitivity (saddleSensitivity): enclosures of d a_u / d beta, d a_s / d beta and d r / d beta at fixed amplitude,
//    from the second-order variational equations in (x, v, beta) (enclosePeriodJet, the C^r-Lohner algorithm of Wilczak &
//    Zgliczynski 2011, Schedae Informaticae 20:9). The orbit moves with beta, dx_0/dbeta = (I - M)^-1 sum_i (...) dP/dbeta
//    (implicit function theorem), so dM/dbeta = sum_i A_{p-1}..A_{i+1} (D^2P(x_i)[dx_i/dbeta] + d(DP)/dbeta) A_{i-1}..A_0.
//    A simple root a of z^2 - tr z + det moves as a' = (a tr' - det') / (2a - tr), with det' = -(2 pi p / omega) det exactly
//    (Liouville). With tau = 2 pi p / omega and L = ln|a_u|: r = L / (beta tau + L) and dr/dbeta = tau (beta L' - L) /
//    (beta tau + L)^2, whose sign is certified when the enclosure excludes 0.
// Rigour rests on outward-rounded interval arithmetic and the library accuracy assumption of numerics/Interval.hpp.
#include <dynsyslab/core/CertifiedFlips.hpp>

#include <array>
#include <vector>

namespace dynsyslab::core {

struct SaddleSensitivity {               // derivatives in beta at fixed amplitude, for every (beta, A) of the cell
    bool proved{};                        // every enclosure below is finite (I - M invertible, 2a - tr excludes 0)
    numerics::IVec2 orbitShift{};         // d x_0 / d beta
    numerics::Interval trace{}, unstable{}, stable{}, logUnstable{}, ratio{}, ratioDerivative{};
};

struct SaddleCell {                       // one proved cell of a (beta, A) box
    numerics::Interval beta{}, amplitude{};
    bool orbitProved{}, saddleProved{};
    double radius{};
    numerics::Interval unstable{}, stable{}, crisisExponent{};
    SaddleSensitivity sensitivity;
};

struct SaddleCertificate {
    bool orbitProved{};                       // a unique orbit in the boxes, for every parameter in the box (every cell)
    bool saddleProved{};                      // real multipliers, |a_u| > 1 > |a_s|, for every parameter
    double radius{};                          // largest box half-width used
    std::vector<numerics::IVec2> boxes;       // encloses the orbit's points (over the whole box when it has width; one cell)
    numerics::Interval trace{}, determinant{}, unstable{}, stable{}, crisisExponent{};
    SaddleSensitivity sensitivity;            // hull over the cells; proved when proved in every cell
    std::vector<SaddleCell> cells;            // the cells when the box was split (or a damping interval was given)
};

struct SaddleBoxOptions {
    int splits{0};                // a failed cell is bisected (the wider side, relative to the box) up to this depth
    bool sensitivity{true};       // enclose the beta-derivatives (plain pendulum only: no bias, linear or cubic term)
    std::size_t segments{1};      // shooting segments per forcing period (> 1: plain pendulum; must divide stepsPerPeriod)
};

// seed: numerical cycle points x_0..x_{p-1}; winding w_i: P(x_i) = x_{i+1} + 2 pi w_i in the angle.
[[nodiscard]] SaddleCertificate certifySaddle(const DrivenSineOscillator& osc, const std::vector<std::array<double, 2>>& seed,
                                              const std::vector<int>& winding);
// The same over the box osc.beta x osc.amplitude, split into cells when a cell fails; the enclosures are hulls over the cells.
[[nodiscard]] SaddleCertificate certifySaddleOverBox(const DrivenSineOscillator& osc, const std::vector<std::array<double, 2>>& seed,
                                                     const std::vector<int>& winding, const SaddleBoxOptions& options);

// The orbit through `seed` (refined at the box centre) for every (beta, A) in osc.beta x osc.amplitude, in boxes moving along
// both tangents; `hull` encloses it over the box. Every proper divisor's return is separated on the cylinder.
// With k = segments > 1 there are k shooting nodes per seed point (the seed point first), and `hull` holds one box per node.
[[nodiscard]] RangeCertificate certifyOrbitOverBox(const DrivenSineOscillator& osc, const std::vector<std::array<double, 2>>& seed,
                                                   const std::vector<int>& winding, std::size_t segments = 1);
// D P^p as the product of the segment maps' derivatives over the nodes' boxes (plain pendulum).
[[nodiscard]] numerics::IMat2 shootingMonodromy(const DrivenSineOscillator& osc, const std::vector<numerics::IVec2>& boxes,
                                                std::size_t segments);

// d/dbeta of the multipliers and of r over the parameter box of osc, the shooting nodes in `boxes` (plain pendulum only).
[[nodiscard]] SaddleSensitivity saddleSensitivity(const DrivenSineOscillator& osc, const std::vector<numerics::IVec2>& boxes,
                                                  numerics::Interval unstable, numerics::Interval stable, std::size_t segments = 1);

}  // namespace dynsyslab::core
