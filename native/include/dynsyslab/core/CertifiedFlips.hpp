#pragma once
// Computer-assisted proofs about periodic orbits and period-doubling (flip) bifurcations of the driven sine oscillator
// (ValidatedOscillator.hpp), from rigorous enclosures of its stroboscopic map P and of DP.
//
//  - Periodic orbit: the Krawczyk operator (Krawczyk 1969, Computing 4:187; Moore 1977, SIAM J. Numer. Anal. 14:611) for
//    multiple shooting, F_i(x) = P(x_i) - x_{i+1} - (2 pi w_i, 0). If K(Z) lies in the interior of the box Z, then F has exactly
//    one zero in Z, for every amplitude in the interval used, and DF is invertible on Z: the orbit exists, is unique in Z and
//    depends continuously on the amplitude (implicit function theorem).
//  - Flip: with the orbit enclosed over [A-, A+], the multipliers' characteristic polynomial chi(z) = z^2 - tr z + det of
//    DP^p satisfies chi(-1) = 1 + tr + det > 0 at A- and < 0 at A+, so a multiplier crosses -1 inside (A-, A+). At A- the orbit
//    is attracting when also chi(1) > 0 and |det| < 1 (Jury's test). The minimal period is p when the boxes of x_0 and x_{p/2}
//    are disjoint.
//    det is also enclosed exactly by Liouville's formula, det DP^p = exp(-beta 2 pi p / omega), since the field's divergence is
//    -beta; the two enclosures are intersected.
//  - Branch: certifyBranch continues a certified orbit across an amplitude window in pieces [A0 - h, A0 + h]. On each piece the
//    boxes move with the orbit: x = xhat + t (A - A0) + y, with t the numerical tangent dx/dA, and the Krawczyk test is applied
//    to y over the whole piece, the residual's dependence on A bounded by the mean-value theorem with a validated dP/dA. So a
//    piece is as wide as the curvature of the branch allows, not its slope. The orbit's set at the piece's start contains the
//    previous piece's Krawczyk image there (the orbit at the shared amplitude is the same one, by uniqueness), and the boxes
//    of x_0 and x_{p/2} are disjoint (it is not a shorter orbit traversed twice). The result is one continuous branch of
//    minimal-period-p orbits over the amplitudes covered.
// Seeds are refined first by Newton's method on the validated map (refineOrbit), so the boxes can be small.
// What is not proved here: the local bifurcation linking a flip of the period-p orbit to the period-2p branch born there,
// the infinite cascade, or the absence of other attractors.
#include <dynsyslab/core/ValidatedOscillator.hpp>

#include <array>
#include <vector>

namespace dynsyslab::core {

namespace detail {
// Approximate inverse of a dense n x n row-major matrix (Gauss-Jordan); a preconditioner only.
[[nodiscard]] std::vector<double> approximateInverse(std::vector<double> a, std::size_t n);
// Proves exact period on the cylinder by separating every proper divisor's return.
[[nodiscard]] bool proveMinimalPeriod(const std::vector<numerics::IVec2>& boxes,
                                      std::size_t segments = 1);
}  // namespace detail

struct OrbitCertificate {
    bool certified{};
    double radius{};                            // half-width of the boxes tried
    std::vector<numerics::IVec2> boxes;         // the orbit's points, x_i in boxes[i]
    double contraction{};                       // max over components of width(K) / width(Z): < 1 when certified
    std::vector<numerics::IVec2> images;        // Krawczyk images K, inside the boxes and containing the orbit
};

// Multiple-shooting Newton iterations with the validated map's midpoints (the amplitude's midpoint is used).
[[nodiscard]] std::vector<std::array<double, 2>> refineOrbit(const DrivenSineOscillator& osc,
                                                             std::vector<std::array<double, 2>> points,
                                                             const std::vector<int>& winding, int iterations = 3);

// a lies in the interior of b, componentwise for every point, for some cyclic shift of a's points.
[[nodiscard]] bool boxesInside(const std::vector<numerics::IVec2>& a, const std::vector<numerics::IVec2>& b);

// Krawczyk test around a numerical orbit (points x_0..x_{p-1}; winding w_i: P(x_i) = x_{i+1} + 2 pi w_i in the angle).
[[nodiscard]] OrbitCertificate certifyOrbit(const DrivenSineOscillator& osc, const std::vector<std::array<double, 2>>& points,
                                            const std::vector<int>& winding, double radius);

// The orbit through `seed` (refined at the middle amplitude) for every amplitude in osc.amplitude, in boxes that move along the
// numerical tangent: x(A) in xhat + t (A - A0) + Y. Uniqueness holds in boxes{Low,High} at the interval's ends; the orbit lies
// in images{Low,High} there and in `hull` over the whole interval. Every proper divisor's return is separated on the cylinder.
struct RangeCertificate {
    bool certified{};
    double radius{};
    std::vector<numerics::IVec2> hull, boxesLow, imagesLow, boxesHigh, imagesHigh;
};
[[nodiscard]] RangeCertificate certifyOrbitOverRange(const DrivenSineOscillator& osc, const std::vector<std::array<double, 2>>& seed,
                                                     const std::vector<int>& winding);

struct FlipCertificate {
    std::size_t period{};
    double amplitudeLow{}, amplitudeHigh{};    // A- and A+
    bool orbitOverRange{}, signChange{}, attractingBelow{}, minimalPeriod{};
    numerics::Interval chiMinusOneLow, chiMinusOneHigh, chiOneLow, determinantLow;
    double boxRadius{};
    std::vector<numerics::IVec2> rangeBoxes, rangeImages;   // uniqueness boxes and enclosure of the orbit at A-
    [[nodiscard]] bool proved() const { return orbitOverRange && signChange && attractingBelow && minimalPeriod; }
};

// Certifies a flip of the period-p orbit inside [A-, A+]; the numerical orbits at A-, at the middle and at A+ seed the boxes.
[[nodiscard]] FlipCertificate certifyFlip(DrivenSineOscillator osc, double amplitudeLow, double amplitudeHigh,
                                          const std::vector<std::array<double, 2>>& orbitLow,
                                          const std::vector<std::array<double, 2>>& orbitMiddle,
                                          const std::vector<std::array<double, 2>>& orbitHigh, const std::vector<int>& winding);

struct BranchCertificate {
    bool certified{};                                // reached the target amplitude
    double amplitudeFrom{}, amplitudeReached{};
    std::size_t pieces{};
    double largestRadius{};
    std::vector<numerics::IVec2> firstBoxes, firstImages;   // the piece at amplitudeFrom
};

// Continues the period-p orbit through `seed` (at amplitude `from`) toward `to` in proved, linked pieces; stops when a piece
// shorter than minimumStep fails or after maxPieces.
[[nodiscard]] BranchCertificate certifyBranch(DrivenSineOscillator osc, double from, double to,
                                              std::vector<std::array<double, 2>> seed, const std::vector<int>& winding,
                                              double minimumStep, std::size_t maxPieces);

}  // namespace dynsyslab::core
