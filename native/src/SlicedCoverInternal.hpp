#pragma once
// Internals of the time-sliced cover (core/SlicedCover.hpp): the half-period map at a point, its fixed points and frames, and
// the sink block for the half-period map. Not installed; theory in docs/architecture/OUTER_COVER.md ("The sliced cover").
#include <dynsyslab/core/MorseSmaleCertificate.hpp>
#include <dynsyslab/core/OscillatorJets.hpp>

#include <array>
#include <vector>

namespace dynsyslab::core::detail::sc {
using numerics::IMat2;
using numerics::Interval;
using numerics::IVec2;
using numerics::Mat2;
constexpr double kPi = 3.141592653589793;

// Q(x) = S phi_{0 -> T/2}(x) and DQ at one point, in double precision from the thin-parameter jets (Newton and frames only:
// rigour comes from the enclosures that use the frames, never from these numbers). boxes = the K slices of the half period.
struct HalfMap { std::array<double, 2> y{}; Mat2 D{}; };
[[nodiscard]] HalfMap halfMapAt(const std::vector<OscillatorBox>& boxes, std::array<double, 2> x);

// A fixed point of Q modulo 2 pi in x (Q(x) = x + 2 pi winding) and its eigenstructure (columns of `frame`: the stronger, then the
// weaker eigendirection, unit length; a complex pair has `real` false and the identity frame).
struct FixedPoint {
    bool found{};
    std::array<double, 2> x{};
    int winding{};
    double mu1{}, mu2{};   // real multipliers, |mu1| >= |mu2|; for a complex pair mu1 = modulus, mu2 = modulus
    bool real{};
    Mat2 frame{1, 0, 0, 1};
};
[[nodiscard]] FixedPoint halfFixedPoint(const std::vector<OscillatorBox>& boxes, std::array<double, 2> guess);

// Frames M_0 = M0, M_1, ..., M_K = M0 along the orbit of the point x under the slices: M_k pushes the first column of M_(k-1) by
// D phi_k and takes its normal as the second column (scaled by `scale`), so no frame is ever nearly degenerate.
[[nodiscard]] std::vector<Mat2> pushedFrames(const std::vector<OscillatorBox>& boxes, std::array<double, 2> x, const Mat2& M0,
                                             double scale = 1.0);

// A sink block D = c + F [-r, r]^2 for Q: Q(D) lies in the open block (the slice images composed, then S) and the sup norm of the
// interval product of the slices' frame Jacobians is below 1 (a contraction of |F^-1 u|_inf, so D lies in the basin of one
// attracting fixed point). Tries the eigen and Schur frames and radii from `radius` downwards. `proved` false when none works.
[[nodiscard]] MorseSmaleBlock proveHalfSink(const std::vector<OscillatorBox>& boxes, const FixedPoint& f, double radius);

// The block mirrored by T(x, v) = (-x, v), which conjugates Q^-1 to the half-period map of the time-reversed oscillator.
[[nodiscard]] MorseSmaleBlock mirrored(const MorseSmaleBlock& b);
// The set S(E) = -E (the symmetry S = -I of the half-period map applied to a Lohner set).
[[nodiscard]] LohnerSet negated(const LohnerSet& s);
}  // namespace dynsyslab::core::detail::sc
