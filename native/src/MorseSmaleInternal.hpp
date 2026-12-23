#pragma once
// Internals shared by the Morse-Smale certificate sources (MorseSmaleBlocks.cpp, MorseSmaleSlices.cpp,
// MorseSmaleCenter.cpp, MorseSmaleGraph.cpp). Not installed; theory in docs/architecture/MORSE_SMALE_CERTIFICATE.md.
#include <dynsyslab/core/MorseSmaleCertificate.hpp>
#include <dynsyslab/core/OscillatorJets.hpp>

namespace dynsyslab::core::detail::ms {
using numerics::IMat2;
using numerics::Interval;
using numerics::IVec2;
using numerics::Mat2;
constexpr double kPi = 3.141592653589793;

[[nodiscard]] IMat2 point(const Mat2& m);
[[nodiscard]] double wrap(double x);
[[nodiscard]] OscillatorBox toBox(const DrivenSineOscillator& o);

// Image of a block in its own frame coordinates (relative to the centre, lifted by the winding) and, with `derivative`, an
// enclosure of the frame Jacobian M^-1 DP M over block and parameter box (second-order mean-value form on pieces x pieces).
struct FrameImage { IVec2 image; IMat2 jac; bool ok{}; };
[[nodiscard]] FrameImage frameImage(const DrivenSineOscillator& osc, const MorseSmaleBlock& b, bool derivative, int pieces = 1);

// Cone conditions on an enclosure A = [[a, b], [c, d]] of a frame Jacobian over a convex set, cone aspect k (MorseSmaleSlices.cpp).
struct Cones { bool unstableInvariant{}, stableBackward{}; double expansion{}, theta{}; };
[[nodiscard]] Cones cones(const IMat2& A, double k);

// One slice of the period: steps [k n / K, (k + 1) n / K) of the oscillator's n steps per period, over its parameter box.
[[nodiscard]] OscillatorBox sliceBox(const DrivenSineOscillator& osc, int k, int K);
// Validated image of a Lohner set under a slice, in mean-value form in the state and both parameters (damping and amplitude
// as Lohner coordinates): P(x, p) in P(c, p0) + D(set, box)(x - c, p - p0), with a QR basis. Throws on divergence.
[[nodiscard]] LohnerSet sliceImage(const OscillatorBox& box, const LohnerSet& set);
// Enclosure of Mout^-1 D phi Min over the set and the parameter box (second-order mean-value form along the set's basis).
[[nodiscard]] IMat2 sliceJacobian(const OscillatorBox& box, const LohnerSet& set, const Mat2& Min, const IMat2& MoutInv);
}  // namespace dynsyslab::core::detail::ms
