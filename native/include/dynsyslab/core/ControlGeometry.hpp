#pragma once
// How a K-ROM's lifted coordinates z = psi(x) (real split) serve as feedback coordinates along a path of states,
// typically a tracking target. J = dz/dx, B = J g the exact input map.
//
//   distortion   (|J|^2 / n) / det(J'J)^{1/n} >= 1, 1 where the map keeps shapes: how unevenly |dz|^2 weighs state errors.
//                In two dimensions |J|_F^2 / (2 |det J|), the linear distortion of quasiconformal maps (Ahlfors 2006,
//                Lectures on Quasiconformal Mappings); the shear of the isochrons (the twist) enters it as
//                the off-diagonal term of the QR factor of J (Srinivasa 2012, Int. J. Eng. Sci. 60:1-12).
//   folds        the share of the path where det J has the other sign than on most of it (as many coordinates as
//                states): z is not one-to-one there.
//   sliding      feedback with high gain holds B'(z - z_d) near 0, which leaves n - m error directions free. With one
//                free direction w' = -s w; s < 0 grows. The growth exponent is the largest sum of -s over any stretch of the
//                path. Linear along the path, with the plant's Jacobian; the input's own effect on it is left out.
//   residual     |J f - Lambda z| against |Lambda z|, rms along the path: the eigenfunction equation where it is used.
//   feedforward  the K-ROM's input that keeps the path (KoopmanLQRController::setFeedforward) against the plant's, for a
//                path with times.
//   loop rate    sqrt(tr R^-1 B' Q B), the rate at which high-gain LQR with these weights drives the error along the input. Compare it
//                with the target's own rates (far above them, or the error is not held) and with 1 / sample time (below it, or
//                the sampled loop is unstable: for a double integrator held over T, rate T < 2).
// None of them alone decides tracking: an input limit, the gain, the sampling and excursions off the path matter too.
#include <dynsyslab/core/KoopmanModel.hpp>

#include <vector>

namespace dynsyslab::core {

// The same on a tube: states x + d around the path, |d| a radius in the states' units, in the directions +-e_i (and
// the diagonals of the plane). Points the plant or the K-ROM does not define are counted, not used.
//   injectivity     the 1st percentile of |z(x + d) - z(x)| / |J(x) d|: small where a finite error looks small
//   wrongDirection  the share of points where high-gain feedback pushes, along the input, against its own linear part at x:
//                   the sign of B(x + d)'(z(x + d) - z(x)) against B(x)' J(x) d (points with a linear part near 0 left out)
struct ControlTube {
    double radius{};
    std::size_t points{}, undefined{};
    double medianDistortion{}, p95Distortion{}, meanLogDistortion{}, foldFraction{}, residual{};
    double inputMapMinimum{}, injectivity{}, wrongDirection{};
};

struct ControlGeometry {
    std::size_t samples{};
    double medianDistortion{}, p95Distortion{}, maximumDistortion{}, meanLogDistortion{};
    double foldFraction{};          // NaN when there are not as many coordinates as states
    double slidingMean{}, slidingNegativeFraction{}, growthExponent{};  // NaN without exactly one free direction
    double residual{};
    double feedforwardError{};      // rms |u_krom - u_plant| / rms |u_plant|; NaN without times
    double inputMapMinimum{}, inputMapMedian{}, inputMapMaximum{};      // |B| (Frobenius)
    double loopRateMinimum{}, loopRateMedian{}, loopRateMaximum{};      // NaN without weights
    std::vector<double> scale;      // the states' units used
    std::vector<ControlTube> tubes;
};

// states: samples x state dimension, along the path; times: their times, or empty. `scale`: one positive unit per state
// (empty: each state's rms deviation along the path). Penalties: of the split coordinates (KoopmanSplit.hpp) and inputs. Needs a K-ROM of the state with a bound system.
[[nodiscard]] ControlGeometry controlGeometry(const KoopmanModel& model, const std::vector<double>& states,
                                              const std::vector<double>& times, std::vector<double> scale = {},
                                              const std::vector<double>& tubeRadii = {},
                                              const std::vector<double>& statePenalty = {}, const std::vector<double>& inputPenalty = {});

}  // namespace dynsyslab::core
