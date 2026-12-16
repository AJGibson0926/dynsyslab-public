#pragma once
// Band merges and crises of a one-parameter family of planar diffeomorphisms F_a, located as homoclinic tangencies.
//
// When 2^k chaotic bands merge into 2^(k-1), the saddle Q of period q = 2^(k-1) left behind by flip k touches the attractor:
// a fold of its unstable manifold W^u(Q) is tangent to its stable manifold W^s(Q) (Grebogi, Ott & Yorke 1983, Physica D
// 7:181; Holmes & Whitley 1984, Phil. Trans. R. Soc. A 311:43). For a map of the interval this is the Misiurewicz condition
// f^(3q)(c) = p solved by mapCascade (MapCascade.hpp); here the map is a genuine diffeomorphism: the stroboscopic map of a
// driven oscillator, its half-period map (whose first merge is the crisis in which mirror-image attractors fuse), or the
// Henon map. Let v, l be the right and left eigenvectors at Q for the unstable multiplier mu, l.v = 1. The image
//     u_n(s) = l . (F^(qn)(Q + s v) - Q),      s in [s0, mu^2 s0],
// sweeps one fundamental domain of W^u(Q). A fold is a zero of du_n/ds and W^s(Q) is u = 0 to first order in the distance
// along W^s, which contracts by the stable multiplier per image, so h(a) = u_n(s*(a)) / mu^n vanishes at the tangency as n
// grows; the parameter is refined for successive n and their difference is reported. Scanning for the gap between sampled
// bands instead is biased, because the attractor's edge is visited rarely (the bias was up to 1e-3 of the ratio rho).
//
// Beyond the crisis the mean time between switches scales as epsilon^-chi. With x = ln|mu| / |ln|nu||, nu the stable
// multiplier, Grebogi, Ott, Romeiras & Yorke (1987, Phys. Rev. A 36:5365) give chi = 1 / (2 (1 - x)) for a homoclinic tangency, the
// case here, and 1/2 + x for a heteroclinic one; both are reported. Numerical evidence only: no enclosures.
#include <cstddef>
#include <functional>
#include <string>
#include <vector>

namespace dynsyslab::core {

// Replaces state (x, y) by F_a(x, y) and fills the row-major Jacobian (4 entries) when it is not null.
using PlanarFamily = std::function<void(double parameter, double* state, double* jacobian)>;

struct HomoclinicTangencyOptions {
    std::size_t period{1};             // q: the period of the saddle Q
    double saddleParameter{};          // a parameter where `saddleGuess` is close to Q; Q is continued from here to the start
    std::vector<double> saddleGuess;   // two components
    double start{}, second{};          // two parameters near the tangency (a predicted merge and a small step from it)
    double segment{0.02};              // s0, the distance from Q at which the fundamental domain starts
    std::size_t samples{400};          // points of the fundamental domain in the search for folds
    std::size_t maxImages{24};         // largest n tried
    std::size_t continuationSteps{30};
    std::vector<std::size_t> angles;   // components taken modulo 2 pi relative to Q
    double tolerance{1e-13};           // on the parameter, relative
};

struct HomoclinicTangency {
    double parameter{};                // the tangency, from the largest n used
    double refinement{};               // its change when n was increased by one: the truncation error of W^s(Q) = {u = 0}
    std::vector<double> saddle;        // Q at the tangency
    double unstable{}, stable{};       // multipliers of DF^q at Q
    double fold{};                     // s*, the position of the tangent fold on the fundamental domain
    std::size_t images{};              // n
    double residual{};                 // |h| at the solution
    double homoclinicExponent{}, heteroclinicExponent{};
};

// Throws std::runtime_error when Q is lost, is not a saddle, or no fold comes near W^s(Q).
[[nodiscard]] HomoclinicTangency homoclinicTangency(const PlanarFamily& family, const HomoclinicTangencyOptions& options);

// Merges predicted from period-doubling parameters alone. With D_k = a_inf - a_k = C delta^-k (1 + A delta^-k + B lambda^k),
// lambda = -0.1236527 the second eigenvalue of the renormalization fixed point, the merges satisfy the same law with
//     C' = C r,  A' = A r,  B' = 2.951007 B,   r = -rho / delta,  rho = 0.8769427859
// (m_k - a_inf replaces -D_k). The ratios of C and A follow from rho; the ratio of B was measured in seven families of
// unimodal maps, where it agrees to eight digits. The last four flips given determine a_inf, C, A and B.
// Flips known to double precision are best given up to level 6 or 7: beyond that, rounding swamps the A and B terms.
struct MergePrediction {
    double accumulation{};
    double scale{}, curvature{}, irrelevant{};   // C, A, B
    std::vector<double> merges;                  // m_k for k = 1 .. count
};
[[nodiscard]] MergePrediction predictMerges(const std::vector<double>& flips, std::size_t count);

}  // namespace dynsyslab::core
