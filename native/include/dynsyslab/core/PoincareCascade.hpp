#pragma once
// Period-doubling cascades of autonomous flows, followed on a Poincare return map (core/PoincareReturnMap.hpp; library
// dynsyslab_poincare; docs/architecture/POINCARE_CASCADES.md).
//
// The search follows an attracting cycle of the return map in a system parameter mu, brackets each flip on the sign of
// chi = det(DP^p + I) (the rule of the stroboscopic flip_cascade, FlipCascadeSupport.hpp, whose chi it reuses), refines it
// by the Illinois method and switches to the doubled cycle seeded along the -1 eigenvector (Feigenbaum 1978, J. Stat. Phys.
// 19:25; Collet, Eckmann & Koch 1981, J. Stat. Phys. 25:1). Per flip it reports ln |det DP^p| summed over the cycle, which is
// the divergence integral over the flow period, so the crossover tables of CascadeAnalysis.hpp apply unchanged.
//
// Return-time drift. Past an autonomous flip the doubled cycle's flow period is not twice the parent's: with
// sigma = ln |Lambda| / T_p the parent's expansion rate,
//     T_2p / (2 T_p) - 1 = -(q/k) sigma + O(sigma^2),
// where q/k is a ratio of normal-form coefficients of the autonomous flip (zero for a forced flow, whose period is the
// forcing period). returnTimeDrift measures the ratio on a sequence of parameter offsets.
// Numerical continuation in double precision, not a certificate.
#include <dynsyslab/core/HomoclinicTangency.hpp>
#include <dynsyslab/core/PoincareReturnMap.hpp>

#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace dynsyslab::core {

// The system at a parameter value (the section and settings are fixed).
using AutonomousFamily = std::function<std::shared_ptr<const ODESystem>(double parameter)>;

struct PoincareCascadeOptions {
    double parameterStart{}, parameterEnd{};
    double initialStep{};               // first march step (0: 1/200 of the interval)
    std::size_t levels{5};
    std::size_t settleReturns{500};     // returns discarded before the base period is read
    std::size_t maxBasePeriod{32};
    double periodTolerance{1e-4};       // relative distance for reading the base period after settling
    double parameterTolerance{1e-12};   // relative, for the Illinois refinement
    double orbitTolerance{1e-11};
    std::size_t maxNewtonIterations{40};
    double newtonCap{0.1};
    std::size_t stepsPerLevel{12};      // march steps per expected gap (the previous gap over 4.669)
};

struct PoincareFlip {
    std::size_t period{};               // returns per cycle
    double parameter{};
    PoincareOrbit orbit;                // the cycle at the flip
    std::vector<double> state;          // its first point in state coordinates
    std::vector<double> flipVector;     // unit eigenvector of the -1 multiplier at points[0]
    double splittingMin{}, splittingMax{};  // |y_i - y_{i+p/2}| over the cycle (NaN for odd p)
};

struct PoincareCascadeReport {
    std::size_t basePeriod{};
    std::vector<PoincareFlip> flips;
    std::string stopReason;
    double stoppedAt{};
    std::size_t stoppedPeriod{};
};

[[nodiscard]] PoincareCascadeReport poincareCascade(const AutonomousFamily& family, const PoincareSection& section,
                                                    const PoincareSettings& settings, const std::vector<double>& initialState,
                                                    const PoincareCascadeOptions& options);

struct ReturnTimeDriftRow {
    double offset{}, parameter{};
    double parentPeriod{};      // T_p of the (now unstable) parent cycle
    double multiplier{};        // its real multiplier Lambda < -1
    double sigma{};             // ln |Lambda| / T_p
    double doubledPeriod{};     // T_2p
    double drift{};             // T_2p / (2 T_p) - 1
    double ratio{};             // -drift / sigma, which tends to q/k
    double splitting{};         // |y_0 - y_p| of the doubled cycle
};

struct ReturnTimeDrift {
    std::vector<ReturnTimeDriftRow> rows;
    double limit{};             // the ratio extrapolated linearly to offset 0 from the two smallest offsets
};

// Offsets are measured from the flip in the direction of the cascade (`direction` = +1 or -1).
[[nodiscard]] ReturnTimeDrift returnTimeDrift(const AutonomousFamily& family, const PoincareSection& section,
                                              const PoincareSettings& settings, const PoincareFlip& flip, int direction,
                                              const std::vector<double>& offsets, const PoincareCascadeOptions& options);

// The return map of a three-dimensional flow as a planar family in section coordinates, for homoclinicTangency.
[[nodiscard]] PlanarFamily poincarePlanarFamily(const AutonomousFamily& family, const PoincareSection& section,
                                                const PoincareSettings& settings);

}  // namespace dynsyslab::core
