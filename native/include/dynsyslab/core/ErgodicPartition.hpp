#pragma once
// Ergodic partition and ergodic quotient of sampled orbits (docs/architecture/ERGODIC_PARTITION.md).
//
// The ergodic partition splits state space into invariant sets on which the time averages
//     f*(x) = lim (1/N) sum_{n<N} f(P^n x)
// of every observable f are constant (Mezic & Wiggins, Chaos 9:213, 1999). The averages are the projections of f onto
// the eigenvalue-1 (invariant) eigenspace of the Koopman operator (Mezic, Nonlinear Dyn. 41:309, 2005). Colouring each
// initial condition by such averages is the mesochronic plot (Levnajic & Mezic, Chaos 20:033114, 2010; reviewed in
// Budisic, Mohr & Mezic, Chaos 22:047510, 2012).
//
// Dictionary: Fourier harmonics f_k(u) = exp(2 pi i k.u) of the box coordinates u = (x - lower) / (upper - lower), for
// wave vectors 0 < |k|_inf <= K (one of each pair +-k, since f_{-k} = conj f_k for real data). The vector of averages
// a_k(x) = f_k*(x) is a point of the ergodic quotient. Distance between two orbits: the Sobolev H^{-s} norm of the
// difference of their empirical measures,
//     D(x, y)^2 = sum_k w_k |a_k(x) - a_k(y)|^2,   w_k = [1 + (2 pi |k|_2)^2]^{-s},   s = (dim + 1) / 2
// (Budisic & Mezic, Physica D 241:1255, 2012, eq. 3), here divided by sqrt(sum_k w_k) so that it lies in [0, 2].
//
// Convergence (our rule, after the averaging tolerance of Budisic & Mezic 2012, appendix A): the averages over the first
// and the second half of the samples are compared; error = D(first half, second half) / 2 estimates the error of the
// full average (a regular orbit converges as 1/N, a mixing one as 1/sqrt(N)). An orbit whose error exceeds the
// tolerance, or that has too few samples, is "not converged" and never receives a component.
//
// Components: single linkage (the connected-component segmentation Budisic & Mezic 2012, sec. 4, suggest) joins two
// converged orbits when D <= max(joinFloor, joinFactor (error_i + error_j)).
#include <complex>
#include <cstddef>
#include <filesystem>
#include <optional>
#include <utility>
#include <string>
#include <vector>

namespace dynsyslab::core {

inline constexpr const char* kSweepErgodicSchema = "dynsyslab.sweep-ergodic/v1";

// The box of the Fourier dictionary. An angle component uses lower = -pi, upper = pi: its harmonics are exact.
// Samples outside the box are still valid (the harmonics are periodic functions), only less well resolved.
struct ErgodicBox {
    std::vector<double> lower, upper;
};

struct ErgodicSettings {
    std::size_t maxWave{0};        // K; 0: the largest K with at most 64 wave vectors (at most 8)
    double tolerance{0.05};        // convergence: largest error of a labelled orbit (normalised distance)
    std::size_t minSamples{16};    // fewer samples: not converged
    double joinFloor{0.02};        // components: join radius for exactly converged (periodic) orbits
    double joinFactor{3.0};        // components: join radius in units of the two orbits' errors
};

struct ErgodicDictionary {
    std::size_t dimension{};
    std::vector<std::vector<int>> waves;   // half lattice, |k|_inf <= K, first non-zero entry positive
    std::vector<double> weights;           // w_k
    double weightSum{};
    std::size_t maxWave{};
};

[[nodiscard]] std::size_t defaultErgodicMaxWave(std::size_t dimension);
[[nodiscard]] ErgodicDictionary ergodicDictionary(std::size_t dimension, std::size_t maxWave);

struct ErgodicAverages {
    std::vector<std::complex<double>> coefficients;   // a_k, in dictionary order
    double error{};                                    // D(first half, second half) / 2
    std::size_t samples{};
    [[nodiscard]] bool converged(const ErgodicSettings& settings) const {
        return samples >= settings.minSamples && !coefficients.empty() && error <= settings.tolerance;
    }
};

// Averages of the dictionary over row-major samples (count x dimension), in time order.
[[nodiscard]] ErgodicAverages ergodicAverages(const double* states, std::size_t count, const ErgodicBox& box,
                                              const ErgodicDictionary& dictionary);
// Normalised Sobolev distance, in [0, 2].
[[nodiscard]] double ergodicDistance(const ErgodicAverages& a, const ErgodicAverages& b, const ErgodicDictionary& dictionary);
// Weighted real coordinates sqrt(w_k) (Re a_k, Im a_k) / sqrt(sum w): their Euclidean distance is ergodicDistance.
[[nodiscard]] std::vector<double> ergodicCoordinates(const ErgodicAverages& a, const ErgodicDictionary& dictionary);

struct ErgodicComponents {
    std::vector<long> component;      // per orbit; -1: not converged
    std::vector<std::size_t> size;   // per component, numbered by first member
};
[[nodiscard]] ErgodicComponents ergodicComponents(const std::vector<const ErgodicAverages*>& orbits,
                                                  const ErgodicDictionary& dictionary, const ErgodicSettings& settings);

// Sweep colouring: the orbits of each parameter column (coordinates within columnTolerance of its first) are split into
// components; each component's mean quotient point is projected on the two leading principal axes of all component
// means of the sweep. Since D is Euclidean in ergodicCoordinates, these axes are the classical multidimensional
// scaling of the ergodic quotient (Torgerson 1952, Psychometrika 17:401), so the hue means the same in every column.
struct ErgodicSweepOrbit {
    double coordinate{};
    const ErgodicAverages* averages{};   // null: no averages stored
};
struct ErgodicSweepColours {
    std::vector<long> component;          // per orbit: its component within the column; -1 not converged or absent
    std::vector<double> first, second;    // per orbit: rank of its component's principal coordinates, in [0, 1]
    std::size_t components{};
};
[[nodiscard]] ErgodicSweepColours ergodicSweepColours(const std::vector<ErgodicSweepOrbit>& orbits,
                                                      const ErgodicDictionary& dictionary,
                                                      const ErgodicSettings& settings, double columnTolerance);

// Sidecars: the averages of the orbits of one sweep chunk (or run archive), written once, beside the orbit labels
// (SweepOrbitLabels.hpp): <root>/sweep_ergodic/<the labels' hash>.json. The box is fixed once per root
// (<root>/sweep_ergodic/box.json) so that averages from every chunk and sweep are comparable.
struct SweepErgodicOrbit {
    std::size_t row{};
    double coordinate{};
    ErgodicAverages averages;
};
struct SweepErgodic {
    std::string source;
    ErgodicBox box;
    std::size_t maxWave{};
    std::vector<SweepErgodicOrbit> orbits;
};
[[nodiscard]] std::filesystem::path sweepErgodicPath(const std::filesystem::path& archiveRoot, const std::string& key);
[[nodiscard]] std::filesystem::path sweepErgodicBoxPath(const std::filesystem::path& archiveRoot);
void writeSweepErgodic(const std::filesystem::path& path, const SweepErgodic& sidecar);   // throws if it exists
[[nodiscard]] std::optional<SweepErgodic> readSweepErgodic(const std::filesystem::path& path);
void writeErgodicBox(const std::filesystem::path& path, const ErgodicBox& box, std::size_t maxWave);
[[nodiscard]] std::optional<std::pair<ErgodicBox, std::size_t>> readErgodicBox(const std::filesystem::path& path);

}  // namespace dynsyslab::core
