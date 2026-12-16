#pragma once
// Classical ergodic theory of one-dimensional maps (core/IntervalMaps.hpp) and of scalar orbit series.
// docs/architecture/ERGODIC_THEORY.md describes each tool and its checks.
//
//  - Birkhoff averages with convergence diagnostics: running means, batch-means standard errors and the difference of
//    the two halves (Birkhoff 1931, Proc. Natl. Acad. Sci. 17:656; batch means: Schmeiser 1982, Oper. Res. 30:556).
//  - Lyapunov exponents as Birkhoff averages of ln|f'| with the gap carried near the ends; the Pesin check compares them
//    with the metric entropy (Pesin 1977, Russ. Math. Surveys 32:55; Ledrappier 1981, Ergod. Th. Dynam. Sys. 1:77 for
//    interval maps; Ruelle 1978, Bol. Soc. Bras. Mat. 9:83 for the inequality h <= lambda).
//  - Invariant densities and the spectrum of the transfer operator by Ulam's method (Ulam 1960, A Collection of
//    Mathematical Problems; Li 1976, J. Approx. Theory 17:177; Dellnitz, Froyland & Sertl 2000, Nonlinearity 13:1171;
//    Keller & Liverani 1999, Ann. Sc. Norm. Super. Pisa 28:141).
//  - Topological entropy by lap counting (Misiurewicz & Szlenk 1980, Studia Math. 67:45; Milnor & Thurston 1988, Lecture
//    Notes in Math. 1342:465, h = lim (1/n) ln laps(f^n)) and by the kneading series of a unimodal map (Milnor & Thurston
//    1988), and metric entropy from block entropies of the lap partition (Shannon 1948; Kolmogorov 1958, Dokl. Akad. Nauk
//    SSSR 119:861; Sinai 1959, ibid. 124:768).
//  - Decay of correlations, exponential and polynomial fits (Ruelle 1978, Thermodynamic Formalism; Young 1998, Ann. of
//    Math. 147:585; Liverani, Saussol & Vaienti 1999 for intermittent maps).
//  - Return times: Kac's lemma, mean return time 1/mu(A) (Kac 1947, Bull. Amer. Math. Soc. 53:1002), and the exponential
//    law of rescaled returns to small sets (Hirata 1993, Ergod. Th. Dynam. Sys. 13:533).
//  - Recurrence plots and their quantification (Eckmann, Kamphorst & Ruelle 1987, Europhys. Lett. 4:973; Zbilut & Webber
//    1992, Phys. Lett. A 171:199; Marwan, Romano, Thiel & Kurths 2007, Phys. Rep. 438:237).
//  - Rotation numbers of circle maps (Poincare 1885, J. Math. Pures Appl. 1:167; the devil's staircase, Arnold 1961).
#include <dynsyslab/core/IntervalMaps.hpp>

#include <complex>
#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace dynsyslab::core {

struct BirkhoffAverage {
    double mean{}, standardError{};
    double halfDifference{};               // |mean of the first half - mean of the second half|
    bool converged{false};                 // standard error and half difference both below tolerance * scale
    std::vector<std::size_t> checkpoints;  // n, logarithmically spaced
    std::vector<double> running;           // mean of the first n values
    std::size_t count{};
};
// Birkhoff average of `values`; scale: a typical size of the observable (0: its standard deviation).
BirkhoffAverage birkhoffAverage(const std::vector<double>& values, double tolerance = 0.01, double scale = 0);

// ln|f'| along an orbit and its Birkhoff average.
BirkhoffAverage lyapunovExponent(const IntervalMap& map, const std::vector<MapPoint>& orbit, double tolerance = 0.01);

struct UlamOperator {
    double lower{}, upper{};
    std::size_t bins{};
    // Row-stochastic transitions in compressed rows: from bin i to columns[k] with weights[k], k in [rows[i], rows[i+1]).
    std::vector<std::size_t> rows, columns;
    std::vector<double> weights;
    std::vector<double> meanLogDerivative;   // per bin: the average of ln|f'| over its sample points
};
// Each bin is sampled samplesPerBin times its stretch |f'| (at most 64 times).
UlamOperator ulamOperator(const IntervalMap& map, std::size_t bins, std::size_t samplesPerBin = 64);

struct InvariantDensity {
    std::vector<double> centres, density;   // piecewise constant on the bins
    std::size_t iterations{};
    double residual{};                       // L1 change of the last iteration
};
// The fixed density of the Ulam matrix (lazy power iteration, so that periodic chains converge too).
InvariantDensity ulamDensity(const UlamOperator& ulam, double tolerance = 1e-12, std::size_t maxIterations = 20000);
// Leading eigenvalues of the Ulam matrix by modulus (dense; bins <= 1500).
std::vector<std::complex<double>> ulamSpectrum(const UlamOperator& ulam, std::size_t count);
// The Lyapunov exponent of the density: sum over bins of density * width * mean ln|f'|.
double densityLyapunov(const UlamOperator& ulam, const InvariantDensity& density);
// L1 distance between a density on bins and an exact density (averaged over each bin with 16 points).
double densityL1Error(const UlamOperator& ulam, const std::vector<double>& density, const std::function<double(double)>& exact);
// Orbit histogram as a density on the bins of `ulam`.
std::vector<double> orbitHistogram(const UlamOperator& ulam, const std::vector<double>& orbit);

struct LapCounts {
    std::vector<double> laps;       // laps of f^n, n = 1 .. reached
    std::vector<double> estimates;  // ln(laps_n) / n
    std::vector<double> ratios;     // ln(laps_n / laps_(n-1)), converging faster
    double entropy{};               // the last ratio
    bool truncated{false};          // stopped at the piece limit
};
LapCounts lapCounts(const IntervalMap& map, std::size_t maxIterate = 30, std::size_t maxPieces = 2000000);

struct Kneading {
    std::string itinerary;      // symbols L, C, R of f^k(c), k = 1 ..
    std::vector<int> signs;     // theta_k, the cumulative orientation
    double entropy{};           // ln(1/s), s the smallest zero of the kneading series in (0, 1); 0 if none
    double zero{1};
};
// For maps with one turning point (IntervalMap::turningPoint); throws otherwise.
Kneading kneading(const IntervalMap& map, std::size_t terms = 200);

struct BlockEntropy {
    std::vector<double> blockEntropies;   // H_n, n = 1 .. maxBlock
    std::vector<double> rates;            // H_n - H_(n-1)
    double entropy{};                     // the rate at the longest reliable block
};
// Shannon block entropies of the orbit's lap itinerary (the partition by IntervalMap::cuts).
BlockEntropy blockEntropy(const IntervalMap& map, const std::vector<double>& orbit, std::size_t maxBlock = 16);

struct Correlations {
    std::vector<double> lags, values;   // normalized autocorrelation rho(k)
    double noise{};                     // 3 / sqrt(N): values below it are not resolved
    std::optional<double> exponentialRate;   // gamma in |rho| ~ e^(-gamma k)
    std::optional<double> powerExponent;     // beta in |rho| ~ k^(-beta)
    std::size_t fitted{};                    // lags used by the fits
};
Correlations correlationDecay(const std::vector<double>& values, std::size_t maxLag);

struct ReturnTimes {
    double setLower{}, setUpper{};
    double visitFraction{};               // the empirical measure of the set
    std::optional<double> measure;        // from an exact or Ulam density, for Kac's lemma
    double meanReturn{};                  // compare with 1 / measure
    std::size_t returns{};
    std::vector<double> histogramEdges, histogram;   // of t mu(A), with the exponential law e^-s for comparison
    double exponentialDistance{};         // Kolmogorov-Smirnov distance to 1 - e^-s
};
ReturnTimes returnTimes(const std::vector<double>& orbit, double lower, double upper, std::optional<double> measure,
                        std::size_t histogramBins = 40);

struct RecurrencePlot {
    std::size_t size{}, cells{};
    double epsilon{};
    std::vector<double> image;   // cells x cells, fraction of recurrent pairs per cell (row-major)
    double recurrenceRate{}, determinism{}, meanDiagonal{}, longestDiagonal{}, diagonalEntropy{};
};
// Recurrence of the first `size` points (|x_i - x_j| < epsilon), diagonal lines of length >= minLine.
RecurrencePlot recurrencePlot(const std::vector<double>& orbit, std::size_t size, double epsilon, std::size_t minLine = 2,
                              std::size_t cells = 300);

// (F^n(x0) - x0) / n of the lift F of a circle map.
double rotationNumber(const IntervalMap& map, double x0, std::size_t transient, std::size_t count);

}  // namespace dynsyslab::core
