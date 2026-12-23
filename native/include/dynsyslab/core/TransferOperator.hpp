#pragma once
// Transfer (Perron-Frobenius) operators of maps on an explicitly chosen function space, their spectra, Ruelle-Pollicott
// resonances and essential spectral radii (docs/architecture/TRANSFER_OPERATORS.md).
//
// The spectrum of a transfer operator L f(x) = sum_{T y = x} f(y) / |det DT(y)| depends on the space it acts on. The space
// is therefore an explicit, recorded part of every computation (FunctionSpace), never implied by the discretization:
//  - "bv": L^1 / bounded variation. Ulam's box partition (Ulam 1960; Li 1976, J. Approx. Theory 17:177; for planar maps
//    Dellnitz & Junge 1999, SIAM J. Numer. Anal. 36:491 and Froyland 2001, Extracting dynamical behaviour via Markov
//    models). Essential radius lim sup |1/(T^n)'|^(1/n) (Hofbauer & Keller 1982, Math. Z. 180:119; Keller 1984).
//  - "analytic": holomorphic functions on a complex neighbourhood. On an interval: Chebyshev collocation (Bernstein-ellipse
//    spaces; Bandtlow & Jenkinson 2008, Adv. Math. 218:902; Wormell 2019, Numer. Math. 142:421). On the circle: Fourier
//    Galerkin, the Hardy space of the annulus |log|z|| < 2 pi radius (Slipantschuk, Bandtlow & Just 2013, Nonlinearity
//    26:3231). The operator of an analytic expanding map is compact there, essential radius 0 (Ruelle 1976, Invent. Math.
//    34:231).
//  - "ck": C^k on an interval, Chebyshev collocation; essential radius by Collet & Isola 1991 (Commun. Math. Phys. 139:551)
//    and Ruelle 1989 (Commun. Math. Phys. 125:239).
//  - "l2", "sobolev": L^2 and H^s of the circle or torus, Fourier Galerkin with weights (1 + |n|^2)^(s/2); essential radius
//    of an expanding circle map on H^s from Baladi 2018 (Dynamical Zeta Functions and Dynamical Determinants for
//    Hyperbolic Maps, Springer, ch. 2).
//  - "anisotropic": hyperbolic torus maps, Fourier Galerkin with weights exp(a(|n_u| - |n_s|)) (analytic, a = radius:
//    Slipantschuk, Bandtlow & Just 2017, Nonlinearity 30:2667) or (1 + |n_u|)^t (1 + |n_s|)^(-t) (finite order t: Baladi &
//    Tsujii 2007, Ann. Inst. Fourier 57:127; Gouezel & Liverani 2006, Ergod. Th. Dynam. Sys. 26:189; Faure, Roy & Sjostrand
//    2008, Open Math. J. 1:35).
// Eigenvalues inside the essential radius are not spectral data of the space; they are flagged as discretization
// artefacts. Each eigenvalue is also checked under refinement and small noise (Keller & Liverani 1999, Ann. Sc. Norm.
// Super. Pisa 28:141; Blank, Keller & Liverani 2002, Nonlinearity 15:1905).
// Ruelle-Pollicott resonances also come from periodic orbits, as zeros of the dynamical (Fredholm) determinant
// det(1 - z L) = exp(-sum_n z^n/n tr L^n) with the flat traces tr L^n = sum over T^n x = x of 1/|det(1 - DT^n(x))|, in
// 1-D (1/|Lambda|)/(1 - 1/Lambda) (Ruelle 1976; Cvitanovic, Artuso, Mainieri, Tanner & Vattay, Chaos: Classical and
// Quantum, ChaosBook.org, ch. 17-20; Christiansen, Cvitanovic & Rugh 1990, J. Phys. A 23:L713; Baladi & Tsujii 2008,
// Contemp. Math. 469:29 for the torus). Numerical evidence only: no enclosures.
#include <dynsyslab/core/IntervalMaps.hpp>
#include <dynsyslab/core/Pseudospectrum.hpp>

#include <array>
#include <complex>
#include <cstddef>
#include <functional>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace dynsyslab::core {

// The space L acts on (kinds in the header comment).
struct FunctionSpace {
    std::string kind{"bv"};
    double order{0};          // k of C^k, s of H^s, t of an anisotropic Sobolev space
    double radius{0};         // analytic weights exp(2 pi radius |n|); anisotropic analytic exp(2 pi radius (|n_u| - |n_s|))
    std::string geometry;     // "interval" or "circle" for 1-D maps (the doubling map differs on the two); "": the map's
};
[[nodiscard]] std::string functionSpaceLabel(const FunctionSpace& space);

using Point2 = std::array<double, 2>;

// A map as the discretizations need it. kind "interval" (catalogue maps of IntervalMaps.hpp, 1-D), "circle" (1-D maps
// taken mod 1 with a lift), "torus" (maps of [0,1)^2 mod 1 with a lift homotopic to a linear map) or "plane" (maps of a
// box, e.g. Henon or a stroboscopic period map).
struct TransferMap {
    std::string name, kind, label, reference;
    std::map<std::string, double> parameters;
    std::optional<IntervalMap> interval;              // catalogue 1-D maps: Ulam's method reuses IntervalTransfer.cpp
    double lower{0}, upper{1};
    std::function<double(double)> f, df;              // 1-D: the map on [lower, upper] (circle: mod 1) and its derivative
    std::function<double(double)> lift;               // circle maps: the lift F, F(x + 1) = F(x) + degree
    int degree{0};
    std::vector<double> laps;                         // 1-D: the ends of the monotone laps, lower .. upper
    // 2-D: the lifted step (no reduction) with the perturbation scaled by s in [0, 1] (s = 1: the map; torus maps at s = 0
    // are the linear map `linear`, used to find periodic orbits by continuation) and its Jacobian, row-major.
    std::function<Point2(const Point2&, double)> step;
    std::function<std::array<double, 4>(const Point2&, double)> jacobian;
    std::array<double, 4> linear{};                   // torus maps: the matrix of the linear part
    std::array<double, 4> box{0, 1, 0, 1};            // x0, x1, y0, y1
    bool wrapX{false};                                // plane maps: x is an angle, wrapped into [x0, x1)
    // Images of many points at once (period maps integrate in parallel); empty: step(., 1) per point.
    std::function<std::vector<Point2>(const std::vector<Point2>&)> batch;
    std::vector<std::complex<double>> exactResonances;   // when known in closed form, leading first
    std::string exactSource;
    std::string exactGeometry;                        // the geometry they hold on ("": any)
    [[nodiscard]] Point2 image(const Point2& x) const;   // one step, reduced (torus mod 1, angles wrapped)
};
// Catalogue: every interval map of IntervalMaps.hpp, "blaschke_circle" (z -> z (z - mu)/(1 - conj(mu) z), mu = r e^{i
// alpha}: parameters r, alpha; resonances (-mu)^n, (-conj mu)^n), "anosov_torus" (the Slipantschuk-Bandtlow-Just map of
// the cat map [[2,1],[1,1]], parameters r, alpha of lambda; resonances (-lambda)^n, (-conj lambda)^n), "cat_map" and
// "henon_map" (a, b).
[[nodiscard]] TransferMap transferMap(const std::string& name, const std::map<std::string, double>& parameters);
[[nodiscard]] std::vector<std::string> transferMapNames();

struct EssentialRadius {
    double radius{1};
    std::string status;      // "exact", "bound" (sampled n-step Lasota-Yorke bound), "estimate", "none"
    std::string formula, reference, note;
};
// The essential spectral radius of L on `space` (geometry resolved), by the formulas in the header comment.
[[nodiscard]] EssentialRadius essentialRadius(const TransferMap& map, const FunctionSpace& space, std::size_t steps = 6);

struct TransferOptions {
    std::size_t size{64};        // bins (1-D Ulam), Chebyshev nodes, Fourier cut-off K (|n| <= K), boxes a side (2-D Ulam)
    double refine{1.5};          // the refined size, size * refine, for the drift of each eigenvalue (<= 1: none)
    double noise{1e-3};          // Gaussian noise of this width for the noise shift (0: none)
    std::size_t count{16};       // eigenvalues reported
    std::size_t vectors{4};      // eigenvectors reported
    std::size_t samples{16};     // Ulam sample points per bin or box
    double tolerance{1e-3};      // a stable eigenvalue moves less than this under refinement and noise
    std::vector<std::complex<double>> grid;   // pseudospectrum points (Fourier discretizations)
};

struct TransferEigenpair {
    std::complex<double> value;
    double drift{-1};           // distance to the nearest eigenvalue at the refined size (-1: not computed)
    double noiseShift{-1};      // distance to the nearest eigenvalue with noise (-1: not computed)
    double residual{-1};        // ||(L - value) v|| / ||v|| in the space's norm (Fourier discretizations; -1: none)
    double condition{-1};       // ||v|| ||w|| / |w^H v| of the matrix: rounding moves the value by about condition * 1e-16 * ||L||
    bool insideEssential{false};   // |value| <= essential radius: not spectral data of this space
    bool stable{false};            // outside the essential radius, drift and noise shift below the tolerance
};

struct TransferSpectrum {
    std::string map, discretization, basis, dualMeaning;
    FunctionSpace space;
    std::size_t size{}, dimension{}, refinedDimension{};
    double noise{};
    std::vector<TransferEigenpair> eigenpairs;          // by modulus
    std::vector<std::complex<double>> refinedValues, noisyValues;
    EssentialRadius essential;
    // Right eigenvectors (densities, resonant states) and left ones (Koopman eigenfunctions or dual functionals) on the
    // grid (1-D: gridX; 2-D: row-major over gridY x gridX), first `vectors` eigenpairs.
    std::vector<double> gridX, gridY;
    std::vector<std::vector<std::complex<double>>> densities, dual;
    std::optional<Pseudospectrum> pseudospectrum;       // in the space's norm (Fourier discretizations)
    double exactError{-1};                               // largest distance of the leading exact resonances to the computed
    double escape{0};                                    // 2-D Ulam: mass leaving the kept classes per step (before conditioning)
    std::size_t closedClasses{0}, activeBoxes{0};          // 2-D Ulam: communicating classes kept (attractors), their boxes
    std::vector<std::string> notes;
};
[[nodiscard]] TransferSpectrum transferSpectrum(const TransferMap& map, const FunctionSpace& space, const TransferOptions& options);

// Resonances from periodic orbits: traces of L^n over the fixed points of T^n, the coefficients of the dynamical
// determinant and its zeros (resonances = 1 / zeros), with the drift between the last two truncations.
struct CycleExpansion {
    std::vector<double> orbitCounts, traces, coefficients;   // n = 1 .. maxPeriod; coefficients from c_0 = 1
    std::vector<std::complex<double>> resonances;           // by modulus
    std::vector<double> drift;                               // per resonance: to the nearest at maxPeriod - 1
    std::string formula, note;
};
// For full-branch expanding interval maps, expanding circle maps and torus maps homotopic to their linear part. A 1-D map
// with a lift is treated as a circle map unless geometry is "interval" (the doubling map: {1} on the circle, 2^-k on [0,1]).
[[nodiscard]] CycleExpansion cycleExpansion(const TransferMap& map, std::size_t maxPeriod, const std::string& geometry = "");

// Shared by the discretizations (TransferGalerkin.cpp, TransferUlam.cpp).
namespace transfer_detail {
struct DenseEigen {
    std::vector<std::complex<double>> values;            // by modulus
    std::vector<std::vector<std::complex<double>>> right, left;   // first `vectors`, coefficient vectors
    std::vector<double> conditions;                               // eigenvalue condition numbers of those
};
// Eigen-decomposition of the n x n complex matrix (row-major), leading `vectors` right and left eigenvectors.
DenseEigen denseEigen(const std::vector<std::complex<double>>& matrix, std::size_t n, std::size_t vectors);
double nearest(std::complex<double> z, const std::vector<std::complex<double>>& set);
void finishEigenpairs(TransferSpectrum& out, const DenseEigen& eig, std::size_t count);
TransferSpectrum chebyshevSpectrum(const TransferMap& map, const FunctionSpace& space, const TransferOptions& options);
TransferSpectrum fourierSpectrum(const TransferMap& map, const FunctionSpace& space, const TransferOptions& options);
TransferSpectrum ulamSpectrum1d(const TransferMap& map, const FunctionSpace& space, const TransferOptions& options);
TransferSpectrum ulamSpectrum2d(const TransferMap& map, const FunctionSpace& space, const TransferOptions& options);
// 1-D preimages of x with weights 1/|f'(y)| (laps scanned, monotone bisection).
std::vector<std::pair<double, double>> preimages(const TransferMap& map, double x);
}  // namespace transfer_detail

}  // namespace dynsyslab::core
