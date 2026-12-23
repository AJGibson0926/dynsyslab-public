#pragma once
// Period-doubling cascades of one-parameter families of maps of the interval and of the Henon map, in double-double
// arithmetic (numerics/DoubleDouble.hpp, about 32 digits), so that flips and band merges can be followed to levels where
// the corrections to Feigenbaum scaling fall below double precision.
//
//  - A flip of level k is a parameter a_k and a point z of a period-p orbit, p = 2^(k-1), with f^p(z) = z and a multiplier
//    -1: det(D f^p(z) + I) = 0. Newton's method on (z, a) uses the monodromy and its derivatives in z and a, propagated
//    along the orbit (Feigenbaum 1978, J. Stat. Phys. 19:25; for the Henon map, Derrida, Gervois & Pomeau 1979, J. Phys. A
//    12:269 and Collet, Eckmann & Koch 1981, J. Stat. Phys. 25:1).
//  - A band merge of level k (2^k bands become 2^(k-1)) of a unimodal map with critical point c is the Misiurewicz
//    parameter where f^(3q)(c), q = 2^(k-1), lands on the unstable orientation-reversing period-q orbit: the q-fold
//    renormalization is at its 2 -> 1 merge, where g^3(c) is g's fixed point (Lorenz 1980, Ann. N.Y. Acad. Sci. 357:282;
//    Misiurewicz 1981, Publ. Math. IHES 53:17). Newton's method on f^(4q)(c) - f^(3q)(c) = 0 from a predicted parameter.
//  - The k-th renormalization of a unimodal map symmetric about c is g_k(x) = (f^(2^k)(c + L_k x) - c) / L_k with
//    L_k = f^(2^k)(c) - c, normalized so that g_k(0) = 1 (Collet & Eckmann 1980, Iterated Maps on the Interval, sec. III.3).
//  - Planar families also report ln |det D f^p| summed along each flipping orbit; s = -ln det is the area shrink per orbit
//    period, the variable on which the ratios cross over from the area-preserving 8.7211 to 4.6692 (Zisook 1981, Phys. Rev. A
//    24:1640; van der Weele, Capel, Calkoen & Post 1986, Physica A 135; core/CascadeAnalysis.hpp). Their doubled orbits are
//    seeded along the -1 eigenvector of the parent orbit and the nearest cycle inside the stability window 0 < chi <=
//    2 (1 + det), chi = det(D f^p + I), is kept, so area-preserving and weakly dissipative maps (no attractor to settle on)
//    are followed as well.
// Numerical evidence only: no enclosures.
#include <dynsyslab/numerics/DoubleDouble.hpp>

#include <cstddef>
#include <string>
#include <vector>

namespace dynsyslab::core {

using numerics::DoubleDouble;

enum class MapFamilyKind {
    Logistic,           // a x (1 - x), c = 1/2
    Quadratic,          // 1 - a x^2, c = 0
    Sine,               // a sin(pi x), c = 1/2
    QuarticQuadratic,   // 1 - a x^2 + epsilon x^4, c = 0
    Henon,              // (x, y) -> (1 - a x^2 + y, b x); b < 0 preserves orientation (Henon 1976, Commun. Math. Phys. 50:69)
    HenonVariable,      // (x, y) -> (1 - a x^2 + y, -b x + epsilon x^2): Jacobian b - 2 epsilon x varies along the orbit
    StandardDissipative // (x, y) -> (x + y', y'), y' = b y + a sin x, x mod 2 pi: the dissipative standard map, Jacobian b
                        // (Chirikov 1979, Phys. Rep. 52:263; Zaslavsky 1978, Phys. Lett. A 69:145)
};

struct MapFamily {
    MapFamilyKind kind{MapFamilyKind::Logistic};
    double epsilon{0};   // quartic coefficient (QuarticQuadratic); x^2 coefficient of the second component (HenonVariable)
    double b{0};         // Henon's second parameter; b0 of HenonVariable; the contraction b of StandardDissipative
    [[nodiscard]] std::size_t dimension() const {
        return kind == MapFamilyKind::Henon || kind == MapFamilyKind::HenonVariable || kind == MapFamilyKind::StandardDissipative ? 2 : 1;
    }
    [[nodiscard]] bool angular() const { return kind == MapFamilyKind::StandardDissipative; }   // x compared modulo 2 pi
    [[nodiscard]] double criticalPoint() const;   // c of the one-dimensional families; 0 for Henon (x component)
};

// Parses "logistic", "quadratic", "sine", "quartic_quadratic", "henon", "henon_variable", "standard_dissipative"; throws
// otherwise.
[[nodiscard]] MapFamilyKind mapFamilyKind(const std::string& name);

// One step z -> f(z; a) of the family (z has dimension() entries).
[[nodiscard]] std::vector<DoubleDouble> mapStep(const MapFamily& family, const std::vector<DoubleDouble>& z, DoubleDouble a);

struct MapFlip {
    std::size_t period{};              // the orbit losing stability
    DoubleDouble parameter;            // a_k
    std::vector<DoubleDouble> point;   // a point of the orbit
    double otherMultiplier{};          // the multiplier besides -1 (Henon: det / -1); 1D: none (NaN)
    double residual{};                 // max |f^p(z) - z|, |det(M + I)| at the solution
    double logDet{};                   // sum of ln |det D f| along the orbit (1D families: 0, as (f^p)' = -1 at a flip)
};

struct MapMerge {
    std::size_t bands{};               // 2^k bands merge into 2^(k-1)
    DoubleDouble parameter;            // m_k
    DoubleDouble landing;              // f^(3q)(c), a point of the unstable period-q orbit
    double orbitMultiplier{};          // (f^q)'(landing): < -1 for the orientation-reversing orbit
    double residual{};
};

struct MapCascadeOptions {
    double parameterStart{};           // the fixed point is attracting here
    double parameterStep{};            // marching step for the first flip
    std::size_t levels{12};            // flips to locate (periods 1 .. 2^(levels-1))
    std::size_t merges{0};             // band merges to locate (1D families only; needs levels >= merges + 2)
    std::vector<double> startState;    // planar families: guess of the attracting fixed point at parameterStart (empty: the
                                       // family's own guess; Newton refines it, settling by iteration is the fallback)
};

struct MapCascade {
    std::vector<MapFlip> flips;
    std::vector<MapMerge> merges;
    DoubleDouble accumulation;         // Aitken extrapolation of the last three flips
};

// Flips (and, for 1D families, merges) of the family; stops early if Newton fails at a level.
[[nodiscard]] MapCascade mapCascade(const MapFamily& family, const MapCascadeOptions& options);

// g_k(x_i) for k = 0..levels at the nodes (1D families symmetric about c only), in double-double.
[[nodiscard]] std::vector<std::vector<DoubleDouble>> renormalizationSamples(const MapFamily& family, DoubleDouble parameter,
                                                                           std::size_t levels, const std::vector<double>& nodes);

// Feigenbaum's delta, 30 digits (Briggs 1991, Math. Comp. 57:435), as a double-double.
[[nodiscard]] DoubleDouble feigenbaumDelta();
[[nodiscard]] DoubleDouble parseDoubleDouble(const std::string& decimal);

}  // namespace dynsyslab::core
