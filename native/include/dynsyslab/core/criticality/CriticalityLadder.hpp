#pragma once
// The criticality ladder: the Feigenbaum fixed points g_z of period-doubling renormalization for critical orders
// z = 2, 4, 6, certified in one space, their unstable spectra, the heteroclinic crossover connections g_6 -> g_4 -> g_2
// and the crossover scaling of two-parameter families near a tricritical point. docs/architecture/CRITICALITY_LADDER.md;
// theory in research/theory-compendium/CRITICALITY-LADDER.md.
//
// Spaces. (i) The certificate of g_z works in the class F_z of maps f(x) = Phi(x^z), Phi(u) = 1 + u phi(u), phi analytic on
// the disk |u - c| <= rho, with R f(x) = f(f(s x)) / s, s = f(1) = 1/alpha, i.e. (R Phi)(u) = Phi(Phi(s^z u)^z) / s: the
// operator of certify/RenormalizationBall.hpp with power z (Lanford 1982, Bull. AMS 6:427, for z = 2; the class is
// R-invariant and holds g_z: Epstein 1986, Commun. Math. Phys. 106:395; Martens 1998, Ann. Math. 147:543; Eckmann &
// Wittwer 1985, Lecture Notes in Physics 227). (ii) All even maps split as sum_r x^r B_r(x^z), r = 0, 2, .., z-2; DR(g_z) is block triangular in this splitting and
// the block of residue r > 0 is the weighted composition operator B -> alpha^(1-r) K(u) B(u / alpha^z), K(x^z) = g'(g(x/alpha)),
// whose spectrum is {0} and alpha^(z-r-zi), i >= 0 (Kamowitz 1981, Proc. AMS 83:517). So the even spectrum is that of
// DR on F_z plus these explicit powers (Theorem LC2 of research/theory-compendium/CRITICALITY-LADDER.md); the unstable ones
// are alpha^(z-r) = alpha^(z-k), and the lowest nonzero coefficient a_k (k < z) obeys the exact cocycle
// a_k(R f) = f'(f(0)) alpha^(1-k) a_k(f) (Theorem LC1).
//
// Hyperbolicity for even z: Avila & Lyubich (2011, Publ. IHES 114:171). Numerical constants for z = 4, 6: Chang, Wortis &
// Wright (1981, Phys. Rev. A 24:2669), Hu & Mao (1982, Phys. Rev. A 25:3259), Briggs (1991, Math. Comp. 57:435).
#include <dynsyslab/core/CertifiedJets.hpp>

#include <cstddef>
#include <string>
#include <vector>

namespace dynsyslab::core::criticality {

struct LadderSettings {
    std::size_t terms{30};      // coefficients of phi (degree terms - 1 in w = u - c)
    double c{0.7};              // disk centre in u = x^z
    double rho{1.5};            // disk radius
    double countRadius{0.5};    // the spectral count proves every other eigenvalue of DR on F_z lies inside this radius
    int newtonSteps{12};
    int chebyshev{48};          // Chebyshev coefficients of the float tools (psi on t = x^2 in [0, 1])
    std::vector<double> sideAmplitudes{1e-3, 1e-4, 1e-5};   // a of the kneading side certificates (both signs)
    double sideT{1e-6};         // t1: the side certificates hold for every t in [0, t1]
};
// The disks found by a search over (c, rho) for the ratio of the inner maps' norms to rho (CRITICALITY_LADDER.md):
// z = 2: (0.7, 1.5), 30 terms; z = 4: (0.575, 0.765), 40 terms; z = 6: (0.525, 0.575), 64 terms.
LadderSettings defaultSettings(int z);

// A disc {|mu - centre| <= radius} proved to hold exactly one eigenvalue of DR(f) for every f in the fixed point's ball.
struct EigenDisc { double centre{}, radius{}; };

// The certified spectral count: exactly `discs.size()` eigenvalues of DR(g) on F_z lie outside the circle of radius `rho`
// (counted with multiplicity), one in each disc; `stableNorm` is the weighted norm of the complementary block.
struct SpectralCount {
    bool proved{false};
    double rho{}, stableNorm{}, eta{};
    std::vector<EigenDisc> discs;
    std::string note;
};

// The certified kneading side of every map in a ball: x -> Phi(x^z) - t x^2 with Phi = 1 + u (phi + a eta)(u - c), phi
// in g_z's certified ball, eta in the certified ball of the delta eigenvector (normalized to largest coefficient 1) and
// t in [0, t1]. side +1 / -1: above / below Feigenbaum's kneading sequence in the twisted order, decided at symbol
// `symbols`; 0: not decided (an iterate's interval met 0). The input of Theorem LC4 (CRITICALITY_LADDER.md).
struct SideCertificate { double a{}, t1{}; int side{0}; std::size_t symbols{0}; double width{}; std::string note; };

struct CriticalFixedPoint {
    int z{2};
    LadderSettings settings;
    double radius{}, Y{}, Z{};               // Newton-Kantorovich ball of g_z (phi) in the weighted l1 norm
    Enclosure s, alpha;                      // s = g(1) = 1/alpha
    Enclosure delta;                         // the eigenvalue of the period-doubling direction (certified eigenpair)
    Enclosure leading;                       // Phi'(0): the coefficient of x^z (nonzero)
    Enclosure derivativeAtOne;               // g'(1) = z Phi'(1); Theorem LC1 says it equals alpha^(z-1)
    Enclosure alphaPower;                    // alpha^(z-1)
    std::vector<Enclosure> lowOrder;         // alpha^(z-k), k = 2, .., z-2: the unstable eigenvalues outside F_z (Theorem LC2)
    std::vector<Enclosure> coordinate;       // alpha^(-k), k = 2, .., z-2: the next eigenvalue of each residue block
    SpectralCount count;                     // the count of DR on F_z
    std::vector<SideCertificate> sides;      // kneading sides of g_z + a eta - t x^2 (settings.sideAmplitudes, both signs)
    std::vector<double> phi;                 // midpoints of phi (w powers)
    double seconds{};
};

// Certify g_z (z in {2, 4, 6}) in F_z: Newton-Kantorovich for the fixed point, the eigenpair of delta_z, the identity
// g'(1) = alpha^(z-1), and the spectral count outside settings.countRadius; the low-order eigenvalues from Theorem LC2.
CriticalFixedPoint certifyCriticalFixedPoint(int z, const LadderSettings& settings);

// ---- Float tools (no enclosures): the connections and the crossover graph. Even maps f(x) = psi(x^2) with psi as a
// Chebyshev series on t in [0, 1] in double-double; R psi(t) = psi(psi(s^2 t)^2) / s is evaluated at the Chebyshev nodes,
// where every argument is real and in [0, 1], so no complex domain is needed (Trefethen 2013, Approximation Theory and
// Approximation Practice, SIAM, ch. 3-8). ----

// The float spectrum of DR(g_z) on all even maps (Chebyshev tools), largest moduli first: the check of Theorem LC2
// (delta_z, the powers alpha^(z-k), alpha^(-k), and the stable spectrum of F_z).
struct FloatEigen { double re{}, im{}; };
std::vector<FloatEigen> evenSpectrum(int z, std::size_t count, const LadderSettings& settings);

struct ConnectionStep {
    int level{};
    double a2{}, a4{};                 // coefficients of x^2 and x^4 of f (psi'(0), psi''(0)/2)
    double multiplier{};               // f'(f(0)) / alpha_f: the exact factor of a_2 for this step (Theorem LC1)
    double alpha{};                    // 1 / f(1)
    double distanceSource{}, distanceTarget{};   // weighted l1 distances to the source and target fixed points
    double koenigs{};                  // lambda^n t: the linearizing coordinate along the connection (h o R = lambda h)
    double correction{};               // a_k(f_n) / (-lambda^n t): the coordinate correction (1 near the source)
    double ratio{};                    // growth of the transverse tangent d f_n / d a over this step (delta_source -> delta_target)
};

struct ConnectionResult {
    int source{4}, target{2};
    double lambda{};                   // the unstable eigenvalue that drives the connection (alpha_source^(source-k))
    double deltaSource{}, deltaTarget{};
    double theta{};                    // log delta_source / log lambda: the crossover exponent
    double start{};                    // the amplitude along the weak eigenvector at level 0
    double shift{};                    // the delta-component found by the shooting
    std::vector<ConnectionStep> steps;
    std::string note;
};

// Float shooting for the heteroclinic connection source -> target (4 -> 2, 6 -> 4 inside Sigma_4, 6 -> 2): the start
// g_source + t v_weak + a v_delta, with a found by bisection on the side of escape after `levels` renormalizations.
ConnectionResult shootConnection(int source, int target, double t, int levels, const LadderSettings& settings);

// The crossover graph on the unstable manifold of g_4: for each y in `ys`, the delta-coordinate G(y) of the connection on the
// slice of weak coordinate y, and G(y) / y^theta (constant or log-periodic, Proposition LC5).
// The fit G(y) = y^theta (P0 + P1 cos(2 pi u) + Q1 sin(2 pi u)) + c2 y^2 + c3 y^3, u = log y / log lambda, separates the
// analytic chart corrections (c2, c3) from the log-periodic profile (P0, P1, Q1).
struct CrossoverGraph {
    double theta{}, lambda{};
    std::vector<double> y, G, profile;
    std::vector<double> fit;          // P0, P1, Q1, c2, c3
    double fitResidual{};             // largest |residual| / |G|
};
CrossoverGraph crossoverGraph(int source, const std::vector<double>& ys, int levels, const LadderSettings& settings);

// ---- Two-parameter families near a tricritical point (Theorem LC6). ----

// Superstable parameters mu_n (f^(2^n)(0) = 0) of f(x) = mu - eps x^2 - x^4, n = 0..levels, in double-double, and the
// gap ratios delta_n = (mu_n - mu_(n-1)) / (mu_(n+1) - mu_n).
struct FamilyCascade {
    double eps{}, b{};
    std::vector<double> mu, ratio;
    double muInfinity{};               // geometric extrapolation
};
FamilyCascade quarticCascade(double eps, int levels);
// The planar quartic Henon-like family (x, y) -> (mu - eps x^2 - x^4 - b y, x): parameters where the period-2^n orbit has
// trace(DF^(2^n)) = 0 (the planar analogue of superstability), n = 0..levels.
FamilyCascade planarQuarticCascade(double eps, double b, int levels);

}  // namespace dynsyslab::core::criticality
