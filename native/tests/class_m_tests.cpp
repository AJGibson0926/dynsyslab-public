// Tests of the class-M landing computation (core/ClassMLanding.hpp). A synthetic Misiurewicz map with known constants,
// f(x) = 1 - 2 x^2 on [-1, 1] (conjugate to the full tent map by x = cos(theta); the critical orbit 0 -> 1 -> -1 lands on the fixed point -1,
// multiplier 4), is checked against brute-force orbits: the certified a_1 and c_1 must not exceed the sampled values (soundness) and must be
// within a fixed factor of them (not vacuous), T(x) must obey the certified bound; negative controls: weights collapse above the Lyapunov
// exponent, and (S) fails at lambda_* = 1/4 where e^(lambda B) is too large. Then the real merge map of the certified jets.
#include <dynsyslab/core/CertifiedJets.hpp>

#include "../src/certify/ClassM.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <random>
#include <stdexcept>

namespace {
using namespace dynsyslab::core;
using namespace dynsyslab::core::certify;

void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }

class Chebyshev final : public MapEval {   // f(x) = 1 - 2 x^2 = Phi(x^2)
public:
    MapJets jets(Interval x) const override { return {Interval(1) - Interval(2) * x * x, Interval(-4) * x, Interval(-4)}; }
    Interval phi(Interval z) const override { return Interval(1) - Interval(2) * z; }
    Interval phiPrime(Interval) const override { return Interval(-2); }
};

ClassMOptions chebyshevOptions(double delta1, double lambda) {
    ClassMOptions o;
    o.delta1 = delta1; o.lambdaStar = lambda; o.domain = 1.0; o.landingSteps = 2;
    o.rStar = 0.2; o.rDeep = 1e-3; o.assumeInvariant = true;   // f([-1, 1]) = [-1, 1] by hand
    return o;
}

// The sampled infimum of |(f^n)'| e^(-lambda n) over landing orbits at scale delta (n <= 60), from random x.
double sampledLanding(double delta, double lambda, std::size_t samples) {
    std::mt19937_64 rng(7);
    std::uniform_real_distribution<double> U(-1, 1);
    double best = 1;
    for (std::size_t i = 0; i < samples; ++i) {
        // start inside the preimages of C so that landing happens: x = cos(theta), landing when |cos(2^n theta)| < delta
        double x = U(rng), d = 1;
        for (int n = 1; n <= 60; ++n) {
            d *= std::abs(-4 * x);
            x = 1 - 2 * x * x;
            if (std::abs(x) < delta) { best = std::min(best, d * std::exp(-lambda * n)); break; }
            if (std::abs(x) > 1.0000001) break;
        }
    }
    return best;
}

void chebyshevConstants() {
    const double delta = 0.01, lambda = 0.1;
    const Chebyshev f;
    const auto o = chebyshevOptions(delta, lambda);
    const ClassMResult r = classMLanding(f, o);
    std::cout << "Chebyshev: a1 " << r.a1 << " (" << r.cells << " cells, " << r.sweeps << " sweeps), c1 " << r.c1 << ", B " << r.B << ", exponent "
              << r.exponent << ", (S) margin " << r.sMarginLog << "\n";
    require(r.weightsConverged && r.imageInDomain, "weights converge on the Chebyshev map");
    const double sampled = sampledLanding(delta, lambda, 400000);
    require(r.a1 <= std::min(1.0, sampled) * (1 + 1e-12), "a1 is a lower bound of the sampled landing constant");
    require(r.a1 >= 0.5, "a1 is not vacuous (true value 1)");
    require(r.boundPeriodHolds, "bound period constants exist");
    require(r.aLow > 7.5 && r.aHigh <= 8.0000001, "Psi' = 8 - 16 z over [0, delta^2]");
    require(r.muDeep > 3.9 && r.muDeep <= 4, "mu_deep = 4 (1 - r_deep)");
    // y_0 = 8 x^2 (1 - x^2), y_(k+1) = 4 y_k - 2 y_k^2 (f(-1 + y) = -1 + 4 y - 2 y^2), |f'(-1 + y)| = 4 |1 - y|, (f^2)'(x) = 16 x (1 - 2 x^2)
    double worstC = 1e300, worstT = -1e300;
    for (double rr = o.delta1; rr > 1e-9; rr *= 0.37) {
        double y = 8 * rr * rr * (1 - rr * rr), deriv = std::abs(16 * rr * (1 - 2 * rr * rr));
        int T = 2;
        while (std::abs(y) < o.rStar) { deriv *= 4 * std::abs(1 - y); y = 4 * y - 2 * y * y; ++T; }
        worstC = std::min(worstC, rr * deriv);
        worstT = std::max(worstT, double(T) - r.exponent * std::log(1 / rr));
    }
    std::cout << "  sampled min r |(f^T)'| " << worstC << " (certified c1 " << r.c1 << "), max T - exponent ln(1/r) " << worstT << " (B " << r.B << ")\n";
    require(r.c1 <= worstC, "c1 is a lower bound");
    require(r.c1 >= 0.1 * worstC, "c1 is within a factor 10 of the truth");
    require(worstT <= r.B, "T <= exponent ln(1/r) + B");
    require(r.sHolds, "(S) holds for the Chebyshev map at delta1 = 0.01, lambda = 0.1");
    require(r.sSharpHolds && r.sSharpMarginLog >= r.sMarginLog, "the sharp form is at least as strong");
}

void negativeControls() {
    const Chebyshev f;
    // Above the Lyapunov exponent ln 2 of landing orbits no weight exists: the iteration must collapse, not return a bound.
    {
        ClassMResult r;
        classMLandingConstant(f, chebyshevOptions(0.01, 1.0), r);
        require(!r.weightsConverged && r.a1 == 0, "no weights for lambda > ln 2");
    }
    // lambda_* = 1/4: e^(lambda B) delta1^0 = e^(B/4) > a1 c1, so (S) must not be claimed although the pieces are certified.
    {
        const ClassMResult r = classMLanding(f, chebyshevOptions(0.02, 0.25));
        std::cout << "control lambda 1/4: a1 " << r.a1 << " converged " << r.weightsConverged << " bound period " << r.boundPeriodHolds << " " << r.boundPeriodNote
                  << " c1 " << r.c1 << " B " << r.B << " margin " << r.sMarginLog << "\n";
        require(r.weightsConverged && r.boundPeriodHolds && r.a1 > 0.5, "the pieces hold");
        require(!r.sHolds && r.sMarginLog < 0, "(S) fails at lambda = 1/4");
    }
    // A critical orbit that does not land (delta1 so large that f(x) is in C): refused, not proved.
    {
        const ClassMResult r = classMLanding(f, chebyshevOptions(0.9, 0.1));
        require(!r.sHolds, "no claim at delta1 = 0.9");
    }
}

void realMergeMap() {
    ClassMOptions o;
    o.enabled = true; o.event = "merge"; o.landingSteps = 3;
    o.delta1List = {1e-2, 1e-3}; o.lambdaList = {0.02};
    const auto c = certifiedJets(1, 1, 24, 12, 3, o);
    for (const auto& line : c.log) if (line.rfind("class M", 0) == 0) std::cout << line << '\n';
    require(c.classM.size() == 2, "two (delta1, lambda*) pairs");
    for (const auto& r : c.classM) {
        require(r.computed && r.weightsConverged && r.imageInDomain, "weights converge on the merge map");
        require(r.a1 > 0 && r.a1 <= 1, "a1 in (0, 1]");
        require(r.sampledLanding >= r.a1 * (1 - 1e-9), "the sampled landing constant is not below the certified bound");
        require(r.boundPeriodHolds && r.c1 > 0 && r.B > 3, "bound period constants");
        require(r.exponent > 3 && r.exponent < 5, "exponent 2 / ln mu near 3.7");
    }
    const auto& r0 = c.classM.front();
    require(r0.trappingInterval11, "f(1.1) > -1.1: the interval [-1.1, 1.1] is trapping");
    require(r0.psiPrimeHi < 0, "psi' < 0 on [0, 1]");
}
}  // namespace

int main(int argc, char** argv) {
    try {
        chebyshevConstants();
        negativeControls();
        if (argc < 2 || std::string(argv[1]) != "--synthetic") realMergeMap();
        std::cout << "class M tests passed\n";
        return 0;
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
}
