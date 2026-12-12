// Tests of the Feigenbaum fixed point and of renormalization profiles of a period map (core/FeigenbaumFixedPoint.hpp,
// core/ForcedRenormalization.hpp).
#include <dynsyslab/core/FeigenbaumFixedPoint.hpp>
#include <dynsyslab/core/ForcedRenormalization.hpp>
#include <dynsyslab/core/System.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
}  // namespace

int main() {
    try {
        using namespace dynsyslab::core;
        const auto g = feigenbaumFixedPoint(24);
        // alpha = 2.502907875095892822..., delta = 4.669201609102990671... (Briggs 1991, Math. Comp. 57:435).
        require(std::abs(g.alpha - 2.5029078750958928) < 1e-10, "Feigenbaum alpha");
        require(std::abs(g.delta - 4.6692016091029907) < 1e-7, "Feigenbaum delta");
        require(std::abs(evaluateEvenChebyshev(g.coefficients, 0.0) - 1) < 1e-12, "g*(0) = 1");
        require(std::abs(evaluateEvenChebyshev(g.coefficients, g.fixedPoint) - g.fixedPoint) < 1e-13, "fixed point of g*");
        require(g.multiplier < -1, "orientation-reversing unstable fixed point of g*");
        // The only other eigenvalue of modulus >= 1 on even maps is none: delta is the one relevant direction.
        require(std::abs(g.spectrum[1]) < 1, "one expanding eigenvalue on even maps");
        // The leading contracting eigenvalue on even maps is the coordinate change alpha^{-2}; the next, -0.1236, is not.
        require(std::abs(g.spectrum[1] - 1 / (g.alpha * g.alpha)) < 1e-5, "alpha^-2 coordinate-change eigenvalue");
        require(std::abs(g.spectrum[2].real() + 0.12364) < 1e-4, "leading non-trivial contracting eigenvalue");
        // Without symmetry, the coordinate changes add -alpha (moving the critical point) and -1/alpha (quadratic).
        const auto general = renormalizationSpectrumWithoutSymmetry(g, 40);
        bool hasAlpha = false, hasInverse = false;
        for (const auto& l : general) {
            hasAlpha = hasAlpha || std::abs(l - (-g.alpha)) < 1e-5;
            hasInverse = hasInverse || std::abs(l - (-1 / g.alpha)) < 1e-5;
        }
        require(hasAlpha && hasInverse, "coordinate-change eigenvalues -alpha and -1/alpha without symmetry");

        {   // The driven pendulum near the accumulation of its cascade: the period-4 saddle's profile is near g*.
            const double pi = std::acos(-1.0), T = 2 * pi;
            SystemConfiguration c;
            c.identifier = "nonlinear_pendulum";
            c.parameters = {{"length_m", 1.0}, {"mass_kg", 1.0}, {"gravity_m_s2", 2.25}, {"damping_n_m_s", 0.75}};
            const auto system = createSystem(c);
            StroboscopicSettings s;
            s.angles = {0};
            s.stepsPerPeriod = 128;
            // The period-4 orbit at its flip, gamma_3 = 1.0820843843 (flip_cascade), continued to gamma_inf = 1.0828402706.
            std::vector<double> x{-0.11107076312920418, 2.857056735765573};
            const double from = 1.082084384294224, to = 1.0828402706;
            ForcedOrbit orbit;
            for (int k = 1; k <= 10; ++k) {
                const SinusoidalDriver d{2.25 * (from + (to - from) * k / 10.0), 1 / T, 0.0};
                orbit = forcedPeriodicOrbit(*system, d, s, x, 4);
                x = orbit.points[0];
            }
            const SinusoidalDriver drive{2.25 * to, 1 / T, 0.0};
            RenormalizationProfileOptions o;
            o.seeds = 64;
            o.seedOffset = 1e-5;
            const auto r = renormalizationProfile(*system, drive, s, orbit, g, o);
            require(std::abs(r.unstable * r.stable / std::exp(-0.75 * T * 4) - 1) < 1e-8, "Liouville determinant of the saddle");
            require(std::abs(r.unstable - g.multiplier) < 0.05, "unstable multiplier near g*'(x*)");
            require(r.distanceEven < 0.05, "even normal form near g*");
            require(std::abs(r.leftEnd - r.h[0]) < 0.05 || r.leftEnd < 0, "arc ends at the folds");
        }
        std::cout << "renormalization tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "FAILED: " << e.what() << '\n';
        return 1;
    }
}
