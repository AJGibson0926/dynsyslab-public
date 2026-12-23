// Tests of the computer-assisted proof of the universal jets (core/CertifiedJets.hpp). The enclosures must contain the
// published high-precision values (Briggs 1991, Math. Comp. 57:435: delta = 4.669201609102990671853..., alpha =
// -2.502907875095892822283...) and the scaling fields of UniversalJets.cpp. At the merge and full-chaos maps the landing
// fixed point must be repelling and the Schwarzian negative (Hypothesis M; Misiurewicz 1981, Singer 1978).
#include <dynsyslab/core/CertifiedJets.hpp>

#include "../src/certify/Certificates.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>

namespace {
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
bool contains(const dynsyslab::core::Enclosure& e, double x) { return e.lo <= x && x <= e.hi; }

// One mode, B = 1/3 (double-double) with a high-mode bound 1e-20. The double mu that defines A on the high modes cannot
// equal the center muD = 1/3, so Z1 must contain |muD - mu| / |mu| >= 3 |1/3 - fl(1/3)| = 5.55e-17 from the columns k >= L.
void eigenpairHighModeShift() {
    using namespace dynsyslab::core::certify;
    const Setup s = defaultSetup(1);
    Operator B;
    Ball col(1);
    col.a[0] = Interval(1) / Interval(3);
    B.column.push_back(col);
    B.tail = 1e-20;
    B.mid = {{1.0 / 3.0}};
    const Eigenpair e = certifyEigenpair(s, B, 0.33);
    require(e.mu.lower() <= 1.0 / 3.0 && 1.0 / 3.0 <= e.mu.upper() && e.radius < 1e-15, "synthetic eigenpair enclosed");
    require(e.Z1 >= 5.5e-17, "Z1 contains the high-mode shift |muD - mu| / |mu|");
}

// binomialSup(k, x) must bound sup_{n >= k} C(n,k) x^(n-k) for every x < 1, also near the edge of the disk where the peak is
// at n ~ k / (1 - x) and a search with a fixed number of terms stops before it. Reference: C(n,k) x^(n-k) with std::pow at
// every n around the peak.
void binomialSupremum() {
    using dynsyslab::core::certify::binomialSup;
    for (const int k : {0, 1, 2, 3, 7, 20})
        for (const double x : {0.0, 0.3, 0.55, 0.83, 0.99, 0.999, 0.99999, 0.999999, 0.9999999}) {
            const double peak = std::floor(double(k) / (1 - x));
            double ref = 0;
            for (double n = std::max(double(k), peak - 50); n <= peak + 50; ++n) {
                double c = 1;
                for (int i = 1; i <= k; ++i) c = c * (n - k + i) / i;
                ref = std::max(ref, c * std::pow(x, n - k));
            }
            const double b = binomialSup(k, x);
            // 1e-13: rounding of the reference; 1e-6: x^(n-k) by repeated squaring loses ~n ulps near the edge.
            if (!(b >= ref * (1 - 1e-13) && b <= ref * (1 + 1e-6))) {
                std::cerr << "k " << k << " x " << x << ": bound " << b << ", supremum " << ref << '\n';
                require(false, "binomialSup is the supremum");
            }
        }
}
}

int main(int argc, char** argv) {
    try {
        using namespace dynsyslab::core;
        binomialSupremum();
        std::cout << "binomialSup bounds the supremum up to the edge of the disk\n";
        eigenpairHighModeShift();
        std::cout << "synthetic eigenpair: Z1 includes the high-mode shift\n";
        const int stage = argc > 1 ? std::atoi(argv[1]) : 3;
        const int termsU = argc > 2 ? std::atoi(argv[2]) : 12;
        const int modes = argc > 3 ? std::atoi(argv[3]) : 1, order = argc > 4 ? std::atoi(argv[4]) : 1;
        const int termsW = argc > 5 ? std::atoi(argv[5]) : 24;
        const auto c = certifiedJets(modes, order, termsW, termsU, stage);
        for (const auto& line : c.log) std::cout << line << '\n';
        require(contains(c.delta, 4.669201609102990), "delta enclosed");
        require(c.delta.hi - c.delta.lo < 1e-9, "delta to 9 digits");
        require(contains(c.alpha, -2.502907875095893), "alpha enclosed");
        require(contains(c.eigenvalues[0], -0.123652712552687) || c.eigenvalues[0].hi - c.eigenvalues[0].lo < 1e-6, "lambda_1");
        require(c.fixedPointZ < 1, "contraction");
        if (stage >= 3) {
            require(!c.events.empty(), "events");
            // The certified ratios u_E / u_flip must contain the double-double values of UniversalJets (KOOPMAN_UNIVERSALITY 2d).
            require(c.events.size() == 5 && contains(c.events[1].invariant[0], 0.59189418791) && contains(c.events[2].invariant[0], -0.18781429018)
                        && contains(c.events[3].invariant[0], -0.47507200951), "event positions");
            for (const auto& e : c.events) {
                require(e.slope.lo > 0 || e.slope.hi < 0, "transversal");
                std::cout << e.name;
                std::cout << " u " << e.position.text;
                for (const auto& x : e.invariant) std::cout << " | " << x.text;
                std::cout << "\n";
            }
            // Hypothesis M (HR lower bound): at the merge the critical orbit lands on a repelling fixed point, S f < 0.
            require(c.misiurewicz.size() == 2, "Misiurewicz checks for merge and full chaos");
            for (const auto& m : c.misiurewicz) {
                require(m.multiplier.hi < -1 || m.multiplier.lo > 1, "landing fixed point repelling");
                require(m.schwarzianNumerator < 0 && m.psiPrimeMax < 0, "negative Schwarzian, one critical point");
                require(m.scaleF.lo > -1 && m.scaleF.hi < 0, "s = F(1) in (-1, 0)");
                require(m.innerMin.lo > 0, "F(s) > 0: one critical point");
                std::cout << m.name << " multiplier " << m.multiplier.text << " landing " << m.landing.text << "\n";
            }
            // The period-3 window opens by a nondegenerate fold: (f^3)'' != 0 on a box holding its saddle-node (H1D).
            require(c.windowFoldHolds && c.windowFold.size() == 6, "window fold certified");
            require(c.windowFold[2].lo > 0 || c.windowFold[2].hi < 0, "(f^3)'' excludes 0");
        }
        std::cout << "certified jets tests passed\n";
        return 0;
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
}
