// Gate of certify/WideFixedPoint.hpp: the fixed point of the period-doubling operator certified on 256-bit midpoints.
//  1. At 34 terms it reproduces the double-double certificate: the two enclosures of the same fixed point overlap in the
//     weighted l1 norm (the distance of the centres is at most the sum of the radii).
//  2. Its radius at 56 terms is at most 1e-32 (the double-double certificate stops at 2.2e-27).
//  3. The text dump reads back to the same coefficients.
// Optional arguments: term counts to certify and print (radius, Y, Z, seconds) instead of the gate.
#include "../src/certify/FixedPointCertificate.hpp"
#include "../src/certify/WideFixedPoint.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <sstream>
#include <stdexcept>

namespace {
using namespace dynsyslab::core::certify;
void require(bool ok, const char* m) { if (!ok) throw std::runtime_error(m); }
double seconds(std::chrono::steady_clock::time_point t0) { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); }

WideFixedPoint run(std::size_t terms) {
    const auto t0 = std::chrono::steady_clock::now();
    const WideFixedPoint g = certifyFixedPointWide(terms);
    std::printf("terms %zu: radius %.3e  Y %.3e  Z %.3e  (%.0f s)\n", terms, g.radius, g.Y, g.Z, seconds(t0));
    std::fflush(stdout);
    return g;
}
}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc > 1) { for (int i = 1; i < argc; ++i) run(std::size_t(std::atoi(argv[i]))); return 0; }
        const WideFixedPoint g34 = run(34);
        const Setup s = defaultSetup(34);
        const FixedPoint dd = certifyFixedPoint(s);
        double dist = 0;
        for (std::size_t k = 0; k < 34; ++k) {
            const WideMid d = g34.phi[k] - (WideMid(dd.phi.a[k].m.hi) + WideMid(dd.phi.a[k].m.lo));
            dist += std::abs(d.convert_to<double>()) * std::pow(s.A.D.rho, double(k));
        }
        std::printf("34 terms: distance of the centres %.3e, radii %.3e + %.3e\n", dist, g34.radius, dd.radius);
        require(dist <= (g34.radius + dd.radius) * (1 + 1e-9), "the wide and double-double enclosures of the fixed point are disjoint");
        require(g34.radius < dd.radius, "the wide radius at 34 terms is not smaller than the double-double one");

        std::ostringstream text;
        writeWideFixedPoint(text, g34);
        std::istringstream in(text.str());
        const WideFixedPoint back = readWideFixedPoint(in);
        require(back.phi.size() == 34, "dump: wrong number of coefficients");
        for (std::size_t k = 0; k < 34; ++k)
            require(std::abs((back.phi[k] - g34.phi[k]).convert_to<double>()) <= 1e-70 * (1 + std::abs(g34.phi[k].convert_to<double>())), "dump: coefficient changed");

        const WideFixedPoint g56 = run(56);
        require(g56.radius <= 1e-32, "the radius at 56 terms exceeds 1e-32");
        std::printf("wide fixed point gate passed\n");
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "FAILED: %s\n", e.what());
        return 1;
    }
}
