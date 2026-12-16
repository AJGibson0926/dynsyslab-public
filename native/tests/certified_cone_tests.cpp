// Tests and gate of hypothesis H1 (CertifiedCone.cpp, PLANAR_QUANTITATIVE.md section Q.6): the pair algebra, the
// non-symmetric renormalization R f = f(f(s x)) / s against its fixed point g (Lanford 1982, Bull. Amer. Math. Soc. 6:427),
// its derivative against a difference quotient, the spectrum of the truncated DR(g) (delta, then 1/alpha), and the cone
// certificate itself.
//   dynsyslab_certified_cone_tests [L r1 r1 ...]   prints the certificate for each r1 (the gate behind Chapter Q).
#include "../src/certify/Certificates.hpp"
#include "../src/certify/PairSeries.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
using namespace dynsyslab::core::certify;
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }

// x * x = z in the pair algebra, and the pair norm is submultiplicative on an example.
void pairAlgebra() {
    const Setup s = defaultSetup(12);
    const PairDisk P(s.A.D, s.k.c);
    const Pair xx = P.mul(P.x(), P.x());
    require(std::abs(xx.e.a[0].mid() - s.k.c) < 1e-15 && std::abs(xx.e.a[1].mid() - 1) < 1e-15 && P.D.norm(xx.o) < 1e-200, "x^2 = z");
    require(P.R * P.R >= s.k.c + s.A.D.rho, "R^2 >= c + rho");
    Pair a(s.A.D.constant(Interval(0.3)), s.A.D.variable()), b(s.A.D.variable(), s.A.D.constant(Interval(-0.2)));
    require(P.norm(P.mul(a, b)) <= P.norm(a) * P.norm(b) * (1 + 1e-12), "pair norm submultiplicative");
}

double maxMid(const Ball& b) { double m = 0; for (const auto& x : b.a) m = std::max(m, std::abs(x.mid())); return m; }

void fixedPointAndDerivative(const Setup& s, const Ball& g) {
    const MapPair fg{g, Ball(s.L)};
    const MapPair Rg = renormalizePair(s, fg);
    double d = 0;
    for (std::size_t i = 0; i < s.L; ++i) d = std::max(d, std::abs(Rg.phi.a[i].mid() - g.a[i].mid()));
    require(d < 1e-12 && maxMid(Rg.beta) < 1e-25, "R g = g on pairs");
    // Direction with both parts; difference quotient of R in double-double midpoints.
    std::vector<double> hp(s.L, 0.0), hb(s.L, 0.0);
    for (std::size_t i = 0; i < s.L; ++i) { hp[i] = 0.3 / double(i + 1) / std::pow(1.5, double(i)); hb[i] = (i % 2 ? -0.2 : 0.25) / std::pow(1.5, double(i)); }
    const MapPair dR = renormalizePairDerivative(s, fg, hp, hb);
    const double t = 1e-7;
    MapPair plus = fg, minus = fg;
    plus.beta = Ball(s.L); minus.beta = Ball(s.L);
    for (std::size_t i = 0; i < s.L; ++i) {
        plus.phi.a[i] += Interval(t * hp[i]); minus.phi.a[i] -= Interval(t * hp[i]);
        plus.beta.a[i] = Interval(t * hb[i]); minus.beta.a[i] = Interval(-t * hb[i]);
    }
    const MapPair Rp = renormalizePair(s, plus), Rm = renormalizePair(s, minus);
    double err = 0, size = 0;
    for (std::size_t i = 0; i < s.L; ++i) {
        const double fdP = (Rp.phi.a[i].mid() - Rm.phi.a[i].mid()) / (2 * t), fdB = (Rp.beta.a[i].mid() - Rm.beta.a[i].mid()) / (2 * t);
        err = std::max({err, std::abs(fdP - dR.phi.a[i].mid()), std::abs(fdB - dR.beta.a[i].mid())});
        size = std::max({size, std::abs(fdP), std::abs(fdB)});
    }
    std::cout << "derivative vs difference quotient: " << err << " (scale " << size << ")\n";
    require(err < 1e-8 * std::max(1.0, size), "DR(g) h matches the difference quotient");
}

void print(const ConeCertificate& c) {
    std::printf("L %zu r1 %.6g: mu %.9g beta %.4g gamma %.4g theta %.6g Omega %.6g P %g | c1 %.17g cM %.9g eps %.3g tail %.3g "
                "||DR||_N0 %.4g spread %.4g rY %.6g kappa %.6g %.6g\n",
                c.L, c.r1, c.mu, c.beta, c.gamma, c.theta, c.Omega, c.P, c.c1, c.cM, c.epsilonT, c.tail, c.operatorBound, c.spread,
                c.rY, c.kappaPhi, c.kappaBeta);
}
}  // namespace

int main(int argc, char** argv) {
    try {
        pairAlgebra();
        std::cout << "pair algebra: x^2 = z, submultiplicative norm\n";
        const std::size_t L = argc > 1 ? std::size_t(std::atoi(argv[1])) : 20;
        const Setup s = defaultSetup(L);
        const FixedPoint g = certifyFixedPoint(s);
        std::printf("fixed point: L %zu, radius %.3g\n", L, g.radius);
        fixedPointAndDerivative(s, g.phi);
        if (argc > 2) {
            for (int i = 2; i < argc; ++i) print(certifyCone(s, g.phi, std::atof(argv[i])));
            return 0;
        }
        const ConeCertificate c0 = certifyCone(s, g.phi, 0);
        print(c0);
        std::printf("leading eigenvalues %.12g %.12g %.12g\n", c0.eigenvalues[0], c0.eigenvalues[1], c0.eigenvalues[2]);
        require(std::abs(c0.eigenvalues[0] - 4.669201609102990) < 1e-9, "delta");
        require(std::abs(c0.eigenvalues[1] + 0.3995352805231) < 1e-9, "1/alpha (odd block)");
        require(c0.mu > 4.6 && c0.theta < 0.45 && c0.Omega > 0.5, "cone at g");
        const ConeCertificate c1 = certifyCone(s, g.phi, 1e-6);
        print(c1);
        require(c1.Omega > 0.4 && c1.c1 < 1.001, "cone on a ball of radius 1e-6");
        std::cout << "certified cone tests passed\n";
        return 0;
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
}
