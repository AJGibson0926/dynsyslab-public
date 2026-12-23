// Tests of the criticality ladder (core/criticality/CriticalityLadder.hpp). The certified enclosures must contain the
// published constants: z = 2 (Briggs 1991, Math. Comp. 57:435: delta = 4.669201609102990..., alpha = -2.502907875095892...),
// z = 4 (Briggs 1991; Hu & Mao 1982, Phys. Rev. A 25:3259: delta = 7.284686217..., alpha = -1.690302971...).
// Modes (argv[1]): none = the test suite; "fixed Z [terms c rho countRadius]", "connect SRC TGT t levels",
// "graph SRC levels [count]", "spectrum Z [chebyshev]", "knead", "quartic eps levels", "planar eps b levels" print results.
#include <dynsyslab/core/criticality/CriticalityLadder.hpp>

#include "../src/criticality/LadderInternal.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
namespace cr = dynsyslab::core::criticality;
void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }
bool contains(const dynsyslab::core::Enclosure& e, double x) { return e.lo <= x && x <= e.hi; }

void printFixed(const cr::CriticalFixedPoint& g) {
    std::printf("z = %d  terms %zu  c %.3f rho %.3f  radius %.3e  Y %.3e  Z %.4f  (%.1f s)\n", g.z, g.settings.terms, g.settings.c,
                g.settings.rho, g.radius, g.Y, g.Z, g.seconds);
    std::printf("  alpha %s\n  delta %s\n  Phi'(0) %s\n", g.alpha.text.c_str(), g.delta.text.c_str(), g.leading.text.c_str());
    std::printf("  g'(1) %s\n  alpha^(z-1) %s\n", g.derivativeAtOne.text.c_str(), g.alphaPower.text.c_str());
    for (std::size_t i = 0; i < g.lowOrder.size(); ++i)
        std::printf("  k = %zu: alpha^(z-k) %s  alpha^(-k) %s\n", 2 * i + 2, g.lowOrder[i].text.c_str(), g.coordinate[i].text.c_str());
    std::printf("  count on F_z outside %.3f: %s, %zu discs, stable block %.4f, eta %.2e\n", g.count.rho, g.count.proved ? "PROVED" : "not proved",
                g.count.discs.size(), g.count.stableNorm, g.count.eta);
    for (const auto& d : g.count.discs) std::printf("    %.12f +- %.2e\n", d.centre, d.radius);
    for (const auto& sc : g.sides)
        std::printf("  side of g %+.0e eta - [0, %.0e] x^2: %+d at symbol %zu (width %.2e) %s\n", sc.a, sc.t1, sc.side, sc.symbols, sc.width, sc.note.c_str());
    std::printf("  %s\n", g.count.note.c_str());
}

bool overlap(const dynsyslab::core::Enclosure& a, const dynsyslab::core::Enclosure& b) { return a.lo <= b.hi && b.lo <= a.hi; }

// The default suite: the g_2 certificate (about a minute), the float even spectrum of g_4 against Theorem LC2, and the
// crossover cascades. The g_4 and g_6 certificates (15 and more minutes) run as "fixed 4" and "fixed 6".
void fixedPoints() {
    const auto g2 = cr::certifyCriticalFixedPoint(2, cr::defaultSettings(2));
    require(contains(g2.delta, 4.669201609102990) && contains(g2.alpha, -2.502907875095892), "g_2: Briggs's constants enclosed");
    require(g2.count.proved && g2.count.discs.size() == 1, "g_2: exactly one eigenvalue outside 0.5");
    require(overlap(g2.derivativeAtOne, g2.alphaPower), "g_2: g'(1) = alpha (Theorem LC1)");
}

bool near(const std::vector<cr::FloatEigen>& sp, double x, double tol) {
    for (const auto& e : sp) if (std::abs(e.re - x) < tol && std::abs(e.im) < tol) return true;
    return false;
}

void spectrumLC2() {
    // spec DR(g_4) on even maps = {delta_4, ...} on F_4 plus alpha^(4-2-4i) (block r = 2): alpha^2, alpha^-2, alpha^-6, ...
    const double a = -1.6903029714052;
    const auto sp = cr::evenSpectrum(4, 8, cr::LadderSettings{});
    require(near(sp, 7.2846862170733, 1e-8), "g_4: delta_4 in the even spectrum");
    require(near(sp, a * a, 1e-8) && near(sp, 1 / (a * a), 1e-8), "g_4: alpha^2 and alpha^-2 in the even spectrum (Theorem LC2)");
}

void quartic() {
    const auto c0 = cr::quarticCascade(0.0, 9);
    require(std::abs(c0.ratio.back() - 7.2847) < 0.01, "pure quartic: gap ratio near delta_4");
    const auto c1 = cr::quarticCascade(1.0, 9);
    require(std::abs(c1.ratio.back() - 4.6692) < 0.01, "eps = 1: gap ratio near delta_2");
    // Planar: the deviation from b = 0 alternates in sign (alpha_4^3 < 0) and grows by about |alpha_4|^3 per level.
    const auto p0 = cr::planarQuarticCascade(0, 0, 6), p1 = cr::planarQuarticCascade(0, 1e-7, 6);
    const double d4 = p1.ratio[3] - p0.ratio[3], d5 = p1.ratio[4] - p0.ratio[4];
    require(d4 * d5 < 0 && std::abs(d5 / d4) > 4 && std::abs(d5 / d4) < 6, "planar: deviation ratio near alpha_4^3");
}
}  // namespace

int main(int argc, char** argv) {
    try {
        const std::string mode = argc > 1 ? argv[1] : "";
        if (mode == "fixed") {
            const int z = argc > 2 ? std::atoi(argv[2]) : 4;
            cr::LadderSettings s = cr::defaultSettings(z);
            if (argc > 3) s.terms = std::size_t(std::atoi(argv[3]));
            if (argc > 4) s.c = std::atof(argv[4]);
            if (argc > 5) s.rho = std::atof(argv[5]);
            if (argc > 6) s.countRadius = std::atof(argv[6]);
            printFixed(cr::certifyCriticalFixedPoint(z, s));
            return 0;
        }
        if (mode == "knead") {   // psi = 1 - mu t: the kneading side before and after one renormalization
            namespace d = dynsyslab::core::criticality::detail;
            for (const double mu : {1.0, 1.3, 1.40, 1.4011, 1.4012, 1.45, 1.6}) {
                d::Cheb c(24, d::DD(0)); c[0] = d::DD(1 - mu / 2); c[1] = d::DD(-mu / 2);
                const auto r = d::chebRenormalize(c);
                std::printf("mu %.4f side %d  after R %d  s %.4f  R s %.4f\n", mu, d::kneadingSide(c, 4096), d::kneadingSide(r, 4096),
                            d::chebValue(c, 1.0), d::chebValue(r, 1.0));
            }
            return 0;
        }
        if (mode == "spectrum") {
            const int z = std::atoi(argv[2]);
            cr::LadderSettings s;
            if (argc > 3) s.chebyshev = std::atoi(argv[3]);
            for (const auto& e : cr::evenSpectrum(z, 14, s)) std::printf("%+.12f %+.3e\n", e.re, e.im);
            return 0;
        }
        if (mode == "connect") {
            cr::LadderSettings s;
            const auto r = cr::shootConnection(std::atoi(argv[2]), std::atoi(argv[3]), std::atof(argv[4]), std::atoi(argv[5]), s);
            std::printf("connection %d -> %d: lambda %.10f theta %.6f delta_src %.8f delta_tgt %.8f t %.3e a %.15e\n", r.source, r.target,
                        r.lambda, r.theta, r.deltaSource, r.deltaTarget, r.start, r.shift);
            std::printf("level a2 a4 alpha multiplier d_src d_tgt correction ratio\n");
            for (const auto& st : r.steps)
                std::printf("%2d %+.6e %+.6e %+.8f %+.8f %.3e %.3e %.6f %.6f\n", st.level, st.a2, st.a4, st.alpha, st.multiplier,
                            st.distanceSource, st.distanceTarget, st.correction, st.ratio);
            std::printf("%s\n", r.note.c_str());
            return 0;
        }
        if (mode == "graph") {
            cr::LadderSettings s;
            std::vector<double> ys;
            const int count = argc > 4 ? std::atoi(argv[4]) : 24;   // y from 1e-2 down to 1e-4
            for (int i = 0; i <= count; ++i) ys.push_back(std::pow(10.0, -2 - 2.0 * i / count));
            const auto gr = cr::crossoverGraph(std::atoi(argv[2]), ys, std::atoi(argv[3]), s);
            std::printf("theta %.8f lambda %.8f\n", gr.theta, gr.lambda);
            for (std::size_t i = 0; i < gr.y.size(); ++i) std::printf("%.6e %+.12e %+.10f\n", gr.y[i], gr.G[i], gr.profile[i]);
            std::printf("fit P0 P1 Q1 c2 c3:");
            for (double f : gr.fit) std::printf(" %+.6e", f);
            std::printf("  residual %.2e\n", gr.fitResidual);
            return 0;
        }
        if (mode == "quartic" || mode == "planar") {
            const double eps = std::atof(argv[2]);
            const auto c = mode == "quartic" ? cr::quarticCascade(eps, std::atoi(argv[3]))
                                             : cr::planarQuarticCascade(eps, std::atof(argv[3]), std::atoi(argv[4]));
            for (std::size_t n = 0; n < c.mu.size(); ++n)
                std::printf("%2zu %.16f %s\n", n, c.mu[n], n >= 1 && n - 1 < c.ratio.size() ? std::to_string(c.ratio[n - 1]).c_str() : "");
            std::printf("mu_inf %.16f\n", c.muInfinity);
            return 0;
        }
        fixedPoints();
        spectrumLC2();
        quartic();
        std::cout << "criticality ladder tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "FAILED: " << e.what() << '\n';
        return 1;
    }
}
