// Exploration and diagnostic modes of dynsyslab_connection_tests (run by name; not part of the default test run):
// sdouble, ydiag, l2, epsdiag, spectrum, gamma, shoot, mu3diag, levelscan, common. docs/architecture/GLOBAL_CONNECTION.md.
#include "connection_explore.hpp"

#include <dynsyslab/core/connection/BiBall.hpp>
#include <dynsyslab/core/connection/PlanarCertificate.hpp>
#include <dynsyslab/core/connection/ConnectionShooting.hpp>
#include <dynsyslab/core/connection/PlanarConnection.hpp>
#include <dynsyslab/core/connection/GlobalConnection.hpp>
#include <dynsyslab/core/connection/PlanarFixedPoint.hpp>
#include <dynsyslab/core/connection/PlanarRenormalization.hpp>
#include <dynsyslab/core/connection/PlanarSpectrum.hpp>
#include <dynsyslab/core/connection/RenormalizationSecond.hpp>
#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace connection_explore {
using namespace dynsyslab::core::connection;
namespace {
void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }
BiBall henon(int n, Bidisc D, double a, double b) {   // phi = 1 - a x^2 - b y
    const BiBall x = BiBall::affine(n, D, 0, Interval(D.cx), Interval(1)), y = BiBall::affine(n, D, 1, Interval(D.cy), Interval(1));
    BiBall phi = BiBall::constant(n, D, Interval(1)) - Interval(a) * (x * x) - Interval(b) * y;
    phi.err = 0;
    return phi;
}
BiBall feigenbaum(int n, Bidisc D) {
    static const double c[] = {1, -1.5276329970, 0.1048151948, 0.0267056705, -0.0035274096, 0.0000816009, 0.0000253684, -0.0000026873};
    const BiBall x = BiBall::affine(n, D, 0, Interval(D.cx), Interval(1));
    const BiBall x2 = x * x;
    BiBall phi = BiBall::constant(n, D, Interval(c[7]));
    for (int k = 6; k >= 0; --k) phi = phi * x2 + Interval(c[k]);
    phi.err = 0;
    return phi;
}

// s = -log det at the fixed point (p, p) of F = (phi(x, y), x), and its spread over a grid of the real square.
struct SData { double sFix, sMin, sMax; };
SData sData(const BiBall& phi) {
    double p = 0.3;
    for (int k = 0; k < 50; ++k) {
        const double g = evaluate(phi, Interval(p), Interval(p)).mid() - p;
        const double dg = evaluateDx(phi, Interval(p), Interval(p)).mid() + evaluateDy(phi, Interval(p), Interval(p)).mid() - 1;
        p -= g / dg;
    }
    SData d{-std::log(-evaluateDy(phi, Interval(p), Interval(p)).mid()), 1e300, -1e300};
    const auto& D = phi.domain();
    for (int i = -4; i <= 4; ++i)
        for (int j = -4; j <= 4; ++j) {
            const double v = -std::log(std::abs(evaluateDy(phi, Interval(D.cx + 0.2 * i * D.rx), Interval(D.cy + 0.2 * j * D.ry)).mid()));
            d.sMin = std::min(d.sMin, v); d.sMax = std::max(d.sMax, v);
        }
    return d;
}

// The Jacobian functional under R: for phi = F_c + eps (y - cy) (constant Jacobian 1 - eps) and for the eigenvector of 2.
void sDoubling() {
    PlanarSettings s;
    s.domain = {0.25, 0.25, 0.6, 0.6};
    s.degree = 22;
    s.xiStart = 0.49;
    const auto fp = planarFixedPoint(renormalize(henon(s.degree, s.domain, 4.1361661, 1), s, false).phi, s, 12, 1e-13);
    const auto ev = planarSpectrum(fp.phi, s, 2, fp.n.t.mid());
    std::cout.precision(8);
    const BiBall yv = BiBall::affine(s.degree, s.domain, 1, Interval(0), Interval(1));
    {
        const auto d = sData(fp.phi);
        std::cout << "F_c: s_fix " << d.sFix << ", -log|phi_y| over the square [" << d.sMin << ", " << d.sMax << "]\n";
    }
    for (double eps : {1e-2, 1e-3, 1e-4}) {
        BiBall v2 = ev[1].vector;
        const double scale = -evaluateDy(v2, Interval(0.25), Interval(0.25)).mid();
        for (int pass = 0; pass < 2; ++pass) {
            BiBall phi = pass == 0 ? fp.phi + Interval(eps) * yv : fp.phi + Interval(eps / scale) * v2;
            phi.err = 0;
            std::cout << (pass == 0 ? "constant Jacobian 1 - eps" : "eigenvector of 2") << ", eps " << eps << ":";
            double prev = 0;
            for (int k = 0; k <= 2; ++k) {
                const auto d = sData(phi);
                std::cout << "\n  level " << k << ": s_fix " << d.sFix << " (ratio " << (k ? d.sFix / prev : 0) << "), s over the square ["
                          << d.sMin << ", " << d.sMax << "]";
                prev = d.sFix;
                phi = renormalize(phi, s, false, fp.n.t.mid()).phi;
            }
            std::cout << "\n";
        }
    }
}

// Where the rigorous residual of F_c comes from.
void yDiagnostic(int degree) {
    AreaPreservingSettings a;
    a.planar.degree = degree;
    const auto r = certifyAreaPreservingFixedPoint(a);
    BiBall phi0 = r.phi;
    phi0.err = 0;
    const auto n0 = normalization(phi0, a.planar, true, 0.0593);
    const auto rr = renormalize(phi0, a.planar, true, 0.0593);
    std::cout.precision(4);
    std::cout << "Y " << r.fixedPoint.Y << " r " << r.fixedPoint.r << " | t width " << n0.t.hi - n0.t.lo << " sigma width " << n0.sigma.hi - n0.sigma.lo
              << " | xi err " << rr.xi.err << " (Y " << rr.xiY << " Z " << rr.xiZ << ") x1 err " << rr.x1.err << " G err " << rr.G.err
              << " R err " << rr.phi.err << " ||R - phi|| " << (withDegree(rr.phi, degree) - phi0).norm() << "\n";
}

// The true size of D^2 R at F_c: column changes of the float DR under a perturbation of norm delta, against the ball's eps.
void secondDerivative(int degree) {
    AreaPreservingSettings a;
    a.planar.degree = degree;
    a.rhoMinus = 0;
    const auto r = certifyAreaPreservingFixedPoint(a);
    const auto M0 = derivativeMatrix(r.phi, a.planar, 0.0593);
    const int n = M0.size;
    std::cout.precision(4);
    for (int k = 0; k < 4; ++k) {
        BiBall v(degree, a.planar.domain);
        const int i = k, j = (k * 3) % 5;
        v.coefficient(i, j) = 1 / v.weight(i, j);   // a unit monomial
        if (k == 3) v = Interval(0.5) * v + Interval(0.5) * BiBall::constant(degree, a.planar.domain, Interval(1));
        for (double delta : {1e-4, 1e-6}) {
            BiBall phi = r.phi + Interval(delta) * v;
            phi.err = 0;
            const auto M1 = derivativeMatrix(phi, a.planar, 0.0593);
            double worst = 0;
            for (int c = 0; c < n; ++c) {
                double col = 0;
                for (int rr = 0; rr < n; ++rr) col += std::abs(M1.m[std::size_t(rr) * n + c] - M0.m[std::size_t(rr) * n + c]);
                worst = std::max(worst, col);
            }
            std::cout << "direction " << k << " delta " << delta << ": max column change / delta " << worst / delta << "\n";
        }
    }
}

// Error budget of DR columns over the certified ball.
void epsDiagnostic(int degree, double scale, int normDegree) {
    AreaPreservingSettings a;
    a.planar.degree = degree;
    if (normDegree > 0) a.planar.normDegree = normDegree;
    a.rhoMinus = 0;
    const auto r = certifyAreaPreservingFixedPoint(a);
    BiBall phi0 = r.phi;
    phi0.err = 0;
    const double rad = r.rMin * scale;
    const auto rb = renormalizeBall(phi0, rad, a.planar, 0.0593);
    const RenormalizationDerivative D(widened(phi0, rad), rb);
    std::cout << "radius " << rad << " (r_min " << r.rMin << ", Y " << r.fixedPoint.Y << ", Z " << r.fixedPoint.Z << ")\n";
    for (int k : {0, 1, 5}) std::cout << "column (" << k << ", 0): " << D.errorReport(k, 0) << "\n";
}

// Spectral counts at F_c with other thresholds (S-, isolation of -0.1166).
void spectrumRun(double threshold, double rho, double tau, int degree, int power) {
    AreaPreservingSettings a;
    a.planar.degree = degree;
    a.rho = 0.9;
    const auto r = certifyAreaPreservingFixedPoint(a);
    require(r.fixedPoint.proved, "F_c certificate");
    // the smallest ball the Newton-Kantorovich data allow: Y + Z r <= r
    const double rmin = r.fixedPoint.Y / (1 - r.fixedPoint.Z) * 1.001;
    const auto sp = certifyPlanarSpectrum(r.phi, a.planar, rmin, threshold, rho, tau, power);
    std::cout.precision(10);
    std::cout << "spectrum threshold " << threshold << " rho " << rho << " tau " << tau << " degree " << degree << " power " << power << ": "
              << (sp.proved ? "PROVED" : "not proved") << " R " << sp.globalRadius << " ||P|| " << sp.normP << " " << sp.note << " ("
              << sp.seconds << " s)\n";
    for (std::size_t k = 0; k < sp.centre.size(); ++k) std::cout << "    disc " << sp.centre[k] << " +- " << sp.radius[k] << "\n";
}

// The float connection orbit (exploration; prints every level).
void gammaOrbit(int levels, double eps, int degree) {
    ConnectionSettings cs;
    cs.levels = levels;
    cs.eps = eps;
    cs.planar.degree = degree;
    const auto t0 = std::chrono::steady_clock::now();
    const auto o = floatConnection(cs);
    std::cout.precision(17);
    std::cout << "connection: a " << o.a << " delta_c " << o.deltaC << " delta_F " << o.deltaF << " reached " << o.reached << " survival " << o.survival << " ("
              << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << " s)\n";
    for (std::size_t k = 0; k < o.levels.size(); ++k) {
        const auto& l = o.levels[k];
        std::cout << "  " << k << ": sigma " << l.sigma << " t " << l.t << " p " << l.p << " s_fix " << l.sFix << " |phi_y|max " << l.jacobianMax
                  << " flip " << l.flip << " d(F_c) " << l.distanceFc << " d(F*) " << l.distanceFstar << " ratio " << l.ratioMax << "\n";
    }
}

// schedule "k:c:r,k:c:r,...": from level k on, the bidisc (c, c; r, r) (per-level bidiscs; ConnectionShooting.hpp).
std::vector<Bidisc> parseSchedule(const std::string& text, int levels, const Bidisc& common) {
    std::vector<Bidisc> d(std::size_t(levels) + 1, common);
    std::size_t at = 0;
    while (at < text.size()) {
        const std::size_t end = std::min(text.find(',', at), text.size());
        const std::string item = text.substr(at, end - at);
        const std::size_t a = item.find(':'), b = item.find(':', a + 1);
        const int k = std::stoi(item.substr(0, a));
        const double c = std::stod(item.substr(a + 1, b - a - 1)), r = std::stod(item.substr(b + 1));
        for (int q = k; q <= levels; ++q) d[std::size_t(q)] = Bidisc{c, c, r, r};
        at = end + 1;
    }
    return d;
}

void shootRun(int guessLevels, int levels, int segment, int degree, double aStart, const std::string& schedule = "") {
    ConnectionSettings cs;
    cs.aStart = aStart;
    cs.levels = guessLevels;
    cs.planar.degree = degree;
    const auto t0 = std::chrono::steady_clock::now();
    const auto o = floatConnection(cs);
    std::cout.precision(10);
    std::cout << "single shooting: a " << o.a << " (" << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << " s)\n";
    ShootingSettings ss;
    ss.levels = levels;
    ss.segment = segment;
    ss.log = [](const std::string& line) { std::cerr << line << std::endl; };
    if (!schedule.empty()) ss.domains = parseSchedule(schedule, levels, cs.planar.domain);
    std::cerr << "single shooting done: a " << o.a << std::endl;
    const auto r = shootConnection(o, cs, ss);
    std::cout << "multiple shooting: a " << r.a << " end " << r.endCondition << " (" << r.seconds << " s) residuals";
    for (double x : r.residuals) std::cout << " " << x;
    std::cout << "\n  segment defects";
    for (double x : r.segmentDefect) std::cout << " " << x;
    std::cout << "\n";
    for (std::size_t k = 0; k < r.levels.size(); ++k) {
        const auto& l = r.levels[k];
        std::cout << "  " << k << ": sigma " << l.sigma << " s_fix " << l.sFix << " |phi_y|max " << l.jacobianMax << " flip " << l.flip
                  << " d(F_c) " << l.distanceFc << " d(F*) " << l.distanceFstar << " ratio " << l.ratioMax << "\n";
    }
    std::cout << "  outer bidisc: c_2^0 " << r.c20 << " c_M " << r.cM << "\n";
    for (const auto& d : r.outer)
        std::cout << "  level " << d.level << ": ratio " << d.ratioMax << " sup|f-g| " << d.supDistance << " N(f-g) <= " << d.normNBound
                  << " ||phi_y|| " << d.jacobian << "\n";
}

// Where the eigenpair test of -0.1166 loses: the column-sum error against DR over the ball applied to v0 directly.
void mu3Diagnostic(int degree) {
    AreaPreservingSettings a;
    a.planar.degree = degree;
    const PlanarSettings& s = a.planar;
    const Bidisc& D = s.domain;
    const BiBall x = BiBall::affine(s.degree, D, 0, Interval(D.cx), Interval(1)), y = BiBall::affine(s.degree, D, 1, Interval(D.cy), Interval(1));
    BiBall h = BiBall::constant(s.degree, D, Interval(1)) - Interval(a.henonA) * (x * x) - y;
    h.err = 0;
    const auto fp = planarFixedPoint(renormalize(h, s, false).phi, s, 12, 1e-13);
    const auto c = certifyPlanarFixedPoint(fp.phi, s, 0);
    require(c.proved, "F_c certificate");
    const double rMin = c.Y / (1 - c.Z) * (1 + 1e-6);
    std::cout.precision(5);
    std::cout << "F_c: Y " << c.Y << " Z " << c.Z << " r_min " << rMin << std::endl;
    const auto ev = planarSpectrum(fp.phi, s, 8, fp.n.t.mid());
    std::size_t k = 0;
    for (std::size_t i = 1; i < ev.size(); ++i) if (std::abs(ev[i].value - -0.1166) < std::abs(ev[k].value - -0.1166)) k = i;
    const auto L = enclosePlanarDerivative(fp.phi, s, rMin);
    BiBall phi0 = withDegree(fp.phi, s.degree);
    phi0.err = 0;
    const auto rb = renormalizeBall(phi0, rMin, s, fp.n.t.mid());
    std::cout << "bilinear bound sup ||D^2 R[g, h]|| over the ball: " << bilinearBound(widened(phi0, rMin), rb) << std::endl;
    const VectorImage image = [&](const BiBall& v) { return centredImage(fp.phi, s, rMin, v, fp.n.t.mid()); };
    const auto t0 = std::chrono::steady_clock::now();
    const auto pair2 = certifyPlanarEigenpair(L, s, ev[k].value.real(), ev[k].vector, image);
    std::cout << "(" << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << " s) ";
    std::cout << "eigenpair (centred image): " << (pair2.proved ? "PROVED " : "not proved ") << pair2.note << std::endl;
    if (!pair2.proved) return;
    BiBall v3 = pair2.v;
    v3.err = 0;
    std::cout.precision(10);
    BiBall phiB = widened(phi0, rMin);
    const auto f = fixedPointFunctionals(phiB, pair2.v);
    std::cout << "at the fixed point: l_0(v_3) in [" << f.ell0.lo << ", " << f.ell0.hi << "], dE(v_3) in [" << f.flip.lo << ", " << f.flip.hi << "]\n";
    std::cout << "l_3(v_3 centre): " << projectionCoefficient(L, s, pair2, v3, image).note << std::endl;
    std::cout << "l_3(v_2 float): " << projectionCoefficient(L, s, pair2, ev[1].vector, image).note << std::endl;
}

// Exploration for per-level bidiscs: each level of the float orbit restricted to a smaller bidisc E and renormalized onto E;
// prints the largest inner-map ratio in E and whether 1 / phi_x(xi, y) is invertible there.
void levelScan(double aStart, int degree, int levels) {
    ConnectionSettings cs;
    cs.aStart = aStart;
    cs.levels = levels;
    cs.planar.degree = degree;
    const auto o = floatConnection(cs);
    std::cout.precision(17);
    std::cout << "a " << o.a << "\n";
    std::cout.precision(4);
    const double centres[] = {0.2, 0.3, 0.4, 0.5};
    const double radii[] = {0.6, 0.8, 1.0, 1.2, 1.4, 1.55};
    for (int k = 4; k < int(o.maps.size()); ++k) {
        std::cout << "level " << k << " (d(F*) " << o.levels[std::size_t(k)].distanceFstar << ", |phi_y|max " << o.levels[std::size_t(k)].jacobianMax << "):\n";
        for (double c : centres) {
            std::cout << "  c " << c << ":";
            for (double rho : radii) {
                const Bidisc E{c, c, rho, rho};
                if (std::abs(c - 0.4) + rho > 1.55 + 1e-12) { std::cout << "  -"; continue; }
                PlanarSettings s = cs.planar;
                s.domain = E;
                s.xiStart = o.levels[std::size_t(k)].xiCentre;
                try {
                    BiBall phi = restrictTo(o.maps[std::size_t(k)], E, degree, false);
                    phi.err = 0;
                    const auto r = renormalize(phi, s, false, o.levels[std::size_t(k)].t);
                    const RenormalizationDerivative D(phi, r, false);
                    double m = 0;
                    for (double x : D.ratios()) m = std::max(m, x);
                    std::cout << "  " << m;
                } catch (const std::exception&) { std::cout << "  x"; }
            }
            std::cout << "\n";
        }
    }
}

// Exploration: F_c and F* on a common bidisc, ratios of the inner maps.
void commonDomain(double cx, double cy, double rx, double ry, int degree) {
    PlanarSettings s;
    s.domain = {cx, cy, rx, ry};
    const double rho = rx;
    s.degree = degree;
    std::cout.precision(12);
    for (int k = 0; k < 2; ++k) try {
        s.xiStart = k == 0 ? 0.49 : 0.8;
        const BiBall start = k == 0 ? henon(degree, s.domain, 4.1361661, 1) : feigenbaum(degree, s.domain);
        const auto r0 = renormalize(start, s, false);
        const auto fp = planarFixedPoint(k == 0 ? r0.phi : start, s, 20, 1e-13);
        const auto rr = renormalize(fp.phi, s, false, fp.n.t.mid());
        const RenormalizationDerivative D(fp.phi, rr);
        std::cout << (k == 0 ? "F_c" : "F*") << " (" << cx << ", " << rho << ", " << degree << "): residual " << fp.residual << " sigma "
                  << fp.n.sigma.mid() << " t " << fp.n.t.mid() << " xi(t,t) " << fp.n.xiCentre << " ratios";
        for (double x : D.ratios()) std::cout << " " << x;
        std::cout << "\n";
        const auto ev = planarSpectrum(fp.phi, s, 4, fp.n.t.mid());
        for (const auto& e : ev) std::cout << "   ev " << e.value.real() << " " << e.value.imag() << "\n";
    } catch (const std::exception& e) { std::cout << (k == 0 ? "F_c" : "F*") << " failed: " << e.what() << "\n"; }
}
}  // namespace

int run(const std::string& only, int argc, char** argv) {
    if (only == "sdouble") { sDoubling(); return 1; }
    if (only == "shoot") { shootRun(std::stoi(argv[2]), std::stoi(argv[3]), std::stoi(argv[4]), std::stoi(argv[5]), argc > 6 ? std::stod(argv[6]) : 0.0,
                                    argc > 7 ? argv[7] : ""); return 1; }
    if (only == "epsdiag") { epsDiagnostic(std::stoi(argv[2]), std::stod(argv[3]), argc > 4 ? std::stoi(argv[4]) : 0); return 1; }
    if (only == "l2") { secondDerivative(std::stoi(argv[2])); return 1; }
    if (only == "ydiag") { yDiagnostic(std::stoi(argv[2])); return 1; }
    if (only == "mu3diag") { mu3Diagnostic(std::stoi(argv[2])); return 1; }
    if (only == "levelscan") { levelScan(std::stod(argv[2]), std::stoi(argv[3]), std::stoi(argv[4])); return 1; }
    if (only == "spectrum") { spectrumRun(std::stod(argv[2]), std::stod(argv[3]), std::stod(argv[4]), std::stoi(argv[5]), argc > 6 ? std::stoi(argv[6]) : 1); return 1; }
    if (only == "gamma") { gammaOrbit(std::stoi(argv[2]), std::stod(argv[3]), std::stoi(argv[4])); return 1; }
    if (only == "common") { commonDomain(std::stod(argv[2]), std::stod(argv[3]), std::stod(argv[4]), std::stod(argv[5]), std::stoi(argv[6])); return 1; }
    return 0;
}

}  // namespace connection_explore
