// Tests of the bivariate ball algebra and of planar renormalization (core/connection/*.hpp;
// docs/architecture/GLOBAL_CONNECTION.md).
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

namespace {
using namespace dynsyslab::core::connection;
void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }
bool near(double a, double b, double tol) { return std::abs(a - b) <= tol; }

void ballAlgebra() {
    const Bidisc D{0.1, -0.2, 0.9, 0.7};
    const int n = 12;
    const BiBall x = BiBall::affine(n, D, 0, Interval(D.cx), Interval(1)), y = BiBall::affine(n, D, 1, Interval(D.cy), Interval(1));
    // f = 1 + 0.3 x - 0.2 x y + 0.1 y^2, g = 2 + 0.25 x + 0.15 y (with a small error ball)
    BiBall f = (BiBall::constant(n, D, Interval(1)) + Interval(0.3) * x) - Interval(0.2) * (x * y) + Interval(0.1) * (y * y);
    f.err = 1e-9;
    const BiBall g = BiBall::constant(n, D, Interval(2)) + Interval(0.25) * x + Interval(0.15) * y;
    const auto fv = [](double a, double b) { return 1 + 0.3 * a - 0.2 * a * b + 0.1 * b * b; };
    const auto gv = [](double a, double b) { return 2 + 0.25 * a + 0.15 * b; };
    const double pts[3][2] = {{0.1, -0.2}, {0.7, 0.3}, {-0.6, -0.8}};
    const BiBall fg = f * g, ig = reciprocal(g);
    for (const auto& p : pts) {
        const Interval a = evaluate(fg, Interval(p[0]), Interval(p[1]));
        require(a.contains(fv(p[0], p[1]) * gv(p[0], p[1])), "product encloses");
        const Interval b = evaluate(ig, Interval(p[0]), Interval(p[1]));
        require(b.contains(1 / gv(p[0], p[1])) && b.hi - b.lo < 1e-10, "reciprocal encloses");
    }
    // f(g - 2 + x0, ...) composition on the same domain: q1 = 0.1 + 0.5 (x - 0.1), q2 = -0.2 + 0.4 (y + 0.2)
    const BiBall q1 = BiBall::affine(n, D, 0, Interval(0.1), Interval(0.5)), q2 = BiBall::affine(n, D, 1, Interval(-0.2), Interval(0.4));
    const BiBall c = compose(f, q1, q2), cx = compose(f, q1, q2, 1, 0);
    for (const auto& p : pts) {
        const double a = 0.1 + 0.5 * (p[0] - 0.1), b = -0.2 + 0.4 * (p[1] + 0.2);
        require(evaluate(c, Interval(p[0]), Interval(p[1])).contains(fv(a, b)), "composition encloses");
        require(evaluate(cx, Interval(p[0]), Interval(p[1])).contains(0.3 - 0.2 * b), "derivative composition encloses");
    }
    // implicit: f(xi, y) = u with u = 1.05 + 0.02 (x - cx), y as is
    const BiBall u = BiBall::affine(n, D, 0, Interval(1.05 + 0.02 * D.cx), Interval(0.02));
    const BiBall yq = BiBall::affine(n, D, 1, Interval(-0.2 + 0.3 * 0.2 * 0), Interval(0.3));
    const BiBall xi0 = solveFirstArgumentFloat(f, u, yq, 0.2);
    const auto sol = solveFirstArgument(f, u, yq, xi0);
    require(sol.r < 1e-8, "implicit solve radius small");
    std::cout << "ball algebra: ok (implicit Y " << sol.Y << ", Z " << sol.Z << ", r " << sol.r << ")\n";
}

BiBall henon(int n, Bidisc D, double a, double b) {   // phi = 1 - a x^2 - b y
    const BiBall x = BiBall::affine(n, D, 0, Interval(D.cx), Interval(1)), y = BiBall::affine(n, D, 1, Interval(D.cy), Interval(1));
    BiBall phi = BiBall::constant(n, D, Interval(1)) - Interval(a) * (x * x) - Interval(b) * y;
    phi.err = 0;
    return phi;
}

void degenerateLimit() {
    // phi = 1 - a x^2 (Jacobian 0): R(phi)(X, Y) = f(f(s X)) / s with s = f(1), t = 0, independent of Y.
    PlanarSettings s;
    s.domain = {0, 0, 2, 2};
    s.degree = 16;
    s.xiStart = 0.8;
    const double a = 1.4;
    const auto r = renormalize(henon(s.degree, s.domain, a, 0), s, true);
    const double sf = 1 - a;
    require(r.n.t.contains(0) && r.n.sigma.contains(sf), "degenerate normalization t = 0, s = f(1)");
    for (double X : {-1.0, 0.3, 1.1}) {
        const double v = 1 - a * std::pow(1 - a * sf * sf * X * X, 2);
        require(evaluate(r.phi, Interval(X), Interval(0.5)).contains(v / sf), "degenerate R = Lanford's operator");
    }
    std::cout << "degenerate limit: ok (err " << r.phi.err << ")\n";
}

void areaPreservingHenon() {
    PlanarSettings s;
    s.domain = {0.25, 0.25, 0.6, 0.6};
    s.degree = 14;
    s.xiStart = 0.49;
    const auto r = renormalize(henon(s.degree, s.domain, 4.1361661, 1), s, true);
    // reference: an independent float computation (FFT on the torus, research prototype)
    require(near(r.n.t.mid(), 0.05956163175932789, 1e-9) && near(r.n.sigma.mid(), -0.2541240525759529, 1e-9),
            "area-preserving Henon normalization " + std::to_string(r.n.t.mid()) + " " + std::to_string(r.n.sigma.mid()));
    require(r.n.t.hi - r.n.t.lo < 1e-10, "t enclosed tightly");
    // the rigorous derivative against a central difference
    const RenormalizationDerivative D(henon(s.degree, s.domain, 4.1361661, 1), r);
    BiBall h(s.degree, s.domain);
    h.coefficient(2, 1) = 1;
    const BiBall dr = D.apply(h);
    const double e = 1e-6;
    BiBall p = henon(s.degree, s.domain, 4.1361661, 1), m = p;
    p.coefficient(2, 1) += e; m.coefficient(2, 1) -= e;
    const BiBall fd = Interval(0.5 / e) * (renormalize(p, s, false).phi - renormalize(m, s, false).phi);
    const double diff = (fd - dr).polyNorm();
    require(diff < 1e-6 * (1 + dr.polyNorm()), "DR matches a central difference: " + std::to_string(diff));
    std::cout << "area-preserving Henon: ok (R err " << r.phi.err << ", DR err " << dr.err << ", fd diff " << diff << ")\n";
}

// D^2 R[v, m] against a central difference of DR(phi +- e m) v, and the tail ball against a monomial above the degree.
void secondDerivativeCheck() {
    PlanarSettings s;
    s.domain = {0.25, 0.25, 0.6, 0.6};
    s.degree = 12;
    s.xiStart = 0.49;
    const BiBall phi = henon(s.degree, s.domain, 4.1361661, 1);
    const auto r = renormalize(phi, s, true);
    const BiBall x = BiBall::affine(s.degree, s.domain, 0, Interval(0.25), Interval(1)), y = BiBall::affine(s.degree, s.domain, 1, Interval(0.25), Interval(1));
    BiBall v = x * y + Interval(0.3) * (x * x) - Interval(0.2) * y;
    v.err = 0;
    const RenormalizationSecondDerivative S(phi, r, v);
    const BiBall first = RenormalizationDerivative(phi, r).apply(v);
    require((S.first() - first).polyNorm() < 1e-9, "second derivative: DR v agrees");
    const double e = 1e-5;
    for (const auto& ij : {std::pair{2, 1}, std::pair{0, 0}, std::pair{1, 3}}) {
        BiBall p = phi, m = phi;
        p.coefficient(ij.first, ij.second) += e;
        m.coefficient(ij.first, ij.second) -= e;
        const auto rp = renormalize(p, s, false), rm = renormalize(m, s, false);
        const BiBall fd = Interval(0.5 / e) * (RenormalizationDerivative(p, rp, false).apply(v) - RenormalizationDerivative(m, rm, false).apply(v));
        const BiBall d2 = S.applyMonomial(ij.first, ij.second);
        const double diff = (fd - d2).polyNorm();
        std::cout << "D^2 R[v, (" << ij.first << ", " << ij.second << ")]: norm " << d2.polyNorm() << ", err " << d2.err << ", fd diff " << diff << "\n";
        require(diff < 1e-5 * (1 + d2.polyNorm()), "D^2 R matches a central difference");
    }
    const BiBall tail = S.applyTail(s.degree);
    std::cout << "tail ball " << tail.norm() << ", bound " << S.bound(s.degree) << ", bilinear bound " << bilinearBound(phi, r) << "\n";
}

void areaPreservingFixedPoint() {
    PlanarSettings s;
    s.domain = {0.25, 0.25, 0.6, 0.6};
    s.degree = 12;
    s.xiStart = 0.49;
    const auto t0 = std::chrono::steady_clock::now();
    const auto r0 = renormalize(henon(s.degree, s.domain, 4.1361661, 1), s, false);
    const auto fp = planarFixedPoint(r0.phi, s, 12, 1e-12);
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "F_c: residual " << fp.residual << " after " << fp.iterations << " steps, sigma " << fp.n.sigma.mid()
              << ", t " << fp.n.t.mid() << " (" << secs << " s)\n";
    require(fp.residual < 1e-9, "Newton converges to the area-preserving fixed point");
    require(near(fp.n.sigma.mid(), -0.2488753, 2e-6), "lambda of EKW");
    const auto ev = planarSpectrum(fp.phi, s, 6, fp.n.t.mid());
    for (const auto& e : ev) std::cout << "  eigenvalue " << e.value.real() << " " << e.value.imag() << "\n";
    require(near(ev[0].value.real(), 8.7210972, 1e-5), "delta_c = 8.7210972");
    require(near(ev[1].value.real(), 2, 1e-6), "the eigenvalue 2 of s o R = 2 s");
}
void certifiedFixedPoint(int degree, double cx, double rho) {
    PlanarSettings s;
    s.domain = {cx, cx, rho, rho};
    s.degree = degree;
    s.xiStart = 0.49;
    const auto r0 = renormalize(henon(s.degree, s.domain, 4.1361661, 1), s, false);
    const auto fp = planarFixedPoint(r0.phi, s, 12, 1e-13);
    std::cout.precision(12);
    std::cout << "F_c degree " << degree << " domain (" << cx << ", " << rho << "): residual " << fp.residual << ", sigma " << fp.n.sigma.mid() << "\n";
    const auto ev = planarSpectrum(fp.phi, s, 8, fp.n.t.mid());
    for (const auto& e : ev) std::cout << "  eigenvalue " << e.value.real() << " " << e.value.imag() << "\n";
    {
        const auto rr = renormalize(fp.phi, s, false);
        const RenormalizationDerivative D(fp.phi, rr);
        std::cout << "  inner-map ratios (xi,y) (u,xi) (x1,u):";
        for (double x : D.ratios()) std::cout << " " << x;
        std::cout << "\n  centres: xi " << rr.xi.coefficient(0, 0) << " x1 " << rr.x1.coefficient(0, 0) << " u " << rr.u.coefficient(0, 0) << "\n";
    }
    const auto c = certifyPlanarFixedPoint(fp.phi, s, 0);
    std::cout << "  certificate: " << (c.proved ? "PROVED" : "not proved") << " Y " << c.Y << " Z " << c.Z << " (finite " << c.ZFinite
              << ", tail " << c.ZTail << ") r " << c.r << " ||A|| " << c.normA << " theta " << c.theta << " sigma [" << c.sigma.lo << ", "
              << c.sigma.hi << "] " << c.seconds << " s " << c.note << "\n";
    require(c.proved, "Newton-Kantorovich certificate of F_c");
    const auto sp = certifyPlanarSpectrum(fp.phi, s, c.r, 1, 0.9);
    std::cout << "  spectrum (power " << sp.power << "): " << (sp.proved ? "PROVED" : "not proved") << " rho " << sp.rho << " eta " << sp.eta << " ||P|| " << sp.normP
              << " ||Q|| " << sp.normQ << " tail " << sp.tailNorm << " worst " << sp.worstColumn << " " << sp.seconds << " s " << sp.note << "\n";
    for (std::size_t k = 0; k < sp.centre.size(); ++k) std::cout << "    unstable disc " << sp.centre[k] << " +- " << sp.radius[k] << "\n";
    require(sp.proved && sp.centre.size() == 2, "exactly two unstable eigenvalues at F_c");
}
// Feigenbaum's g (Lanford 1982 coefficients, g(0) = 1) as a degenerate map phi(x, y) = g(x).
// Certificate CA (conservative branch) at F_c.
void conservativeRun(int degree) {
    AreaPreservingSettings a;
    a.planar.degree = degree;
    a.rhoMinus = 0;
    a.conservative = true;
    a.isolation = degree >= 38;
    const auto r = certifyAreaPreservingFixedPoint(a);
    require(r.fixedPoint.proved, "F_c certificate");
    const auto& c = r.conservative;
    std::cout.precision(10);
    std::cout << "CA1 " << (c.ca1 ? "PROVED" : "not proved") << ": " << c.count.note << "\n";
    for (std::size_t k = 0; k < c.count.centre.size(); ++k) std::cout << "    disc " << c.count.centre[k] << " +- " << c.count.radius[k] << "\n";
    std::cout << "eigenpair of 2: " << (c.eigen2.proved ? "PROVED" : "not proved") << " mu " << c.eigen2.mu << " " << c.eigen2.note << "\n";
    std::cout << "CA3 " << (c.ca3 ? "PROVED" : "not proved") << ", CA2 " << (c.ca2 ? "PROVED" : "not proved") << ": " << c.note << " ("
              << c.seconds << " s)\n";
    std::cout << "CA4: |s_0(F_c)| <= " << c.s0.mag() << "\n";
    require(c.ca1 && c.ca2 && c.ca3 && c.s0.mag() < 1e-8, "certificate CA");
    if (degree >= 38) std::cout << "eigenvector of -0.1166: " << r.mu3.note << "\n";
}

// Multiple shooting from the single-shooting orbit: Newton residuals, the orbit to level N, Chapter Q's box numbers.
}  // namespace

int main(int argc, char** argv) {
    try {
        const std::string only = argc > 1 ? argv[1] : "";
        if (only.empty() || only == "ball") ballAlgebra();
        if (only.empty() || only == "degenerate") degenerateLimit();
        if (only.empty() || only == "henon") areaPreservingHenon();
        if (only.empty() || only == "second") secondDerivativeCheck();
        if (only.empty() || only == "fc") areaPreservingFixedPoint();
        if (only.empty() || only == "fccert") certifiedFixedPoint(argc > 2 ? std::stoi(argv[2]) : 26, argc > 3 ? std::stod(argv[3]) : 0.25,
                                                  argc > 4 ? std::stod(argv[4]) : 0.6);
        if (only == "conservative") conservativeRun(std::stoi(argv[2]));
        connection_explore::run(only, argc, argv);
        std::cout << "connection tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "connection test failed: " << e.what() << "\n";
        return 1;
    }
}
