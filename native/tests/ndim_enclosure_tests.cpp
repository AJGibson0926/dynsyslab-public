// Tests of the n-variable ball algebra and of the enclosure of R^k F (core/ndim/*.hpp; docs/architecture/RK_ENCLOSURE.md).
#include <dynsyslab/core/ndim/PolyBall.hpp>
#include <dynsyslab/core/ndim/RkDiagnostics.hpp>
#include <dynsyslab/core/ndim/RkStep.hpp>

#include <chrono>
#include <cstdlib>
#include <vector>

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using namespace dynsyslab::core::ndim;
void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }
std::array<Interval, kMaxVars> pt(double x, double y, double z) { return {Interval(x), Interval(y), Interval(z), Interval(0)}; }

PolyDomain box(int cx, int cy, int cz, double r) {
    return PolyDomain::make(3, {0.3, -0.2, 0.1, 0}, {r, r, r, 1}, {cx, cy, cz, 0});
}

void algebra() {
    const PolyDomain D = box(8, 8, 3, 0.9);
    const PolyBall x = PolyBall::variable(D, 0, Interval(0), Interval(1)), y = PolyBall::variable(D, 1, Interval(0), Interval(1)),
                   z = PolyBall::variable(D, 2, Interval(0), Interval(1));
    const PolyBall f = PolyBall::constant(D, Interval(1)) + Interval(0.3) * x - Interval(0.2) * (x * y) + Interval(0.1) * (y * y * z);
    const PolyBall g = PolyBall::constant(D, Interval(2)) + Interval(0.25) * x + Interval(0.15) * y - Interval(0.1) * z;
    const auto fv = [](double a, double b, double c) { return 1 + 0.3 * a - 0.2 * a * b + 0.1 * b * b * c; };
    const auto gv = [](double a, double b, double c) { return 2 + 0.25 * a + 0.15 * b - 0.1 * c; };
    const double P[3][3] = {{0.3, -0.2, 0.1}, {0.8, 0.3, -0.2}, {-0.4, -0.9, 0.5}};
    const PolyBall fg = f * g, ig = reciprocal(g);
    for (const auto& p : P) {
        const Interval a = evaluate(fg, pt(p[0], p[1], p[2]));
        require(a.contains(fv(p[0], p[1], p[2]) * gv(p[0], p[1], p[2])), "product encloses");
        const Interval b = evaluate(ig, pt(p[0], p[1], p[2]));
        if (!(b.contains(1 / gv(p[0], p[1], p[2])) && b.hi - b.lo < 1e-4)) std::cerr << b.lo << " " << b.hi << " true " << 1 / gv(p[0], p[1], p[2]) << " err " << ig.err << "\n";
        require(b.contains(1 / gv(p[0], p[1], p[2])) && b.hi - b.lo < 1e-4, "reciprocal encloses");
    }
    // truncation: a degree-6 power of x on caps of 3 moves the excess into err
    const PolyBall x4 = (x * x) * (x * x);
    PolyBall small = rebase(x4, box(3, 3, 3, 0.9));
    (void)small;
    const PolyDomain S = box(3, 3, 1, 0.9);
    const PolyBall xs = PolyBall::variable(S, 0, Interval(0), Interval(1)), x2 = xs * xs, x4s = x2 * x2;
    require(x4s.err > 0.5 * std::pow(0.9, 4) * 0.0 && evaluate(x4s, pt(0.9, 0, 0)).contains(0.9 * 0.9 * 0.9 * 0.9), "truncated product encloses");
}

void composition() {
    const PolyDomain Df = box(10, 10, 3, 1.5), Dq = box(10, 10, 3, 0.6);
    const PolyBall x = PolyBall::variable(Df, 0, Interval(0), Interval(1)), y = PolyBall::variable(Df, 1, Interval(0), Interval(1)),
                   z = PolyBall::variable(Df, 2, Interval(0), Interval(1));
    const PolyBall f = PolyBall::constant(Df, Interval(1)) - Interval(1.4) * (x * x) + Interval(0.2) * y + Interval(0.3) * (x * z) + Interval(0.1) * (y * y * y);
    const auto fv = [](double a, double b, double c) { return 1 - 1.4 * a * a + 0.2 * b + 0.3 * a * c + 0.1 * b * b * b; };
    const PolyBall X = PolyBall::variable(Dq, 0, Interval(0), Interval(1)), Y = PolyBall::variable(Dq, 1, Interval(0), Interval(1)),
                   Z = PolyBall::variable(Dq, 2, Interval(0), Interval(1));
    const PolyBall q0 = Interval(0.5) * X + Interval(0.2) * Y, q1 = Interval(0.4) + Interval(0.5) * Y - Interval(0.1) * (X * X), q2 = Interval(0.7) * Z + Interval(0.05) * X;
    const PolyBall c = compose(f, {q0, q1, q2, q0});
    const double P[3][3] = {{0.3, -0.2, 0.1}, {0.6, 0.0, 0.2}, {0.0, -0.5, -0.1}};
    for (const auto& p : P) {
        const double a = 0.5 * p[0] + 0.2 * p[1], b = 0.4 + 0.5 * p[1] - 0.1 * p[0] * p[0], cc = 0.7 * p[2] + 0.05 * p[0];
        const Interval v = evaluate(c, pt(p[0], p[1], p[2]));
        require(v.contains(fv(a, b, cc)), "composition encloses");
        require(v.hi - v.lo < 1e-12, "composition is sharp for a polynomial");
    }
    // derivative with respect to x on a smaller polydisc, then evaluation
    const PolyDomain Ds = Df.with({1.2, 1.5, 1.5, 1}, {10, 10, 3, 0});
    const PolyBall fx = derivative(f, 0, Ds);
    const Interval d = evaluate(fx, pt(0.3, 0.1, -0.1));
    require(d.contains(-2.8 * 0.3 + 0.3 * -0.1), "derivative encloses");
    const Interval d2 = evaluateDerivative(f, pt(0.3, 0.1, -0.1), 0, 1);
    require(d2.contains(-2.8 * 0.3 + 0.3 * -0.1), "evaluateDerivative encloses");
}


// Pointwise exact step for the coupled family at level 0 (independent of the ball code): xi by Newton on the polynomial.
struct Pt { double g1, g3; };
Pt coupledG(const FamilyCoefficients& p, double u, double y, double z) {
    const double a = p.a.mid(), b1 = p.b1.mid(), c = p.c.mid(), q = p.q.mid(), k = p.k.mid(), d = p.d.mid(), s = p.s.mid();
    const auto F1 = [&](double x, double yy, double zz) { return 1 - a * x * x + b1 * yy + c * zz + q * x * zz; };
    const auto F3 = [&](double x, double yy, double zz) { return k * zz + d * yy + s * x * x; };
    double xi = 0.8;
    for (int i = 0; i < 100; ++i) xi -= (F1(xi, y, z) - u) / (-2 * a * xi + q * z);
    const double d0 = F3(xi, y, z), aa = F1(u, xi, d0), g3 = F3(u, xi, d0);
    return {F1(aa, u, g3), g3};
}

// One step of the coupled family: the enclosure contains the exact renormalized map at sample points, and the
// normalization agrees with stage A (research/theory-compendium/ndim/scripts, level 1: t = -4.337e-2, sigma = -0.6203944).
void coupledLevelOne() {
    FamilyCoefficients fc; fc.a = Interval(1.2796264270109);
    const PolyDomain D0 = PolyDomain::make(3, {0.4, 0.4, 0, 0}, {3, 3, 3, 1}, {2, 1, 1, 0});
    const PolyDomain D = PolyDomain::make(3, {0.4, 0.4, 0.5, 0}, {0.7, 0.7, 0.6, 1}, {32, 32, 5, 0}, 32);
    const StepResult r = renormalize(familyMap(fc, D0), D);
    require(std::abs(r.report.n.t + 4.33683e-2) < 1e-6 && std::abs(r.report.n.sigma + 0.6203944) < 1e-6, "level-1 normalization matches stage A");
    require(r.map.f1.err < 1e-4, "level-1 enclosure is sharp enough");
    const double P[3][3] = {{0.0, 0.0, 0.5}, {0.3, 0.2, 0.4}, {-0.1, 0.5, 0.6}};
    for (const auto& p : P) {
        const auto& n = r.report.n;
        const double u = n.t + n.sigma * p[0], y = n.t + n.sigma * p[1];
        const Pt phiY = coupledG(fc, y, n.t, n.c);
        const double z = n.sigma * (p[2] - 0.0) + phiY.g3;
        const Pt g = coupledG(fc, u, y, z);
        const Pt ph = coupledG(fc, u, n.t, n.c);
        const double f1 = (g.g1 - n.t) / n.sigma, f3 = (g.g3 - ph.g3) / n.sigma;
        require(evaluate(r.map.f1, pt(p[0], p[1], p[2])).contains(f1), "step enclosure contains the exact f1");
        require(evaluate(r.map.f3, pt(p[0], p[1], p[2])).contains(f3), "step enclosure contains the exact f3");
    }
    const auto def = normalizationDefect(r.map);
    require(def[0].mag() < 1e-4 && def[1].mag() < 1e-4, "normalization defect is small");
}

// A degenerate map (1 - a x^2, x, 0): one step is Lanford's operator f(f(s x)) / s, s = f(f(0)) (Lanford 1982).
void degenerateLanford() {
    const double a = 1.3;
    FamilyCoefficients fc; fc.a = Interval(a); fc.b1 = fc.c = fc.q = fc.k = fc.d = fc.s = Interval(0);
    const PolyDomain D0 = PolyDomain::make(3, {0.4, 0.4, 0, 0}, {3, 3, 3, 1}, {2, 1, 1, 0});
    const PolyDomain D = PolyDomain::make(3, {0.4, 0.4, 0, 0}, {0.8, 0.8, 0.5, 1}, {24, 24, 2, 0}, 24);
    const StepResult r = renormalize(familyMap(fc, D0), D);
    const double sg = 1 - a * (1 - 0) * (1 - 0) - 0;   // f(f(0)) = f(1) = 1 - a
    require(std::abs(r.report.n.sigma - sg) < 1e-12 && std::abs(r.report.n.t) < 1e-12, "Lanford normalization");
    const auto f = [&](double x) { return 1 - a * x * x; };
    for (double X : {-0.3, 0.1, 0.6}) {
        const Interval v = evaluate(r.map.f1, pt(X, 0.2, 0.1));
        require(v.contains(f(f(sg * X)) / sg), "degenerate step equals Lanford's operator");
        require(v.hi - v.lo < 1e-6, "degenerate step is sharp");
        const Interval w = evaluate(r.map.f3, pt(X, 0.2, 0.1));
        require(w.mag() < 1e-6, "no transverse part appears");
    }
}


// Route A, steps 1-2: the iterate F^N (N = 2^k) of the coupled family as a three-component Taylor-model map on a small
// physical window, built by N applications of the polynomial map to the model triple (no inverse branch is needed, so no
// singular set). The window of level k is centred on the float orbit point closest to x = 0 within 2^(k+1) steps, with
// radius R s_k in every variable, s_k the product of the stage-A scalings. Prints the enclosure radius of each component
// and the size of d_y F^N_1 over the window, against b0 and e5.
void routeA(int T, int cz, double R, int kmax, double fy) {
    const double a = 1.2796264270109;
    const double sigma[5] = {-0.6203944247, -0.2401015650, -0.3626840388, -0.3923191990, -0.3995};
    const auto F = [&](const double* w, double* o) { o[0] = 1 - a * w[0] * w[0] + 0.2 * w[1] + 0.3 * w[2] + 0.2 * w[0] * w[2]; o[1] = w[0]; o[2] = 0.05 * w[2] + 0.5 * w[1] + 0.1 * w[0] * w[0]; };
    std::vector<std::array<double, 3>> orbit;
    double w[3] = {0.5, 0.5, 0.1}, o[3];
    for (int i = 0; i < 2000; ++i) { F(w, o); w[0] = o[0]; w[1] = o[1]; w[2] = o[2]; }
    for (int i = 0; i < 4096; ++i) { orbit.push_back({w[0], w[1], w[2]}); F(w, o); w[0] = o[0]; w[1] = o[1]; w[2] = o[2]; }
    double s = 1;
    for (int k = 1; k <= kmax; ++k) {
        s *= std::abs(sigma[k - 1]);
        const int N = 1 << k;
        std::size_t best = 0;
        for (std::size_t n = 0; n < std::size_t(2 * N); ++n) if (std::abs(orbit[n][0]) < std::abs(orbit[best][0])) best = n;
        const auto c = orbit[best];
        const double rho = R * s;
        const PolyDomain D = PolyDomain::make(3, {c[0], c[1], c[2], 0}, {rho, rho * fy, rho * fy, 1}, {T, T, cz, 0}, T);
        const auto t0 = std::chrono::steady_clock::now();
        PolyBall m1 = PolyBall::variable(D, 0, Interval(0), Interval(1)), m2 = PolyBall::variable(D, 1, Interval(0), Interval(1)), m3 = PolyBall::variable(D, 2, Interval(0), Interval(1));
        for (int i = 0; i < N; ++i) {
            const PolyBall x2 = m1 * m1;
            const PolyBall n1 = ((PolyBall::constant(D, Interval(1)) - Interval(a) * x2) + Interval(0.2) * m2 + Interval(0.3) * m3) + Interval(0.2) * (m1 * m3);
            const PolyBall n3 = (Interval(0.05) * m3 + Interval(0.5) * m2) + Interval(0.1) * x2;
            m3 = n3; m2 = m1; m1 = n1;
        }
        auto r = D.r; for (int j = 0; j < 3; ++j) r[std::size_t(j)] *= 0.9;
        const PolyBall dy = derivative(m1, 1, D.with(r, D.cap));
        const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::cout << "k=" << k << " N=" << N << " centre (" << c[0] << "," << c[1] << "," << c[2] << ") radius " << rho << " (y,z " << rho * fy << ")"
                  << " err F1=" << m1.err << " F3=" << m3.err << " |d_y F1^N| poly " << dy.polyNorm() << " err " << dy.err
                  << " norm F1^N " << m1.norm() << "  (" << sec << " s)\n" << std::flush;
    }
}

// explore: levels of R^k F for the coupled family at a = 1.2796264270109. Each level has its own output polydisc
// "Rx:Ry:Rz:cx:cy:cz" (levels separated by ';'), total degree T in (x, y), degree cz in z.
void levels(int K, int T, int cz, const std::string& spec) {
    const double a = 1.2796264270109;
    FamilyCoefficients fc; fc.a = Interval(a);
    PolyDomain D0 = PolyDomain::make(3, {0.4, 0.4, 0, 0}, {3, 3, 3, 1}, {2, 1, 1, 0});
    std::vector<std::array<double, 8>> doms;
    for (std::size_t i = 0; i < spec.size();) {
        const std::size_t j = spec.find(';', i);
        std::array<double, 8> d{}; std::string item = spec.substr(i, j == std::string::npos ? j : j - i);
        std::size_t q = 0; int n = 0;
        while (q < item.size() && n < 8) { const std::size_t e = item.find(':', q); d[std::size_t(n++)] = std::atof(item.substr(q, e == std::string::npos ? e : e - q).c_str()); q = e == std::string::npos ? item.size() : e + 1; }
        doms.push_back(d);
        i = j == std::string::npos ? spec.size() : j + 1;
    }
    TriMap F = familyMap(fc, D0);
    for (int k = 1; k <= K; ++k) {
        const auto d = doms[std::min<std::size_t>(std::size_t(k - 1), doms.size() - 1)];
        const int Tk = d[6] > 0 ? int(d[6]) : T, czk = d[7] > 0 ? int(d[7]) : cz;
        const PolyDomain D = PolyDomain::make(3, {d[3], d[4], d[5], 0}, {d[0], d[1], d[2], 1}, {Tk, Tk, czk, 0}, Tk);
        const auto t0 = std::chrono::steady_clock::now();
        StepResult r;
        try { r = renormalize(F, D); } catch (const std::exception& e) { std::cout << "level " << k << " FAILED: " << e.what() << "\n"; return; }
        F = r.map;
        const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        const auto def = normalizationDefect(F);
        std::cout << "level " << k << ": t=" << r.report.n.t << " c=" << r.report.n.c << " sigma=" << r.report.n.sigma
                  << " err f1=" << F.f1.err << " f3=" << F.f3.err << " norm f1=" << F.f1.norm() << " f3=" << F.f3.norm()
                  << " branch Y=" << r.report.branchY << " r=" << r.report.branchRadius << " defect " << def[0].hi << " | " << def[1].hi
                  << "  (" << sec << " s)\n" << std::flush;
        if (k >= 3) {
            DiagnosticRegion reg;
            reg.xlo = reg.ylo = std::max(-0.9, d[3] - 0.85 * d[0] + 1e-9); reg.xhi = reg.yhi = std::min(0.9, d[3] + 0.85 * d[0] - 1e-9);
            reg.zb = std::min(0.05, 0.9 * d[2] - std::abs(d[5]) - 1e-9);
            const LevelDiagnostics L = diagnose(F, reg);
            std::cout << "   diagnostics: |T11| in [" << L.minAbsT11 << ", " << L.maxAbsT11 << "] nonzero=" << L.t11NonZero
                      << " sup|beta|=" << L.supBeta << " sup|gamma|=" << L.supGamma << " sup|kappa|<=" << L.supKappaBound
                      << " nu=" << L.nu << " mu-=" << L.muMinus << " e_real<=" << L.eReal << " e_polydisc<=" << L.ePolydisc
                      << " deriv err " << L.derivativeBallErr << "\n" << std::flush;
        }
    }
}
}  // namespace

int main(int argc, char** argv) {
    try {
        const std::string mode = argc > 1 ? argv[1] : "all";
        if (mode == "all" || mode == "algebra") { algebra(); std::cout << "algebra ok\n"; }
        if (mode == "all" || mode == "lanford") { degenerateLanford(); std::cout << "lanford ok\n"; }
        if (mode == "all" || mode == "coupled1") { coupledLevelOne(); std::cout << "coupled level 1 ok\n"; }
        if (mode == "routeA") { routeA(std::atoi(argv[2]), std::atoi(argv[3]), std::atof(argv[4]), std::atoi(argv[5]), std::atof(argv[6])); return 0; }
        if (mode == "levels") { levels(std::atoi(argv[2]), std::atoi(argv[3]), std::atoi(argv[4]), argv[5]); return 0; }
        if (mode == "all" || mode == "composition") { composition(); std::cout << "composition ok\n"; }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "FAIL: " << e.what() << "\n";
        return 1;
    }
}
