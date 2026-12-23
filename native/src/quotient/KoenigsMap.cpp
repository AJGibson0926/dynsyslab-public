// Koenigs-form map K on wide fixed-point balls: see KoenigsMap.hpp. Port of the K stage of qc.py.
#include "KoenigsMap.hpp"
#include <dynsyslab/core/Progress.hpp>

#include "../certify/Certificates.hpp"
#include "../certify/WideFixedPoint.hpp"

#include <boost/multiprecision/cpp_bin_float.hpp>

#include <chrono>
#include <fstream>
#include <mutex>
#include <stdexcept>

namespace dynsyslab::core::quotient {
namespace {
using Real = bmp::cpp_bin_float_100;

CBall horner(const std::vector<Fx>& co, const CBall& w) {
    CBall s(co.back());
    for (std::size_t i = co.size() - 1; i-- > 0;) s = s * w + CBall(co[i]);
    return s;
}
// Point division in fixed point (used only for Newton steps and preconditioners, never trusted).
CBall pointDivide(const CBall& a, const CBall& b) {
    const Fx den = floorShift(b.re * b.re + b.im * b.im, kShift);
    return CBall(floorShift(a.re * b.re + a.im * b.im, kShift) * fxOne() / den,
                 floorShift(a.im * b.re - a.re * b.im, kShift) * fxOne() / den);
}
}  // namespace

WideG certifiedG(std::size_t terms) {
    static std::mutex mutex;   // guards the list only; certifyFixedPoint below is itself cached and thread-safe
    static std::vector<std::pair<std::size_t, WideG>> cache;
    { std::lock_guard<std::mutex> lock(mutex); for (auto& e : cache) if (e.first == terms) return e.second; }
    const auto setup = certify::defaultSetup(terms);
    const auto fp = certify::certifyFixedPoint(setup);
    WideG g;
    g.c0 = fxFromDouble(setup.k.c);
    double err = fp.phi.err, rad = 0;
    for (std::size_t k = 0; k < fp.phi.a.size(); ++k) {
        const auto& a = fp.phi.a[k];
        g.phi.push_back(fxFromDouble(a.m.hi) + fxFromDouble(a.m.lo));
        rad += a.r * std::pow(setup.A.D.rho, double(k));
    }
    g.err = (err + rad) * (1 + 1e-9) + 1e-300;
    for (std::size_t k = 1; k < g.phi.size(); ++k) g.dphi.push_back(g.phi[k] * static_cast<long long>(k));
    { std::lock_guard<std::mutex> lock(mutex); cache.emplace_back(terms, g); }
    return g;
}

WideG certifiedGWide(std::size_t terms, const std::string& file) {
    static std::mutex mutex;
    static std::vector<std::pair<std::string, WideG>> cache;   // by terms and file
    const std::string key = std::to_string(terms) + "|" + file;
    { std::lock_guard<std::mutex> lock(mutex); for (auto& e : cache) if (e.first == key) return e.second; }
    certify::WideFixedPoint w;
    bool loaded = false;
    if (!file.empty()) {
        std::ifstream in(file);
        if (in) { w = certify::readWideFixedPoint(in); loaded = w.terms == terms; }
    }
    if (!loaded) {
        w = certify::certifyFixedPointWide(terms);
        if (!file.empty()) { std::ofstream out(file); certify::writeWideFixedPoint(out, w); }
    }
    WideG g;
    g.c0 = fxFromDouble(w.c);
    double rho = 1;
    double floorLoss = 0;   // each coefficient is floored to a multiple of 2^-256: at most 2^-256 rho^k of the weighted norm
    for (std::size_t k = 0; k < w.phi.size(); ++k) {
        g.phi.push_back(Fx(bmp::ldexp(w.phi[k], int(kShift)).convert_to<bmp::cpp_int>()));
        floorLoss += rho * std::ldexp(1.0, -250);
        rho *= w.rho;
    }
    g.err = (w.radius + floorLoss) * (1 + 1e-9) + 1e-300;
    for (std::size_t k = 1; k < g.phi.size(); ++k) g.dphi.push_back(g.phi[k] * static_cast<long long>(k));
    { std::lock_guard<std::mutex> lock(mutex); cache.emplace_back(key, g); }
    return g;
}

void evalG(const WideG& g, const CBall& x, CBall& value, CBall& derivative) {
    const CBall y = x * x, w = y - CBall(g.c0);
    const double wm = w.mag();
    if (wm > 1.45) throw std::domain_error("g: |w| > 1.45");
    CBall p = horner(g.phi, w);
    p.r = (p.r + g.err) * kInflate;
    CBall dp = horner(g.dphi, w);
    dp.r = (dp.r + g.err / (1.5 - wm)) * kInflate;
    value = CBall(fxOne()) + y * p;
    derivative = scaleBy(x * p, 2) + scaleBy(x * y * dp, 2);
}

CBall rootOfG(const WideG& g, const CBall& w, const CBall& start) {
    CBall x(start.re, start.im), gv, dv;
    const Fx tiny = fxOne() >> (g.err < 1e-28 ? 235 : 200);   // the Newton iterate must be within the radii tried below
    for (int it = 0; it < 40; ++it) {
        evalG(g, x, gv, dv);
        const CBall dx = pointDivide(gv - CBall(w.re, w.im), dv);
        x = x - CBall(dx.re, dx.im);
        if (bmp::abs(dx.re) + bmp::abs(dx.im) < tiny) break;
    }
    x = CBall(x.re, x.im);
    CBall gm, dgm;
    evalG(g, x, gm, dgm);
    const CBall y = pointDivide(CBall(fxOne()), CBall(dgm.re, dgm.im));
    // Radii to try: the original list when g is the double-double certificate; scaled by g.err when it is far smaller (the root of
    // g = w moves by about err / |g'| when g changes by err).
    std::vector<double> radii{3e-27, 1e-26, 3e-26, 1e-25, 1e-24};
    if (g.err < 1e-28) { radii.clear(); for (double f : {1.5, 3.0, 10.0, 30.0, 100.0, 1e3, 1e4}) radii.push_back(f * g.err); }
    for (double R : radii) {
        const CBall X(x.re, x.im, R);
        CBall gX, dgX;
        evalG(g, X, gX, dgX);
        const CBall Kx = x - y * (gm - w) + (CBall(fxOne()) - y * dgX) * CBall(Fx(0), Fx(0), R);
        if (std::hypot(fxToDouble(Kx.re - x.re), fxToDouble(Kx.im - x.im)) * (1 + 1e-12) + Kx.r < R)
            return CBall(x.re, x.im, R);
    }
    throw std::runtime_error("Krawczyk enclosure of the root of g failed");
}

std::vector<CBall> unitCircleTable(int Q) {
    const Real pi("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534211706798214808651328230664709384460955058223172535940812848111745028410270193852110555964462294895493038196");
    std::vector<CBall> out;
    const Real eps("1e-95");
    auto toFx = [](const Real& v) {
        bmp::cpp_int i = bmp::ldexp(v, int(kShift)).convert_to<bmp::cpp_int>();
        return Fx(i);
    };
    for (int k = 0; k < Q; ++k) {
        const Real t = 2 * pi * k / Q;
        Real c = 1, s = t, tc = 1, ts = t;
        for (int i = 1;; ++i) {
            tc = -tc * t * t / ((2 * i - 1) * (2 * i));
            ts = -ts * t * t / ((2 * i) * (2 * i + 1));
            c += tc; s += ts;
            if (bmp::abs(tc) + bmp::abs(ts) < eps) break;
        }
        out.emplace_back(toFx(c), toFx(s), ulpBound());
    }
    return out;
}

KoenigsData buildKoenigs(const WideG& g, const KoenigsParameters& p, double r) {
    const auto t0 = std::chrono::steady_clock::now();
    KoenigsData d;
    CBall one(fxOne()), gl, dl;
    evalG(g, one, gl, dl);
    d.lam = gl.re; d.lamRad = gl.r * kInflate;
    const CBall x0 = rootOfG(g, CBall(Fx(0)), CBall(fxFromDouble(0.8323672369)));
    d.x0 = x0;
    d.c = fxFromDouble(-1.3485121706711194);   // any nonzero c gives a conjugate operator (a dilation)
    const CBall lc = CBall(d.lam, Fx(0), d.lamRad) * CBall(d.c);
    const int Q = p.trapezoidPoints, NK = p.terms;
    const auto TR = unitCircleTable(Q);
    const Fx cAbs = bmp::abs(d.c);
    Fx inv = (fxOne() * fxOne() + cAbs / 2) / cAbs;   // 1 / |c|, rounded
    CBall invc(d.c.sign() < 0 ? Fx(-inv) : inv);
    invc.r = ulpBound();
    const Fx rhoFx = fxRational(13, 10);
    std::vector<CBall> Kv;
    CBall xs(x0.re, x0.im);
    for (int k = 0; k < Q; ++k) {
        ProgressSink::get().pollOrThrow("koenigs_roots", std::size_t(k), std::size_t(Q - k), -1, std::size_t(Q));
        const CBall w = lc * (TR[k] * CBall(rhoFx));
        const CBall xb = rootOfG(g, w, xs);
        xs = CBall(xb.re, xb.im);
        if (std::hypot(fxToDouble(xb.re - x0.re), fxToDouble(xb.im)) + xb.r > 0.5)
            throw std::runtime_error("root leaves the injectivity disc");
        Kv.push_back(xb * invc);
    }
    const double Rp = p.containRadius;
    double ali = 0;
    for (int l = 1; l <= 3; ++l) ali += std::pow(p.rho / Rp, double(l) * Q);
    ali *= 1.01;
    const Fx invRho = fxRational(10, 13);
    Fx ipw = fxOne();
    d.Km.resize(NK); d.Kr.resize(NK);
    for (int m = 0; m < NK; ++m) {
        ProgressSink::get().pollOrThrow("koenigs_modes", std::size_t(m), std::size_t(NK - m), -1, std::size_t(NK));
        Fx sre = 0; double srad = 0;
        for (int k = 0; k < Q; ++k) {
            const CBall t = Kv[k] * TR[std::size_t((-(long long)k * m) % Q + Q) % Q];
            sre += t.re; srad += t.r;
        }
        const double pw = std::pow(10.0 / 13.0, m) * (1 + 1e-13);
        d.Km[m] = floorShift((sre / Q) * ipw, kShift);
        d.Kr[m] = (srad / Q * pw + p.containBound * std::pow(Rp, -m) * ali + Q * ulpBound()) * kInflate * (1 + 1e-12);
        ipw = fxMul(ipw, invRho);
    }
    d.tauK = p.containBound * std::pow(r / Rp, NK) / (1 - r / Rp) * kInflate;
    d.secondsSpent = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return d;
}

}  // namespace dynsyslab::core::quotient
