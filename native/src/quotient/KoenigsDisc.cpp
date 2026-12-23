// Containment certificate of the Koenigs form on binary64 balls (Rump 1999): see core/QuotientSpectrum.hpp. Port of
// disc_cert.py. Each ball operation adds a bound of its midpoint rounding error and inflates the radius sum.
#include <dynsyslab/core/QuotientSpectrum.hpp>

#include "../certify/Certificates.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <vector>

namespace dynsyslab::core {
namespace {
using cd = std::complex<double>;
constexpr double kU = 1.1102230246251565e-16;   // 2^-53
constexpr double kInfl = 1.0 + 64 * kU;
constexpr double kTiny = 1e-300;

struct DB {
    cd m; double r{0};
    DB() = default;
    DB(cd mid, double rad = 0) : m(mid), r(rad) {}   // NOLINT
    double mag() const { return (std::abs(m) * (1 + 4 * kU) + r) * kInfl; }
};
DB operator+(const DB& a, const DB& b) { const cd m = a.m + b.m; return {m, ((a.r + b.r) + 2 * kU * std::abs(m)) * kInfl + kTiny}; }
DB operator-(const DB& a, const DB& b) { return a + DB(-b.m, b.r); }
DB operator*(const DB& a, const DB& b) {
    const cd m = a.m * b.m;
    const double am = std::abs(a.m) * (1 + 4 * kU), bm = std::abs(b.m) * (1 + 4 * kU);
    return {m, (am * b.r + a.r * bm + a.r * b.r + 4 * kU * std::abs(m)) * kInfl + kTiny};
}

struct Gd {
    std::vector<double> phi, dphi; double eta{0};
    void eval(const DB& x, DB& g, DB& dg) const {
        const DB y = x * x, w = y - DB(0.7);
        const double wm = w.mag();
        if (wm > 1.4) throw std::domain_error("leaves |w| <= 1.4");
        auto poly = [&](const std::vector<double>& co) {
            DB s(co.back());
            for (std::size_t i = co.size() - 1; i-- > 0;) s = s * w + DB(co[i]);
            return s;
        };
        DB p = poly(phi); p.r += eta;
        DB dp = poly(dphi); dp.r += eta / (1.5 - wm) * kInfl;
        g = y * p + DB(1.0);
        const DB a = x * p, b = y * x * dp;
        dg = a * DB(2.0) + b * DB(2.0);
    }
};

bool krawczyk(const Gd& G, const DB& w, cd xm, double R) {
    const DB X(xm, R);
    DB gm, dgm, gX, dgX;
    G.eval(DB(xm), gm, dgm);
    const cd y = 1.0 / dgm.m;
    G.eval(X, gX, dgX);
    const DB Kx = DB(xm) - (gm - w) * DB(y) + (DB(1.0) - dgX * DB(y)) * DB(0.0, R);
    return std::abs(Kx.m - xm) * (1 + 4 * kU) + Kx.r < R;
}
}  // namespace

KoenigsDiscCertificate certifyKoenigsDisc(double r, std::size_t terms) {
    const auto setup = certify::defaultSetup(terms);
    const auto fp = certify::certifyFixedPoint(setup);
    Gd G;
    double lo = 0;
    for (std::size_t k = 0; k < fp.phi.a.size(); ++k) {
        G.phi.push_back(fp.phi.a[k].m.hi);
        lo += (std::abs(fp.phi.a[k].m.lo) + fp.phi.a[k].r) * std::pow(1.5, double(k));
    }
    G.eta = (fp.phi.err + lo) * (1 + 1e-6) + 1e-300;
    for (std::size_t k = 1; k < G.phi.size(); ++k) G.dphi.push_back(double(k) * G.phi[k]);
    KoenigsDiscCertificate out;
    double x0 = 0.8323672369;
    DB gx, dgx;
    for (int i = 0; i < 6; ++i) { G.eval(DB(cd(x0)), gx, dgx); if (i < 5) x0 -= (gx.m / dgx.m).real(); }
    const double Rx = 1e-12;
    if (!krawczyk(G, DB(0.0), cd(x0), Rx)) return out;
    DB g0, dg0, lam, dl;
    G.eval(DB(cd(x0), Rx), g0, dg0);
    G.eval(DB(cd(1.0)), lam, dl);
    const DB c(dg0.m / (2 * x0), (dg0.r + std::abs(dg0.m) * Rx / (x0 - Rx)) / (2 * (x0 - Rx)) * kInfl * 1.01);
    const DB lc = lam * c;
    const double S = lc.mag() * r * (1 + 1e-12), cm = std::abs(c.m) - c.r;
    const int nr = 64, nt = 512;
    bool ok = true;
    double worstOmega = 0, maxK = 0;
    const double pi = std::acos(-1.0);
    for (int i = 0; i < nr; ++i) {
        const double rho0 = S * i / nr, rho1 = S * (i + 1) / nr;
        const double wr = std::hypot(0.5 * (rho1 - rho0), rho1 * pi / nt) * 1.001 + 1e-15;
        for (int t = 0; t < nt; ++t) {
            const cd wc = 0.5 * (rho0 + rho1) * std::polar(1.0, (t + 0.5) * 2 * pi / nt);
            cd x(x0);
            DB gv, dv;
            for (int it = 0; it < 60; ++it) { G.eval(DB(x), gv, dv); x -= (gv.m - wc) / dv.m; }
            G.eval(DB(x), gv, dv);
            const double R = std::max(4 * wr / std::abs(dv.m), 1e-10);
            if (!krawczyk(G, DB(wc, wr), x, R)) ok = false;
            worstOmega = std::max(worstOmega, (std::abs(x - cd(x0)) + R) * 1.001);
            if (i == nr - 1) maxK = std::max(maxK, std::abs(x) + R);
        }
    }
    const double rad = worstOmega;
    double minre = 1e300;
    const int q = 400;
    const cd inv0 = 1.0 / dg0.m;
    for (int k = 0; k < 40; ++k) {
        const double a0 = rad * k / 40, a1 = rad * (k + 1) / 40;
        const double br = std::hypot(0.5 * (a1 - a0), a1 * pi / q) * 1.001;
        for (int t = 0; t < q; ++t) {
            const cd xc = cd(x0) + 0.5 * (a0 + a1) * std::polar(1.0, (t + 0.5) / q * 2 * pi);
            DB g, dX;
            G.eval(DB(xc, br), g, dX);
            const DB z = dX * DB(inv0);
            minre = std::min(minre, z.m.real() - z.r - std::abs(z.m) * 1e-15);
        }
    }
    maxK = maxK / cm * kInfl;
    out.x0 = x0; out.lambda = lam.m.real(); out.discRadius = rad; out.minRealPart = minre; out.maxK = maxK;
    out.certified = ok && minre > 0 && maxK < r;
    return out;
}

}  // namespace dynsyslab::core
