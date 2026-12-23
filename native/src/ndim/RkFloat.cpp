// Floating-point helpers of the renormalization step: evaluation of the polynomial parts and the normalization (t, c, sigma)
// (core/ndim/RkStep.hpp). No rigour here: the results only choose the exact conjugacy that RkStep.cpp then encloses.
#include <dynsyslab/core/ndim/RkStep.hpp>

#include <cmath>
#include <stdexcept>

namespace dynsyslab::core::ndim {

double evaluateFloat(const PolyBall& f, double x, double y, double z, int dvar) {
    const PolyDomain& d = f.domain();
    const double X[kMaxVars] = {x - d.c[0], y - d.c[1], z - d.c[2], 0.0};
    // Horner in every variable; in the differentiated one the sum runs over m >= 1 with the factor m, which gives
    // sum m c_m X^(m-1) (the last Horner step is not multiplied by X).
    const auto rec = [&](auto&& self, int k, std::size_t off) -> double {
        if (k == kMaxVars) return f.coefficient(off);
        double s = 0;
        const int low = (k == dvar) ? 1 : 0;
        for (int m = d.cap[std::size_t(k)]; m >= low; --m) {
            const double mult = (k == dvar) ? double(m) : 1.0;
            s = s * X[k] + mult * self(self, k + 1, off + std::size_t(m) * d.t->stride[std::size_t(k)]);
        }
        return s;
    };
    return rec(rec, 0, 0);
}

namespace {
struct Fl {
    const PolyBall &f1, &f3;
    double F1(double x, double y, double z, int dv = -1) const { return evaluateFloat(f1, x, y, z, dv); }
    double F3(double x, double y, double z, int dv = -1) const { return evaluateFloat(f3, x, y, z, dv); }
    double xi(double u, double y, double z, double start) const {
        double x = start;
        for (int i = 0; i < 200; ++i) {
            const double dx = (F1(x, y, z) - u) / F1(x, y, z, 0);
            x -= dx;
            if (std::abs(dx) < 1e-15) return x;
        }
        throw std::runtime_error("normalizationOf: the float branch did not converge");
    }
};
struct GPoint { double g1, g3, d1; };   // G1, G3 and dG1/du at (u, y, z)
GPoint gAt(const Fl& F, double u, double y, double z, double start) {
    const double xi = F.xi(u, y, z, start);
    const double dxi = 1 / F.F1(xi, y, z, 0);
    const double d0 = F.F3(xi, y, z), dd0 = F.F3(xi, y, z, 0) * dxi;
    const double a = F.F1(u, xi, d0), g3 = F.F3(u, xi, d0);
    const double da = F.F1(u, xi, d0, 0) + F.F1(u, xi, d0, 1) * dxi + F.F1(u, xi, d0, 2) * dd0;
    const double dg3 = F.F3(u, xi, d0, 0) + F.F3(u, xi, d0, 1) * dxi + F.F3(u, xi, d0, 2) * dd0;
    const double g1 = F.F1(a, u, g3);
    const double d1 = F.F1(a, u, g3, 0) * da + F.F1(a, u, g3, 1) + F.F1(a, u, g3, 2) * dg3;
    return {g1, g3, d1};
}
}  // namespace

StepNormalization normalizationOf(const TriMap& F, double xiStart) {
    const Fl fl{F.f1, F.f3};
    const auto base = [&](double t) {
        double c = 0;
        for (int i = 0; i < 200; ++i) {
            const double next = gAt(fl, t, t, c, xiStart).g3;
            if (std::abs(next - c) < 1e-17) { c = next; break; }
            c = next;
        }
        return c;
    };
    const auto h = [&](double t) { return gAt(fl, t, t, base(t), xiStart).d1; };
    double t0 = 0, t1 = 1e-3, h0 = h(t0), h1 = h(t1);
    for (int i = 0; i < 60 && h1 != h0; ++i) {
        const double t2 = t1 - h1 * (t1 - t0) / (h1 - h0);
        t0 = t1; h0 = h1; t1 = t2; h1 = h(t1);
        if (std::abs(t1 - t0) < 1e-16) break;
    }
    StepNormalization n;
    n.t = t1; n.c = base(t1);
    n.sigma = gAt(fl, n.t, n.t, n.c, xiStart).g1 - n.t;
    return n;
}

}  // namespace dynsyslab::core::ndim
