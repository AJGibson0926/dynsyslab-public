// Certified kneading sides (core/criticality/CriticalityLadder.hpp, SideCertificate). The critical orbit x_1 = f(0),
// x_(n+1) = f(x_n) of x -> Phi(x^z) - t x^2 is enclosed in double-double interval arithmetic for every Phi in a ball of the
// weighted l1 space of the disc |u - c| <= rho (the ball's supremum bound on the disc) and every t in [0, t1]. Its symbols
// (R for x > 0, L for x < 0) are compared with Feigenbaum's sequence A_(n+1) = A_n c A_n in the twisted lexicographic order
// of Milnor & Thurston (1988, LNM 1342:465; Collet & Eckmann 1980, Iterated Maps of the Interval, II.3). The first
// difference decides the side for every map of the ball at once.
#include "LadderInternal.hpp"

#include <cmath>
#include <stdexcept>

namespace dynsyslab::core::criticality::detail {
namespace {
using certify::Ball;
using certify::Interval;

const std::vector<bool>& feigenbaum(std::size_t length) {
    static std::vector<bool> F{true};
    while (F.size() < length) {
        std::size_t r = 0; for (bool b : F) r += b;
        std::vector<bool> b = F; b.push_back(r % 2 == 0); b.insert(b.end(), F.begin(), F.end());
        F = std::move(b);
    }
    return F;
}
}  // namespace

SideCertificate certifySide(const certify::Setup& s, int z, const Ball& phi, const Ball& eta, double a, double t1,
                            std::size_t maxSymbols) {
    SideCertificate out;
    out.a = a; out.t1 = t1;
    Ball f = phi;
    const std::size_t n = std::max(phi.a.size(), eta.a.size());
    f.a.resize(n, Interval(0));
    for (std::size_t i = 0; i < eta.a.size(); ++i) f.a[i] = f.a[i] + Interval(a) * eta.a[i];
    f.err = certify::dd_bound::up(phi.err + certify::dd_bound::up(std::abs(a) * eta.err));
    const Interval t = Interval(0.0, t1);
    const auto& F = feigenbaum(maxSymbols);
    Interval x(1);   // x_1 = f(0) = Phi(0) = 1
    int parity = 0;
    for (std::size_t k = 0; k < maxSymbols; ++k) {
        out.width = x.r;
        int sym = 0;
        if (x.lower() > 0) sym = 1; else if (x.upper() < 0) sym = -1;
        if (sym == 0) { out.symbols = k; out.note = "an iterate's interval contains 0"; return out; }
        const int ref = F[k] ? 1 : -1;
        if (sym != ref) {
            out.side = (parity % 2 == 0 ? 1 : -1) * (sym > ref ? 1 : -1);
            out.symbols = k + 1;
            return out;
        }
        parity += sym > 0;
        Interval x2 = x * x, u = x2;
        for (int p = 2; p < z; p += 2) u = u * x2;
        try {
            Interval v = Interval(1) + u * s.A.D.eval(f, u - Interval(s.k.c));
            if (z >= 4) v = v - t * x2;
            x = v;
        } catch (const std::domain_error&) { out.symbols = k; out.note = "an iterate left the disc"; return out; }
    }
    out.symbols = maxSymbols;
    out.note = "no difference within the symbols tried";
    return out;
}

}  // namespace dynsyslab::core::criticality::detail
