// The certified Feigenbaum fixed points g_z, z = 2, 4, 6, in the class F_z of maps Phi(x^z), with delta_z, alpha_z, the
// identity g'(1) = alpha^(z-1) and the certified count of the spectrum of DR on F_z (core/criticality/CriticalityLadder.hpp).
// Fixed point: the Newton-Kantorovich check of certify::certifyFixedPointFrom (radii-polynomial form: Yamamoto 1998, SIAM J.
// Numer. Anal. 35:2004; van den Berg & Lessard 2015, Notices AMS 62:1057) from a collocation seed. Eigenpair: the radii
// polynomial of certify::certifyEigenpair. Count: the Schur-complement disc argument of core/connection/SpectralCount.hpp
// (Kato 1995, IV.3.4; Koch, Schenkel & Wittwer 1996, SIAM Rev. 38:565). The eigenvalues of the residue blocks
// (alpha^(z-k), alpha^(-k)) are exact consequences of the certified alpha (Theorem LC2; Kamowitz 1981, Proc. AMS 83:517).
#include "LadderInternal.hpp"

#include <chrono>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core::criticality {
namespace {
using certify::Interval;

Interval powerOf(const Interval& x, int n) {
    Interval r(1);
    for (int i = 0; i < std::abs(n); ++i) r = r * x;
    return n >= 0 ? r : Interval(1) / r;
}
}  // namespace

CriticalFixedPoint certifyCriticalFixedPoint(int z, const LadderSettings& settings) {
    if (z != 2 && z != 4 && z != 6) throw std::invalid_argument("criticality ladder: z must be 2, 4 or 6");
    const auto start = std::chrono::steady_clock::now();
    CriticalFixedPoint out;
    out.z = z;
    out.settings = settings;
    const certify::Setup s = detail::setupOf(z, settings);
    const auto Phi = detail::collocationSeed(z, 18);
    const certify::FixedPoint g = certify::certifyFixedPointFrom(s, detail::phiFromPsi(Phi, s.k.c, s.L), settings.newtonSteps);
    out.radius = g.radius; out.Y = g.Y; out.Z = g.Z;
    for (const auto& a : g.phi.a) out.phi.push_back(a.mid());
    // s = Phi(1) = 1 + phi(w = 1 - c), alpha = 1 / s.
    const Interval sI = Interval(1) + s.A.D.eval(g.phi, Interval(1 - s.k.c));
    const Interval alpha = Interval(1) / sI;
    out.s = detail::toEnclosure(sI);
    out.alpha = detail::toEnclosure(alpha);
    // Phi'(0) = phi(0); Phi'(1) = phi(1) + phi'(1); g'(1) = z Phi'(1).
    out.leading = detail::toEnclosure(detail::taylorAt(s, g.phi, 0, 0));
    const Interval dPhi1 = detail::taylorAt(s, g.phi, 1, 0) + detail::taylorAt(s, g.phi, 1, 1);
    out.derivativeAtOne = detail::toEnclosure(Interval(double(z)) * dPhi1);
    out.alphaPower = detail::toEnclosure(powerOf(alpha, z - 1));
    for (int k = 2; k < z; k += 2) {
        out.lowOrder.push_back(detail::toEnclosure(powerOf(alpha, z - k)));
        out.coordinate.push_back(detail::toEnclosure(powerOf(alpha, -k)));
    }
    // DR over the certified ball; float spectrum for the guess of delta.
    const certify::Operator B = certify::encloseDerivative(s, g.phi);
    const auto fs = detail::floatSpectrum(B.mid);
    const certify::Eigenpair ev = certify::certifyEigenpair(s, B, fs.re.at(0));
    out.delta = detail::toEnclosure(ev.mu);
    // Kneading sides of g + a eta - t x^2 over the fixed point's ball and the eigenvector's ball (eta scaled to largest
    // coefficient 1, its ball radius included).
    certify::Ball eta = ev.vector;
    double big = 0; for (const auto& c : eta.a) big = std::max(big, std::abs(c.mid()));
    for (auto& c : eta.a) c = c * Interval(1 / big);
    eta.err = certify::dd_bound::up(eta.err / big + ev.radius / big);
    for (const double a : settings.sideAmplitudes)
        for (const double sg : {1.0, -1.0}) out.sides.push_back(detail::certifySide(s, z, g.phi, eta, sg * a, settings.sideT, 1u << 16));
    // The count outside settings.countRadius: float eigenvalues above 1.02 rho are counted; those above 0.3 rho enter the basis.
    const auto L = detail::enclosureOf(s, B);
    const auto sp = connection::countSpectrum(L, 1.02 * settings.countRadius, settings.countRadius, 0.3 * settings.countRadius, 1);
    out.count.proved = sp.proved;
    out.count.rho = settings.countRadius;
    out.count.stableNorm = sp.worstColumn;
    out.count.eta = sp.eta;
    out.count.note = sp.note;
    for (std::size_t i = 0; i < sp.centre.size(); ++i) out.count.discs.push_back({sp.centre[i], sp.radius[i]});
    out.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    return out;
}

}  // namespace dynsyslab::core::criticality
