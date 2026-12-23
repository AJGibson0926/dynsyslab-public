// The certified pieces of conjecture C1 (core/connection/GlobalConnection.hpp; docs/architecture/GLOBAL_CONNECTION.md).
#include <dynsyslab/core/connection/GlobalConnection.hpp>

#include <dynsyslab/core/connection/PlanarFixedPoint.hpp>
#include <dynsyslab/core/connection/RenormalizationSecond.hpp>

namespace dynsyslab::core::connection {

AreaPreservingResult certifyAreaPreservingFixedPoint(const AreaPreservingSettings& settings) {
    const PlanarSettings& s = settings.planar;
    const Bidisc& D = s.domain;
    const BiBall x = BiBall::affine(s.degree, D, 0, Interval(D.cx), Interval(1));
    const BiBall y = BiBall::affine(s.degree, D, 1, Interval(D.cy), Interval(1));
    BiBall henon = BiBall::constant(s.degree, D, Interval(1)) - Interval(settings.henonA) * (x * x) - y;
    henon.err = 0;
    const auto r0 = renormalize(henon, s, false);
    const auto fp = planarFixedPoint(r0.phi, s, 12, 1e-13);
    AreaPreservingResult out;
    out.phi = fp.phi;
    out.floatResidual = fp.residual;
    out.floatSigma = fp.n.sigma.mid();
    for (const auto& e : planarSpectrum(fp.phi, s, 8, fp.n.t.mid())) out.floatSpectrum.push_back(e.value);
    out.fixedPoint = certifyPlanarFixedPoint(fp.phi, s, 0);
    if (!out.fixedPoint.proved) return out;
    // ||phi* - phi0|| <= Y + Z ||phi* - phi0||, with Z valid on the larger certified ball
    out.rMin = out.fixedPoint.Y / (1 - out.fixedPoint.Z) * (1 + 1e-6);
    out.spectrum = certifyPlanarSpectrum(fp.phi, s, out.rMin, 1, settings.rho, settings.tau, 1);
    if (settings.rhoMinus > 0)
        out.spectrumMinus = certifyPlanarSpectrum(fp.phi, s, out.rMin, settings.rhoMinus, settings.rhoMinus, settings.tau, 1);
    if (settings.conservative) {
        const auto ev = planarSpectrum(fp.phi, s, 2, fp.n.t.mid());
        out.conservative = certifyConservative(fp.phi, s, out.rMin, ev[1].vector);
    }
    if (settings.isolation) out.isolation = certifyPlanarSpectrum(fp.phi, s, out.rMin, 0.1, 0.095, 0.1, 1);
    if (settings.isolation && settings.conservative) {
        // the eigenvector of -0.1166: its eigenpair and its Jacobian and flip functionals at the fixed point
        const auto ev = planarSpectrum(fp.phi, s, 8, fp.n.t.mid());
        std::size_t k = 0;
        for (std::size_t i = 1; i < ev.size(); ++i)
            if (std::abs(ev[i].value - -0.1166) < std::abs(ev[k].value - -0.1166)) k = i;
        const BiBall ball = widened(withDegree(fp.phi, s.degree), out.rMin);
        // Y from the centred image DR(phi0) v + r_min sup ||D^2 R[v, .]|| (RenormalizationSecond.hpp): the column sums are too wide.
        const VectorImage image = [&](const BiBall& v) { return centredImage(fp.phi, s, out.rMin, v, fp.n.t.mid()); };
        out.mu3 = classifyEigenvector(enclosePlanarDerivative(fp.phi, s, out.rMin), ball, s, ev[k].value.real(), ev[k].vector, image);
    }
    return out;
}

}  // namespace dynsyslab::core::connection
