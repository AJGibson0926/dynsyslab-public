// Krawczyk enclosure of a saddle cycle of the driven sine oscillator and of its multipliers (CertifiedSaddle.hpp).
#include <dynsyslab/core/CertifiedSaddle.hpp>

#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {

SaddleCertificate certifySaddle(const DrivenSineOscillator& osc, const std::vector<std::array<double, 2>>& seed,
                                const std::vector<int>& winding) {
    using numerics::Interval;
    if (seed.empty() || seed.size() != winding.size()) throw std::invalid_argument("certify saddle: one winding per cycle point");
    SaddleCertificate cert;
    if (osc.amplitude.width() > 0) {
        const auto range = certifyOrbitOverRange(osc, seed, winding);
        if (!range.certified) return cert;
        cert.radius = range.radius;
        cert.boxes = range.hull;
    } else {
        const auto refined = refineOrbit(osc, seed, winding);
        for (const double r : {1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5}) {
            const auto c = certifyOrbit(osc, refined, winding, r);
            if (c.certified) { cert.radius = r; cert.boxes = c.images; break; }
        }
        if (cert.boxes.empty()) return cert;
    }
    cert.orbitProved = true;
    const auto m = encloseMonodromy(osc, cert.boxes);
    // Liouville: the field's divergence is -beta, so det D P^p = exp(-beta 2 pi p / omega) exactly.
    const Interval beta = osc.beta;
    const Interval time = Interval(2) * numerics::piInterval() * Interval(double(seed.size())) / Interval(osc.omega);
    cert.trace = m[0] + m[3];
    cert.determinant = numerics::intersect(m[0] * m[3] - m[1] * m[2], numerics::exp(-beta * time));
    const Interval half = cert.trace / Interval(2);
    const Interval disc = half * half - cert.determinant;
    if (!(disc.lo > 0) || (cert.trace.lo <= 0 && cert.trace.hi >= 0)) return cert;
    const Interval root = numerics::sqrt(disc);
    cert.unstable = cert.trace.lo > 0 ? half + root : half - root;
    cert.stable = cert.determinant / cert.unstable;
    const Interval au = numerics::abs(cert.unstable), as = numerics::abs(cert.stable);
    if (!(au.lo > 1) || !(as.hi < 1) || !(as.lo > 0)) return cert;
    cert.saddleProved = true;
    cert.crisisExponent = Interval(0.5) + numerics::log(au) / (-numerics::log(as));
    return cert;
}

}  // namespace dynsyslab::core
