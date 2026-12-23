// Krawczyk enclosure of a saddle cycle of the driven sine oscillator and of its multipliers (CertifiedSaddle.hpp).
// Krawczyk 1969 (Computing 4:187), Moore 1977 (SIAM J. Numer. Anal. 14:611), Lohner 1987 (Computer Arithmetic, Teubner).
#include <dynsyslab/core/CertifiedSaddle.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using numerics::Interval;

// The multipliers of D P^p (enclosed over the proved boxes), from its trace and the Liouville determinant.
void multipliers(const DrivenSineOscillator& osc, std::size_t p, const numerics::IMat2& m, SaddleCertificate& cert) {
    // Liouville: the field's divergence is -beta, so det D P^p = exp(-beta 2 pi p / omega) exactly.
    const Interval time = Interval(2) * numerics::piInterval() * Interval(double(p)) / Interval(osc.omega);
    cert.trace = m[0] + m[3];
    cert.determinant = numerics::intersect(m[0] * m[3] - m[1] * m[2], numerics::exp(-osc.beta * time));
    const Interval half = cert.trace / Interval(2);
    const Interval disc = half * half - cert.determinant;
    if (!(disc.lo > 0) || (cert.trace.lo <= 0 && cert.trace.hi >= 0)) return;
    const Interval root = numerics::sqrt(disc);
    cert.unstable = cert.trace.lo > 0 ? half + root : half - root;
    cert.stable = cert.determinant / cert.unstable;
    const Interval au = numerics::abs(cert.unstable), as = numerics::abs(cert.stable);
    if (!(au.lo > 1) || !(as.hi < 1) || !(as.lo > 0)) return;
    cert.saddleProved = true;
    cert.crisisExponent = Interval(0.5) + numerics::log(au) / (-numerics::log(as));
}

bool plainPendulum(const DrivenSineOscillator& o) { return o.bias == 0 && o.linear == 0 && o.cubic == 0; }

// One cell: the thin-damping path keeps the bias-capable range proof; a damping interval tilts the boxes in beta as well.
SaddleCertificate cell(const DrivenSineOscillator& osc, const std::vector<std::array<double, 2>>& seed,
                       const std::vector<int>& winding, bool sensitivity, std::size_t segments) {
    SaddleCertificate cert;
    std::vector<numerics::IVec2> nodes;   // one box per shooting node
    try {
        if (osc.beta.lo < osc.beta.hi || segments > 1) {
            const auto range = certifyOrbitOverBox(osc, seed, winding, segments);
            if (!range.certified) return cert;
            cert.orbitProved = true;
            cert.radius = range.radius;
            nodes = range.hull;
            for (std::size_t i = 0; i < nodes.size(); i += segments) cert.boxes.push_back(nodes[i]);
            multipliers(osc, seed.size(), shootingMonodromy(osc, nodes, segments), cert);
        } else {
            cert = certifySaddle(osc, seed, winding);
            nodes = cert.boxes;
        }
    } catch (const std::domain_error&) {
        cert.saddleProved = false;   // an enclosure too wide for the next operation: not proved in this cell
        return cert;
    } catch (const std::runtime_error&) {
        return {};                   // no a priori enclosure: nothing proved
    }
    if (cert.saddleProved && sensitivity && plainPendulum(osc)) {
        try {
            cert.sensitivity = saddleSensitivity(osc, nodes, cert.unstable, cert.stable, segments > 1 || osc.beta.lo < osc.beta.hi ? segments : 1);
        } catch (const std::exception&) {
            cert.sensitivity = {};   // an enclosure too wide (or none): the derivatives are not proved in this cell
        }
    }
    return cert;
}

struct Part { Interval beta, amplitude; SaddleCertificate cert; };

void cover(const DrivenSineOscillator& osc, const DrivenSineOscillator& whole, const std::vector<std::array<double, 2>>& seed,
           const std::vector<int>& winding, const SaddleBoxOptions& options, int depth, std::vector<Part>& out) {
    auto c = cell(osc, seed, winding, options.sensitivity, options.segments);
    if (c.saddleProved || depth >= options.splits) { out.push_back({osc.beta, osc.amplitude, std::move(c)}); return; }
    const double rb = whole.beta.lo < whole.beta.hi ? (osc.beta.hi - osc.beta.lo) / (whole.beta.hi - whole.beta.lo) : 0;
    const double ra = whole.amplitude.lo < whole.amplitude.hi ? (osc.amplitude.hi - osc.amplitude.lo) / (whole.amplitude.hi - whole.amplitude.lo) : 0;
    if (rb == 0 && ra == 0) { out.push_back({osc.beta, osc.amplitude, std::move(c)}); return; }
    DrivenSineOscillator lo = osc, hi = osc;
    if (rb >= ra) {
        const double m = osc.beta.mid();
        lo.beta = Interval(osc.beta.lo, m);
        hi.beta = Interval(m, osc.beta.hi);
    } else {
        const double m = osc.amplitude.mid();
        lo.amplitude = Interval(osc.amplitude.lo, m);
        hi.amplitude = Interval(m, osc.amplitude.hi);
    }
    cover(lo, whole, seed, winding, options, depth + 1, out);
    cover(hi, whole, seed, winding, options, depth + 1, out);
}

}  // namespace

SaddleCertificate certifySaddle(const DrivenSineOscillator& osc, const std::vector<std::array<double, 2>>& seed,
                                const std::vector<int>& winding) {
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
    multipliers(osc, seed.size(), encloseMonodromy(osc, cert.boxes), cert);
    return cert;
}

SaddleCertificate certifySaddleOverBox(const DrivenSineOscillator& osc, const std::vector<std::array<double, 2>>& seed,
                                       const std::vector<int>& winding, const SaddleBoxOptions& options) {
    if (seed.empty() || seed.size() != winding.size()) throw std::invalid_argument("certify saddle: one winding per cycle point");
    if ((osc.beta.lo < osc.beta.hi || options.segments > 1) && !plainPendulum(osc))
        throw std::invalid_argument("certify saddle: a damping interval or segments need the plain pendulum (no bias, linear or cubic term)");
    if (options.segments == 0 || osc.stepsPerPeriod % options.segments != 0)
        throw std::invalid_argument("certify saddle: segments must divide steps_per_period");
    std::vector<Part> parts;
    cover(osc, osc, seed, winding, options, 0, parts);
    SaddleCertificate out;
    out.orbitProved = out.saddleProved = out.sensitivity.proved = true;
    bool first = true, firstSensitivity = true;
    auto join = [](bool fresh, Interval& a, Interval b) { a = fresh ? b : numerics::hull(a, b); };
    for (const auto& part : parts) {
        const auto& c = part.cert;
        out.orbitProved = out.orbitProved && c.orbitProved;
        out.saddleProved = out.saddleProved && c.saddleProved;
        out.sensitivity.proved = out.sensitivity.proved && c.sensitivity.proved;
        out.radius = std::max(out.radius, c.radius);
        if (c.boxes.size() == seed.size()) {
            if (out.boxes.empty()) out.boxes = c.boxes;
            else for (std::size_t i = 0; i < seed.size(); ++i)
                for (int k = 0; k < 2; ++k) out.boxes[i][k] = numerics::hull(out.boxes[i][k], c.boxes[i][k]);
        }
        SaddleCell row{part.beta, part.amplitude, c.orbitProved, c.saddleProved, c.radius, c.unstable, c.stable, c.crisisExponent,
                       c.sensitivity};
        out.cells.push_back(row);
        if (!c.saddleProved) continue;
        join(first, out.trace, c.trace);
        join(first, out.determinant, c.determinant);
        join(first, out.unstable, c.unstable);
        join(first, out.stable, c.stable);
        join(first, out.crisisExponent, c.crisisExponent);
        if (c.sensitivity.proved) {
            auto& s = out.sensitivity;
            for (int k = 0; k < 2; ++k) join(firstSensitivity, s.orbitShift[std::size_t(k)], c.sensitivity.orbitShift[std::size_t(k)]);
            join(firstSensitivity, s.trace, c.sensitivity.trace);
            join(firstSensitivity, s.unstable, c.sensitivity.unstable);
            join(firstSensitivity, s.stable, c.sensitivity.stable);
            join(firstSensitivity, s.logUnstable, c.sensitivity.logUnstable);
            join(firstSensitivity, s.ratio, c.sensitivity.ratio);
            join(firstSensitivity, s.ratioDerivative, c.sensitivity.ratioDerivative);
            firstSensitivity = false;
        }
        first = false;
    }
    if (!out.saddleProved) out.sensitivity.proved = false;
    return out;
}

}  // namespace dynsyslab::core
