// Adaptive covers of a damping interval by certified flip-curve boxes, and numerical continuation of flip points in the
// damping (CertifiedFlipCurves.hpp).
#include <dynsyslab/core/CertifiedFlipCurves.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using numerics::Interval;
using numerics::IVec2;

FlipPoint advanced(FlipPoint f, const std::vector<double>& t, double ds) {
    for (std::size_t r = 0; r + 1 < t.size(); ++r) f.points[r / 2][r % 2] += t[r] * ds;
    f.amplitude += t.back() * ds;
    return f;
}

bool contained(const std::vector<IVec2>& a, Interval aa, const std::vector<IVec2>& b, Interval ba) {
    if (a.size() != b.size() || !numerics::interiorSubset(aa, ba)) return false;
    for (std::size_t i = 0; i < a.size(); ++i)
        if (!numerics::interiorSubset(a[i][0], b[i][0]) || !numerics::interiorSubset(a[i][1], b[i][1])) return false;
    return true;
}

}  // namespace

FlipPoint continueFlipPoint(const FlipCurveSettings& s, double from, double to, FlipPoint f, std::size_t steps) {
    f = refineFlipPoint(s, from, f, 3);
    for (std::size_t k = 0; k < steps; ++k) {
        const double b = from + (to - from) * double(k) / double(steps), next = from + (to - from) * double(k + 1) / double(steps);
        const auto t = flipTangent(s, b, f);
        f = refineFlipPoint(s, next, advanced(f, t, next - b), 4);
    }
    return f;
}

FlipCurveCover coverFlipCurve(const FlipCurveSettings& s, double from, double to, FlipPoint seed, const FlipCoverOptions& o) {
    const auto started = std::chrono::steady_clock::now();
    if (!(from < to)) throw std::invalid_argument("flip curve cover: needs from < to");
    FlipCurveCover cover;
    cover.from = from;
    cover.to = to;
    cover.reached = from;
    double b = from, width = o.initialWidth;
    FlipPoint f = refineFlipPoint(s, from, seed, 3);
    double fb = from;                         // the damping at which f is a flip point
    std::vector<double> t = flipTangent(s, fb, f);
    const std::size_t n = t.size();
    while (b < to && cover.boxes.size() < o.maxBoxes) {
        const double hi = width >= to - b ? to : b + width;
        const Interval B(b, hi);
        const double b0 = B.mid();
        FlipBoxCertificate cert;
        FlipPoint center;
        std::vector<double> tc;
        try {
            double residual = 0;
            center = refineFlipPoint(s, b0, advanced(f, t, b0 - fb), 3, &residual);
            tc = flipTangent(s, b0, center);
            // Y must contain the previous box's image at b, so that the two boxes prove the same curve.
            std::vector<double> minimum(n, 0.0);
            if (!cover.boxes.empty()) {
                const auto& prev = cover.boxes.back();
                const Interval sAt = Interval(b) - Interval(b0);
                for (std::size_t r = 0; r < n; ++r) {
                    const Interval image = r + 1 < n ? prev.imagesHigh[r / 2][r % 2] : prev.amplitudeImageHigh;
                    const double c = r + 1 < n ? center.points[r / 2][r % 2] : center.amplitude;
                    const Interval d = image - (Interval(c) + Interval(tc[r]) * sAt);
                    minimum[r] = numerics::roundUp(1.05 * d.mag() + 1e-15);
                }
            }
            cert = certifyFlipBox(s, B, center, tc, minimum, 8, o.normalForm);
        } catch (const std::exception& ex) {
            cert.failure = ex.what();
        }
        bool linked = true;
        if (cert.proved && !cover.boxes.empty()) {
            const auto& prev = cover.boxes.back();
            linked = contained(prev.imagesHigh, prev.amplitudeImageHigh, cert.boxesLow, cert.amplitudeBoxLow);
        }
        if (!cert.proved || !linked) {
            ++cover.failures;
            width /= 2;
            if (width < o.minimumWidth) break;
            continue;
        }
        if (!cover.boxes.empty()) cover.linked.push_back(linked);
        cover.boxes.push_back(cert);
        f = center;
        fb = b0;
        t = tc;
        b = hi;
        cover.reached = b;
        width *= o.growth;
    }
    cover.complete = b == to;
    cover.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    return cover;
}

}  // namespace dynsyslab::core
