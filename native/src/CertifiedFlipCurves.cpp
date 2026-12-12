// Krawczyk certificates of flip curves over damping intervals, and the flip's normal-form coefficient (CertifiedFlipCurves.hpp).
#include <dynsyslab/core/CertifiedFlipCurves.hpp>
#include <dynsyslab/core/CertifiedFlips.hpp>

#include "FlipCurveAffine.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using numerics::Interval;
using numerics::IMat2;
using numerics::IVec2;
using numerics::Jet;

}  // namespace

Interval flipNormalForm(const FlipCurveSettings& s, const std::vector<IVec2>& boxes, Interval amplitude, Interval beta) {
    // Jet of P^p at x_0: the jets of P at x_i (valid at the orbit's points, which lie in the boxes), composed.
    std::vector<Jet> acc;
    for (std::size_t i = 0; i < boxes.size(); ++i) {
        const PeriodJet J = enclosePeriodJet(segmentBox(s, beta, amplitude, i), LohnerSet::box(boxes[i]), 2, 3);
        std::vector<Jet> f{J.map[0], J.map[1]};
        acc = i == 0 ? f : numerics::compose(f, acc);
    }
    const IMat2 M{firstDerivative(acc[0], 0), firstDerivative(acc[0], 1), firstDerivative(acc[1], 0), firstDerivative(acc[1], 1)};
    // Eigenvectors of M for the eigenvalue -1 (exactly -1 at the bifurcation point): q right, p left.
    IVec2 q, pl;
    if (M[1].mag() >= M[2].mag()) { q = {M[1], Interval(-1) - M[0]}; pl = {Interval(-1) - M[3], M[1]}; }
    else { q = {Interval(-1) - M[3], M[2]}; pl = {M[2], Interval(-1) - M[0]}; }
    const Interval pq = pl[0] * q[0] + pl[1] * q[1];
    pl = {pl[0] / pq, pl[1] / pq};
    auto B = [&](const IVec2& u, const IVec2& w) {
        IVec2 r{Interval(0), Interval(0)};
        for (int k = 0; k < 2; ++k)
            for (int i = 0; i < 2; ++i)
                for (int j = 0; j < 2; ++j) r[std::size_t(k)] += secondDerivative(acc[std::size_t(k)], i, j) * u[std::size_t(i)] * w[std::size_t(j)];
        return r;
    };
    IVec2 C{Interval(0), Interval(0)};
    for (int k = 0; k < 2; ++k)
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j)
                for (int l = 0; l < 2; ++l)
                    C[std::size_t(k)] += thirdDerivative(acc[std::size_t(k)], i, j, l) * q[std::size_t(i)] * q[std::size_t(j)] * q[std::size_t(l)];
    const IVec2 bqq = B(q, q);
    // (M - I)^{-1} bqq by Cramer's rule.
    const Interval m00 = M[0] - Interval(1), m11 = M[3] - Interval(1), det = m00 * m11 - M[1] * M[2];
    const IVec2 w{(m11 * bqq[0] - M[1] * bqq[1]) / det, (m00 * bqq[1] - M[2] * bqq[0]) / det};
    const IVec2 bqw = B(q, w);
    return Interval(1) / Interval(6) * (pl[0] * C[0] + pl[1] * C[1]) - Interval(1) / Interval(2) * (pl[0] * bqw[0] + pl[1] * bqw[1]);
}

FlipBoxCertificate certifyFlipBox(const FlipCurveSettings& s, Interval beta, const FlipPoint& center,
                                  const std::vector<double>& T, const std::vector<double>& minimumRadius, int maxInflations,
                                  bool normalForm) {
    const auto started = std::chrono::steady_clock::now();
    const std::size_t p = center.points.size(), n = 2 * p + 1, cols = n + 1;
    FlipBoxCertificate cert;
    cert.betaLow = beta.lo;
    cert.betaHigh = beta.hi;
    cert.beta0 = beta.mid();
    cert.amplitude0 = center.amplitude;
    cert.slope = T[n - 1];
    const double b0 = cert.beta0, w = numerics::roundUp(std::max(beta.hi - b0, b0 - beta.lo));
    const Interval S(-w, w), B = Interval(b0) + S;
    auto finish = [&](const char* why) {
        cert.failure = why;
        cert.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
        return cert;
    };
    std::vector<double> u0(n);
    for (std::size_t r = 0; r + 1 < n; ++r) u0[r] = center.points[r / 2][r % 2];
    u0[n - 1] = center.amplitude;
    try {
        std::vector<IVec2> thin(p);
        for (std::size_t i = 0; i < p; ++i) thin[i] = {Interval(u0[2 * i]), Interval(u0[2 * i + 1])};
        const auto e0 = encloseAugmented(s, thin, Interval(u0[n - 1]), Interval(b0), center.winding);
        std::vector<double> a(n * n);
        for (std::size_t r = 0; r < n; ++r) for (std::size_t c = 0; c < n; ++c) a[r * n + c] = e0.derivative[r * cols + c].mid();
        const auto C = detail::approximateInverse(a, n);
        // Initial Y: a multiple of the Newton correction, or the given radii.
        std::vector<Interval> Y(n);
        for (std::size_t r = 0; r < n; ++r) {
            double d = 0;
            for (std::size_t c = 0; c < n; ++c) d += std::abs(C[r * n + c]) * e0.value[c].mag();
            double rad = std::max(4 * d, 1e-14 * (1 + std::abs(u0[r])));
            if (r < minimumRadius.size()) rad = std::max(rad, minimumRadius[r]);
            Y[r] = Interval(-rad, rad);
        }
        std::vector<Interval> K(n), I_CDG(n * n), Ccol(n);
        bool inside = false;
        for (int attempt = 0; attempt <= maxInflations && !inside; ++attempt) {
            cert.inflations = std::size_t(attempt);
            // Krawczyk at every beta of the box, in affine form: K(beta) - (U0 + T s) = -C(beta) G(U0 + T s, beta)
            // + (I - C(beta) DG(U0 + T s + Y, beta)) Y, with C(beta) = C0 + C1 s, C1 = -C0 E C0 (E = dDG/ds along the curve)
            // so that I - C DG cancels to first order in s.
            const auto e = flipaffine::encloseAffine(s, center, b0, S, T, Y);
            std::vector<double> E(n * n), C1(n * n, 0.0), EC(n * n, 0.0);
            for (std::size_t q = 0; q < n * n; ++q) E[q] = e.derivative[q].b.mid();
            for (std::size_t r = 0; r < n; ++r)
                for (std::size_t q = 0; q < n; ++q)
                    for (std::size_t c = 0; c < n; ++c) EC[r * n + c] += E[r * n + q] * C[q * n + c];
            for (std::size_t r = 0; r < n; ++r)
                for (std::size_t q = 0; q < n; ++q)
                    for (std::size_t c = 0; c < n; ++c) C1[r * n + c] -= C[r * n + q] * EC[q * n + c];
            auto Caff = [&](std::size_t r, std::size_t c) { return flipaffine::Aff{Interval(C[r * n + c]), Interval(C1[r * n + c]), Interval(0)}; };
            inside = true;
            double contraction = 0;
            for (std::size_t r = 0; r < n; ++r) {
                flipaffine::Aff cg;
                for (std::size_t c = 0; c < n; ++c) cg += flipaffine::mul(Caff(r, c), e.value[c], S);
                Interval k = -flipaffine::eval(cg, S);
                for (std::size_t c = 0; c < n; ++c) {
                    flipaffine::Aff cdg;
                    for (std::size_t q = 0; q < n; ++q) cdg += flipaffine::mul(Caff(r, q), e.derivative[q * n + c], S);
                    I_CDG[r * n + c] = (r == c ? Interval(1) : Interval(0)) - flipaffine::eval(cdg, S);
                    k += I_CDG[r * n + c] * Y[c];
                }
                Ccol[r] = flipaffine::eval(Caff(r, n - 1), S);
                K[r] = k;
                inside = inside && numerics::interiorSubset(k, Y[r]);
                contraction = std::max(contraction, k.width() / Y[r].width());
            }
            cert.contraction = contraction;
            if (!inside)   // epsilon-inflation (Rump 1983; Moore, Kearfott & Cloud 2009, sec. 8.4)
                for (std::size_t r = 0; r < n; ++r) Y[r] = numerics::inflate(numerics::hull(Y[r], K[r]), 0.1, 1e-15);
            if (std::isnan(contraction)) break;
        }
        cert.krawczyk = inside;
        if (!inside) return finish("Krawczyk inclusion failed");
        double radius = 0;
        for (const auto& y : Y) radius = std::max(radius, y.mag());
        cert.radius = radius;
        cert.offset = K[n - 1];
        // Boxes and images at the ends.
        auto at = [&](Interval sAt, const std::vector<Interval>& set, std::vector<IVec2>& pts, Interval& amp) {
            pts.assign(p, IVec2{});
            for (std::size_t i = 0; i < p; ++i)
                for (std::size_t m = 0; m < 2; ++m) pts[i][m] = Interval(u0[2 * i + m]) + Interval(T[2 * i + m]) * sAt + set[2 * i + m];
            amp = Interval(u0[n - 1]) + Interval(T[n - 1]) * sAt + set[n - 1];
        };
        at(Interval(beta.lo) - Interval(b0), Y, cert.boxesLow, cert.amplitudeBoxLow);
        at(Interval(beta.lo) - Interval(b0), K, cert.imagesLow, cert.amplitudeImageLow);
        at(Interval(beta.hi) - Interval(b0), Y, cert.boxesHigh, cert.amplitudeBoxHigh);
        at(Interval(beta.hi) - Interval(b0), K, cert.imagesHigh, cert.amplitudeImageHigh);
        cert.amplitudeLow = cert.amplitudeImageLow;
        cert.amplitudeHigh = cert.amplitudeImageHigh;
        cert.amplitudeHull = Interval(u0[n - 1]) + Interval(T[n - 1]) * S + K[n - 1];
        // Orbit hulls over the box (Krawczyk images: they contain the solution for every beta).
        std::vector<IVec2> hullK(p);
        for (std::size_t i = 0; i < p; ++i)
            for (std::size_t m = 0; m < 2; ++m) hullK[i][m] = Interval(u0[2 * i + m]) + Interval(T[2 * i + m]) * S + K[2 * i + m];
        cert.minimalPeriod = detail::proveMinimalPeriod(hullK, s.segments);
        // Direction of the crossing: z = DG^{-1} e_g, from z = C e_g + (I - C DG) z (a Krawczyk test for the linear system).
        std::vector<Interval> z(n), z0(n);
        for (std::size_t r = 0; r < n; ++r) { z0[r] = Ccol[r]; z[r] = numerics::inflate(z0[r], 0.5, 1e-14); }
        for (int it = 0; it < 12; ++it) {
            std::vector<Interval> next(n);
            bool in = true;
            for (std::size_t r = 0; r < n; ++r) {
                Interval v = z0[r];
                for (std::size_t c = 0; c < n; ++c) v += I_CDG[r * n + c] * z[c];
                next[r] = v;
                in = in && numerics::interiorSubset(v, z[r]);
            }
            if (in) {
                const Interval dA = next[n - 1];
                cert.crossing = dA.hi < 0 ? -1 : dA.lo > 0 ? 1 : 0;
                break;
            }
            for (std::size_t r = 0; r < n; ++r) z[r] = numerics::inflate(numerics::hull(z[r], next[r]), 0.2, 1e-14);
        }
        if (normalForm) {
            // At the box's centre damping only: a Krawczyk certificate at beta0 itself (thin, so its boxes are ~1e-11 wide)
            // and c over its Krawczyk image. Over the whole box the third-derivative enclosures are too wide to exclude 0.
            const auto centre = certifyFlipBox(s, Interval(b0), center, T, {}, maxInflations, false);
            if (centre.krawczyk) {
                cert.normalForm = flipNormalForm(s, centre.imagesLow, centre.amplitudeImageLow, Interval(b0));
                cert.nondegenerate = cert.normalForm.lo > 0 || cert.normalForm.hi < 0;
            }
        }
        cert.proved = cert.krawczyk && cert.minimalPeriod;
        return finish(cert.proved ? "" : "minimal period not shown");
    } catch (const std::exception& ex) {
        return finish(ex.what());
    }
}

}  // namespace dynsyslab::core
