// Proved continuation of a periodic orbit of the driven sine oscillator across an amplitude window (CertifiedFlips.hpp).
// Interval continuation by Krawczyk proofs on parameter-dependent boxes (predictor along the tangent): Kearfott & Xing 1994
// (SIAM J. Numer. Anal. 31:1004); for periodic orbits of ODEs, van den Berg, Lessard & Mischaikow 2010 (Math. Comp. 79:1565)
// and Wilczak & Zgliczynski 2011 (SIAM J. Appl. Dyn. Syst. 10:1632, period doublings of the Roessler system).
#include <dynsyslab/core/CertifiedFlips.hpp>

#include <algorithm>
#include <cmath>

namespace dynsyslab::core {
namespace {
using numerics::Interval;
using numerics::IVec2;
using Points = std::vector<std::array<double, 2>>;


LohnerSet thinSet(const std::array<double, 2>& x) {
    LohnerSet s;
    s.center = x;
    s.radius = {Interval(0), Interval(0)};
    return s;
}

// The orbit near xhat (at A0) for every A in [A0 - h, A0 + h], in the moving boxes xhat + t (A - A0) + Y, |Y| <= radius.
RangeCertificate tiltedPiece(DrivenSineOscillator o, double A0, double h, const Points& xhat, const Points& t,
                             const std::vector<double>& C, const std::vector<int>& winding, double radius) {
    const std::size_t p = xhat.size(), n = 2 * p;
    const Interval requestedAmplitude = o.amplitude;
    const Interval twoPi = Interval(2) * numerics::piInterval(), H(-h, h);
    DrivenSineOscillator thin = o;
    thin.amplitude = Interval(A0);
    o.amplitude = Interval(A0) + H;
    std::vector<IVec2> G(p), Y(p, IVec2{Interval(-radius, radius), Interval(-radius, radius)}), S(p), X(p);
    std::vector<numerics::IMat2> D(p);
    for (std::size_t i = 0; i < p; ++i) S[i] = {Interval(xhat[i][0]) + Interval(t[i][0]) * H, Interval(xhat[i][1]) + Interval(t[i][1]) * H};
    for (std::size_t i = 0; i < p; ++i) {
        const std::size_t j = (i + 1) % p;
        // G_i(0, A) = P(xhat_i + t_i (A - A0), A) - xhat_j - t_j (A - A0) - 2 pi w_i, by the mean-value theorem in A.
        const IVec2 image = enclosePeriod(thin, thinSet(xhat[i]), false).image.hull();
        const auto seg = enclosePeriod(o, LohnerSet::box(S[i]), true, true);
        const IVec2 dt = numerics::multiply(seg.derivative, IVec2{Interval(t[i][0]), Interval(t[i][1])});
        G[i] = {image[0] - Interval(xhat[j][0]) - twoPi * Interval(double(winding[i])) + (dt[0] + seg.amplitudeDerivative[0] - Interval(t[j][0])) * H,
                image[1] - Interval(xhat[j][1]) + (dt[1] + seg.amplitudeDerivative[1] - Interval(t[j][1])) * H};
        X[i] = {S[i][0] + Y[i][0], S[i][1] + Y[i][1]};
        D[i] = enclosePeriod(o, X[i]).derivative;
    }
    RangeCertificate out;
    std::vector<IVec2> K(p);
    for (std::size_t r = 0; r < n; ++r) {
        Interval k(0);
        for (std::size_t i = 0; i < p; ++i) k -= Interval(C[r * n + 2 * i]) * G[i][0] + Interval(C[r * n + 2 * i + 1]) * G[i][1];
        for (std::size_t j = 0; j < p; ++j) {
            const std::size_t prev = (j + p - 1) % p;
            for (int m = 0; m < 2; ++m) {
                const Interval cdf = Interval(C[r * n + 2 * j]) * D[j][0 * 2 + m] + Interval(C[r * n + 2 * j + 1]) * D[j][1 * 2 + m]
                                     - Interval(C[r * n + 2 * prev + m]);
                k += ((r == 2 * j + m ? Interval(1) : Interval(0)) - cdf) * Y[j][m];
            }
        }
        if (!numerics::interiorSubset(k, Y[r / 2][r % 2])) return out;
        K[r / 2][r % 2] = k;
    }
    out.certified = true;
    out.radius = radius;
    out.hull = X;
    auto at = [&](Interval amplitude, const std::vector<IVec2>& set) {
        const Interval s = amplitude - Interval(A0);
        std::vector<IVec2> v(p);
        for (std::size_t i = 0; i < p; ++i)
            v[i] = {Interval(xhat[i][0]) + Interval(t[i][0]) * s + set[i][0], Interval(xhat[i][1]) + Interval(t[i][1]) * s + set[i][1]};
        return v;
    };
    out.boxesLow = at(Interval(requestedAmplitude.lo), Y);
    out.imagesLow = at(Interval(requestedAmplitude.lo), K);
    out.boxesHigh = at(Interval(requestedAmplitude.hi), Y);
    out.imagesHigh = at(Interval(requestedAmplitude.hi), K);
    return out;
}

// Numerical tangent dx/dA of the orbit and the preconditioner (inverse of the midpoint shooting matrix), at A0.
void tangent(DrivenSineOscillator o, double A0, const Points& x, const std::vector<int>& winding, Points& t, std::vector<double>& C) {
    const std::size_t p = x.size(), n = 2 * p;
    o.amplitude = Interval(A0);
    std::vector<double> a(n * n, 0.0), fa(n);
    for (std::size_t i = 0; i < p; ++i) {
        const auto e = enclosePeriod(o, thinSet(x[i]), true, true);
        for (int r = 0; r < 2; ++r) {
            for (int c = 0; c < 2; ++c) a[(2 * i + r) * n + 2 * i + c] = e.derivative[r * 2 + c].mid();
            a[(2 * i + r) * n + 2 * ((i + 1) % p) + r] -= 1;
            fa[2 * i + r] = e.amplitudeDerivative[r].mid();
        }
    }
    (void)winding;
    C = detail::approximateInverse(a, n);
    t.assign(p, {0, 0});
    for (std::size_t r = 0; r < n; ++r) {
        double s = 0;
        for (std::size_t c = 0; c < n; ++c) s -= C[r * n + c] * fa[c];
        t[r / 2][r % 2] = s;
    }
}

const double radii[] = {1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4};
constexpr std::size_t radiusCount = sizeof(radii) / sizeof(radii[0]);

// Tries the radii from index `first` up; `accept` may reject a certified piece (false: try a larger radius; it returns
// whether to keep trying). `used` is the index that succeeded.
template <class Accept>
RangeCertificate rangeProof(const DrivenSineOscillator& o, const Points& guess, const std::vector<int>& winding, int iterations,
                            std::size_t first, std::size_t& used, Points& xhat, Points& tan, Accept accept) {
    const double A0 = o.amplitude.mid(), h = numerics::roundUp(std::max(o.amplitude.hi - A0, A0 - o.amplitude.lo));
    DrivenSineOscillator thin = o;
    thin.amplitude = Interval(A0);
    xhat = refineOrbit(thin, guess, winding, iterations);
    std::vector<double> C;
    tangent(o, A0, xhat, winding, tan, C);
    for (std::size_t i = first; i < radiusCount; ++i) {
        auto piece = tiltedPiece(o, A0, h, xhat, tan, C, winding, radii[i]);
        if (!piece.certified) continue;
        if (!detail::proveMinimalPeriod(piece.hull)) break;
        bool more = true;
        if (!accept(piece, more)) { if (more) continue; break; }
        used = i;
        return piece;
    }
    return {};
}

}  // namespace

RangeCertificate certifyOrbitOverRange(const DrivenSineOscillator& o, const std::vector<std::array<double, 2>>& seed,
                                       const std::vector<int>& winding) {
    std::size_t used = 0;
    Points xhat, tan;
    try {
        return rangeProof(o, seed, winding, 3, 0, used, xhat, tan, [](const RangeCertificate&, bool&) { return true; });
    } catch (const std::exception&) { return {}; }
}

BranchCertificate certifyBranch(DrivenSineOscillator o, double from, double to, Points seed, const std::vector<int>& winding,
                                double minimumStep, std::size_t maxPieces) {
    BranchCertificate out;
    out.amplitudeFrom = out.amplitudeReached = from;
    const std::size_t p = seed.size();
    const double direction = to >= from ? 1 : -1;
    double a = from, width = std::abs(to - from) / 256;
    Points t(p, {0, 0});
    std::vector<IVec2> previous;   // Krawczyk image of the last piece at its end
    std::size_t first = 0;         // smallest radius worth trying: one below the last one used
    while (direction * (to - a) > 0 && out.pieces < maxPieces) {
        const double w = std::min(width, std::abs(to - a));
        RangeCertificate piece;
        std::size_t used = first;
        try {
            Points guess = seed, xhat, tan;
            for (std::size_t i = 0; i < p; ++i) for (int m = 0; m < 2; ++m) guess[i][m] += t[i][m] * direction * w / 2;
            DrivenSineOscillator range = o;
            range.amplitude = Interval(std::min(a, a + direction * w), std::max(a, a + direction * w));
            piece = rangeProof(range, guess, winding, out.pieces == 0 ? 3 : 2, first, used, xhat, tan,
                               [&](const RangeCertificate& c, bool& more) {
                                   more = true;
                                   return previous.empty() || boxesInside(previous, direction > 0 ? c.boxesLow : c.boxesHigh);
                               });
            if (piece.certified) { seed = xhat; t = tan; }
        } catch (const std::exception&) { piece.certified = false; }
        if (!piece.certified) {
            width /= 2;
            if (width < minimumStep) break;
            continue;
        }
        if (previous.empty()) {
            out.firstBoxes = direction > 0 ? piece.boxesLow : piece.boxesHigh;
            out.firstImages = direction > 0 ? piece.imagesLow : piece.imagesHigh;
        }
        previous = direction > 0 ? piece.imagesHigh : piece.imagesLow;
        // Next piece starts at a + w: move the seed there along the tangent.
        for (std::size_t i = 0; i < p; ++i) for (int m = 0; m < 2; ++m) seed[i][m] += t[i][m] * direction * w / 2;
        a = w == std::abs(to - a) ? to : a + direction * w;
        out.amplitudeReached = a;
        out.largestRadius = std::max(out.largestRadius, radii[used]);
        first = used > 0 ? used - 1 : 0;
        ++out.pieces;
        width *= 1.5;
    }
    out.certified = a == to;
    return out;
}

}  // namespace dynsyslab::core
