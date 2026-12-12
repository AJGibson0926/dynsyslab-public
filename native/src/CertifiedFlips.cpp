// Krawczyk certificates for periodic orbits and flips of the driven sine oscillator (CertifiedFlips.hpp).
#include <dynsyslab/core/CertifiedFlips.hpp>

#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using numerics::Interval;
using numerics::IVec2;

}  // namespace

// Approximate inverse of a dense n x n matrix (row-major) by Gauss-Jordan with partial pivoting. Only a preconditioner:
// the Krawczyk test is rigorous for any matrix C.
std::vector<double> detail::approximateInverse(std::vector<double> a, std::size_t n) {
    std::vector<double> inv(n * n, 0.0);
    for (std::size_t i = 0; i < n; ++i) inv[i * n + i] = 1;
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t p = c;
        for (std::size_t r = c + 1; r < n; ++r) if (std::abs(a[r * n + c]) > std::abs(a[p * n + c])) p = r;
        if (a[p * n + c] == 0) throw std::runtime_error("certified orbit: singular shooting matrix");
        if (p != c) for (std::size_t k = 0; k < n; ++k) { std::swap(a[p * n + k], a[c * n + k]); std::swap(inv[p * n + k], inv[c * n + k]); }
        const double d = a[c * n + c];
        for (std::size_t k = 0; k < n; ++k) { a[c * n + k] /= d; inv[c * n + k] /= d; }
        for (std::size_t r = 0; r < n; ++r) {
            if (r == c || a[r * n + c] == 0) continue;
            const double f = a[r * n + c];
            for (std::size_t k = 0; k < n; ++k) { a[r * n + k] -= f * a[c * n + k]; inv[r * n + k] -= f * inv[c * n + k]; }
        }
    }
    return inv;
}

bool detail::proveMinimalPeriod(const std::vector<IVec2>& boxes, std::size_t segments) {
    if (boxes.empty() || segments == 0 || boxes.size() % segments != 0) return false;
    const auto periods = boxes.size() / segments;
    const auto& first = boxes.front();
    const Interval twoPi = Interval(2) * numerics::piInterval();
    for (std::size_t d = 1; d < periods; ++d) {
        if (periods % d != 0) continue;
        const auto& next = boxes[d * segments];
        if (first[1].hi < next[1].lo || next[1].hi < first[1].lo) continue;
        const Interval turns = (first[0] - next[0]) / twoPi;
        if (!(std::ceil(turns.lo) > std::floor(turns.hi))) return false;
    }
    return true;
}

namespace {
using detail::approximateInverse;

Interval trace(const numerics::IMat2& m) { return m[0] + m[3]; }
Interval determinant(const numerics::IMat2& m) { return m[0] * m[3] - m[1] * m[2]; }


DrivenSineOscillator thinAtMiddle(DrivenSineOscillator o) { o.amplitude = Interval(o.amplitude.mid()); return o; }

}  // namespace

std::vector<std::array<double, 2>> refineOrbit(const DrivenSineOscillator& osc, std::vector<std::array<double, 2>> x,
                                               const std::vector<int>& winding, int iterations) {
    const DrivenSineOscillator o = thinAtMiddle(osc);
    const std::size_t p = x.size(), n = 2 * p;
    const double twoPi = 2 * 3.141592653589793;
    for (int it = 0; it < iterations; ++it) {
        std::vector<double> f(n), a(n * n, 0.0);
        for (std::size_t i = 0; i < p; ++i) {
            LohnerSet thin;
            thin.center = x[i];
            thin.radius = {Interval(0), Interval(0)};
            const auto e = enclosePeriod(o, thin, true);
            const auto image = e.image.hull();
            const auto& next = x[(i + 1) % p];
            f[2 * i] = image[0].mid() - next[0] - twoPi * winding[i];
            f[2 * i + 1] = image[1].mid() - next[1];
            for (int r = 0; r < 2; ++r) {
                for (int c = 0; c < 2; ++c) a[(2 * i + r) * n + 2 * i + c] = e.derivative[r * 2 + c].mid();
                a[(2 * i + r) * n + 2 * ((i + 1) % p) + r] -= 1;
            }
        }
        const auto inv = approximateInverse(a, n);
        for (std::size_t r = 0; r < n; ++r) {
            double d = 0;
            for (std::size_t c = 0; c < n; ++c) d += inv[r * n + c] * f[c];
            x[r / 2][r % 2] -= d;
        }
    }
    return x;
}

bool boxesInside(const std::vector<IVec2>& a, const std::vector<IVec2>& b) {
    const std::size_t p = a.size();
    if (p == 0 || b.size() != p) return false;
    for (std::size_t shift = 0; shift < p; ++shift) {
        bool in = true;
        for (std::size_t i = 0; i < p && in; ++i)
            in = numerics::interiorSubset(a[(i + shift) % p][0], b[i][0]) && numerics::interiorSubset(a[(i + shift) % p][1], b[i][1]);
        if (in) return true;
    }
    return false;
}

OrbitCertificate certifyOrbit(const DrivenSineOscillator& o, const std::vector<std::array<double, 2>>& x,
                              const std::vector<int>& winding, double radius) {
    const std::size_t p = x.size(), n = 2 * p;
    if (p == 0 || winding.size() != p) throw std::invalid_argument("certified orbit: points and winding must match");
    const Interval twoPi = Interval(2) * numerics::piInterval();
    OrbitCertificate out;
    out.radius = radius;
    std::vector<IVec2> Z(p), F(p);
    std::vector<numerics::IMat2> D(p);
    for (std::size_t i = 0; i < p; ++i) Z[i] = {Interval(x[i][0] - radius, x[i][0] + radius), Interval(x[i][1] - radius, x[i][1] + radius)};
    std::vector<double> mid(n * n, 0.0);
    for (std::size_t i = 0; i < p; ++i) {
        LohnerSet thin;
        thin.center = x[i];
        thin.radius = {Interval(0), Interval(0)};
        const IVec2 image = enclosePeriod(o, thin, false).image.hull();
        const auto& next = x[(i + 1) % p];
        F[i] = {image[0] - Interval(next[0]) - twoPi * Interval(double(winding[i])), image[1] - Interval(next[1])};
        D[i] = enclosePeriod(o, Z[i]).derivative;
        for (int r = 0; r < 2; ++r) {
            for (int c = 0; c < 2; ++c) mid[(2 * i + r) * n + 2 * i + c] = D[i][r * 2 + c].mid();
            mid[(2 * i + r) * n + 2 * ((i + 1) % p) + r] -= 1;
        }
    }
    const auto C = approximateInverse(mid, n);
    bool inside = true;
    double contraction = 0;
    for (std::size_t r = 0; r < n; ++r) {
        // K_r = x_r - (C F)_r + sum_c (delta_rc - (C DF)_rc) (Z_c - x_c)
        Interval k = Interval(x[r / 2][r % 2]);
        for (std::size_t i = 0; i < p; ++i) k -= Interval(C[r * n + 2 * i]) * F[i][0] + Interval(C[r * n + 2 * i + 1]) * F[i][1];
        for (std::size_t j = 0; j < p; ++j) {
            const std::size_t prev = (j + p - 1) % p;
            for (int m = 0; m < 2; ++m) {
                // (C DF)_{r, 2j+m} = sum_q C_{r,2j+q} D_j[q][m] - C_{r, 2 prev + m}
                Interval cdf = Interval(C[r * n + 2 * j]) * D[j][0 * 2 + m] + Interval(C[r * n + 2 * j + 1]) * D[j][1 * 2 + m]
                               - Interval(C[r * n + 2 * prev + m]);
                const Interval entry = (r == 2 * j + m ? Interval(1) : Interval(0)) - cdf;
                k += entry * (Z[j][m] - Interval(x[j][m]));
            }
        }
        const Interval z = Z[r / 2][r % 2];
        out.images.resize(p);
        out.images[r / 2][r % 2] = k;
        inside = inside && numerics::interiorSubset(k, z);
        contraction = std::max(contraction, k.width() / z.width());
    }
    out.certified = inside;
    out.contraction = contraction;
    out.boxes = Z;
    return out;
}

FlipCertificate certifyFlip(DrivenSineOscillator o, double aLow, double aHigh, const std::vector<std::array<double, 2>>& low,
                            const std::vector<std::array<double, 2>>& middle, const std::vector<std::array<double, 2>>& high,
                            const std::vector<int>& winding) {
    FlipCertificate cert;
    cert.period = middle.size();
    cert.amplitudeLow = aLow;
    cert.amplitudeHigh = aHigh;
    const double radii[] = {1e-13, 1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3};
    auto certify = [&](const std::vector<std::array<double, 2>>& seed, double& radius) {
        const auto refined = refineOrbit(o, seed, winding);
        for (const double r : radii) {
            auto c = certifyOrbit(o, refined, winding, r);
            if (c.certified) { radius = r; return c; }
        }
        return OrbitCertificate{};
    };
    // The orbit over the whole amplitude range, in boxes moving along its tangent (minimal period checked there).
    o.amplitude = Interval(aLow, aHigh);
    const auto range = certifyOrbitOverRange(o, middle, winding);
    cert.orbitOverRange = range.certified;
    cert.boxRadius = range.radius;
    if (!range.certified) return cert;
    cert.rangeBoxes = range.boxesLow;
    cert.rangeImages = range.imagesLow;
    const std::size_t p = middle.size();
    cert.minimalPeriod = true;  // certified over the amplitude range
    // The multipliers at each end.
    auto ends = [&](double amplitude, const std::vector<std::array<double, 2>>& seed,
                    const std::vector<IVec2>& rangeBoxes, Interval& chiMinus, Interval* chiOne, Interval* det) {
        o.amplitude = Interval(amplitude);
        double r = 0;
        const auto c = certify(seed, r);
        if (!c.certified || !boxesInside(c.images, rangeBoxes)) return false;
        // The Krawczyk image encloses the same endpoint orbit in a tighter set.
        const auto m = encloseMonodromy(o, c.images);
        // Liouville: the divergence of the field is -beta, so det DP^p = exp(-beta 2 pi p / omega) exactly.
        const Interval period = Interval(2) * numerics::piInterval() * Interval(double(p)) / Interval(o.omega);
        const Interval tr = trace(m), dt = numerics::intersect(determinant(m), numerics::exp(-o.beta * period));
        chiMinus = Interval(1) + tr + dt;
        if (chiOne) *chiOne = Interval(1) - tr + dt;
        if (det) *det = dt;
        return true;
    };
    const bool lowOk = ends(aLow, low, range.boxesLow, cert.chiMinusOneLow, &cert.chiOneLow, &cert.determinantLow);
    const bool highOk = ends(aHigh, high, range.boxesHigh, cert.chiMinusOneHigh, nullptr, nullptr);
    cert.signChange = lowOk && highOk && cert.chiMinusOneLow.lo > 0 && cert.chiMinusOneHigh.hi < 0;
    cert.attractingBelow = lowOk && cert.chiMinusOneLow.lo > 0 && cert.chiOneLow.lo > 0 && cert.determinantLow.mag() < 1;
    return cert;
}

}  // namespace dynsyslab::core
