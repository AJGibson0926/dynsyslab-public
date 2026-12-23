// A periodic orbit of the driven pendulum proved over a (damping, amplitude) box, and the damping derivatives of its
// multipliers (CertifiedSaddle.hpp).
//  - Orbit: Krawczyk's test (Krawczyk 1969, Computing 4:187; Moore 1977, SIAM J. Numer. Anal. 14:611) on boxes that move along
//    both numerical tangents (the parameter-dependent boxes of Kearfott & Xing 1994, SIAM J. Numer. Anal. 31:1004).
//  - Enclosures of P, DP, dP/dbeta, dP/dA and the second derivatives: the interval Taylor method with Lohner's QR
//    representation (Lohner 1987, Computer Arithmetic, Teubner) and its C^r form for the variational equations
//    (Wilczak & Zgliczynski 2011, Schedae Informaticae 20:9), through enclosePeriodJet (OscillatorJets.hpp).
#include <dynsyslab/core/CertifiedSaddle.hpp>
#include <dynsyslab/core/OscillatorJets.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using numerics::Interval;
using numerics::IMat2;
using numerics::IVec2;
using Points = std::vector<std::array<double, 2>>;

// Shooting node m covers steps (m mod k) * T/k .. of its forcing period (k = segments; k = 1: the whole period).
OscillatorBox jetBox(const DrivenSineOscillator& o, std::size_t segments = 1, std::size_t node = 0) {
    if (segments == 0 || o.stepsPerPeriod % segments != 0) throw std::invalid_argument("certified saddle: segments must divide the steps");
    OscillatorBox b;
    b.beta = o.beta;
    b.amplitude = o.amplitude;
    b.a = o.a;
    b.kappa = o.kappa;
    b.omega = o.omega;
    b.phase = o.phase;
    b.stepsPerPeriod = o.stepsPerPeriod;
    b.order = o.order;
    if (segments > 1) {
        b.steps = o.stepsPerPeriod / segments;
        b.firstStep = (node % segments) * b.steps;
    }
    return b;
}

LohnerSet thinSet(const std::array<double, 2>& x) {
    LohnerSet s;
    s.center = x;
    s.radius = {Interval(0), Interval(0)};
    return s;
}

// D_x P (columns 0, 1), dP/dbeta (2) and dP/dA (3) of P over the start set and the parameter box.
struct FirstJets { IMat2 d; IVec2 beta, amplitude, image; };
FirstJets firstJets(const DrivenSineOscillator& o, const LohnerSet& start, std::size_t segments = 1, std::size_t node = 0) {
    const auto j = enclosePeriodJet(jetBox(o, segments, node), start, 4, 1);
    FirstJets f;
    f.image = j.image.hull();
    for (int r = 0; r < 2; ++r) {
        for (int c = 0; c < 2; ++c) f.d[std::size_t(r * 2 + c)] = firstDerivative(j.map[std::size_t(r)], c);
        f.beta[std::size_t(r)] = firstDerivative(j.map[std::size_t(r)], 2);
        f.amplitude[std::size_t(r)] = firstDerivative(j.map[std::size_t(r)], 3);
    }
    return f;
}

const double radii[] = {1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3};

}  // namespace

numerics::IMat2 shootingMonodromy(const DrivenSineOscillator& o, const std::vector<IVec2>& boxes, std::size_t segments) {
    IMat2 m{Interval(1), Interval(0), Interval(0), Interval(1)};
    for (std::size_t i = 0; i < boxes.size(); ++i) m = numerics::multiply(firstJets(o, LohnerSet::box(boxes[i]), segments, i).d, m);
    return m;
}

RangeCertificate certifyOrbitOverBox(const DrivenSineOscillator& o, const Points& seed, const std::vector<int>& winding,
                                     std::size_t segments) {
    const std::size_t periods = seed.size(), p = periods * segments, n = 2 * p;
    if (periods == 0 || winding.size() != periods) throw std::invalid_argument("certified orbit: points and winding must match");
    const double A0 = o.amplitude.mid(), b0 = o.beta.mid();
    const Interval HA = o.amplitude - Interval(A0), HB = o.beta - Interval(b0), twoPi = Interval(2) * numerics::piInterval();
    DrivenSineOscillator thin = o;
    thin.amplitude = Interval(A0);
    thin.beta = Interval(b0);
    try {
        // Shooting nodes: each seed point, then its images under the first segments; the winding sits on a period's last segment.
        Points xhat(p);
        std::vector<int> turns(p, 0);
        for (std::size_t i = 0; i < periods; ++i) {
            xhat[i * segments] = seed[i];
            turns[i * segments + segments - 1] = winding[i];
            for (std::size_t q = 1; q < segments; ++q) {
                const auto im = firstJets(thin, thinSet(xhat[i * segments + q - 1]), segments, q - 1).image;
                xhat[i * segments + q] = {im[0].mid(), im[1].mid()};
            }
        }
        // Newton on the nodes at the centre, then the numerical tangents t = -C dF/dp, C the inverse of the shooting matrix.
        std::vector<double> a(n * n), fa(n), fb(n), C;
        for (int iteration = 0; iteration <= 3; ++iteration) {
            std::vector<double> f(n);
            std::fill(a.begin(), a.end(), 0.0);
            for (std::size_t i = 0; i < p; ++i) {
                const auto jets = firstJets(thin, thinSet(xhat[i]), segments, i);
                const auto& next = xhat[(i + 1) % p];
                for (int r = 0; r < 2; ++r) {
                    const auto k = std::size_t(r);
                    for (int c = 0; c < 2; ++c) a[(2 * i + k) * n + 2 * i + std::size_t(c)] = jets.d[k * 2 + std::size_t(c)].mid();
                    a[(2 * i + k) * n + 2 * ((i + 1) % p) + k] -= 1;
                    fa[2 * i + k] = jets.amplitude[k].mid();
                    fb[2 * i + k] = jets.beta[k].mid();
                    f[2 * i + k] = jets.image[k].mid() - next[k] - (r == 0 ? 2 * 3.141592653589793 * turns[i] : 0.0);
                }
            }
            C = detail::approximateInverse(a, n);
            if (iteration == 3) break;
            for (std::size_t r = 0; r < n; ++r) {
                double d = 0;
                for (std::size_t c = 0; c < n; ++c) d += C[r * n + c] * f[c];
                xhat[r / 2][r % 2] -= d;
            }
        }
        Points tA(p, {0, 0}), tB(p, {0, 0});
        for (std::size_t r = 0; r < n; ++r)
            for (std::size_t c = 0; c < n; ++c) { tA[r / 2][r % 2] -= C[r * n + c] * fa[c]; tB[r / 2][r % 2] -= C[r * n + c] * fb[c]; }
        // G_i(0, p) = P(xhat_i + T_i dp, p) - xhat_j - T_j dp - 2 pi w_i, bounded by the mean-value theorem in p = (A, beta)
        // with dP/dx, dP/dA and dP/dbeta enclosed over the tilted segment S_i and the whole box.
        std::vector<IVec2> S(p), G(p);
        for (std::size_t i = 0; i < p; ++i)
            S[i] = {Interval(xhat[i][0]) + Interval(tA[i][0]) * HA + Interval(tB[i][0]) * HB,
                    Interval(xhat[i][1]) + Interval(tA[i][1]) * HA + Interval(tB[i][1]) * HB};
        for (std::size_t i = 0; i < p; ++i) {
            const std::size_t j = (i + 1) % p;
            const IVec2 image = firstJets(thin, thinSet(xhat[i]), segments, i).image;
            const auto f = firstJets(o, LohnerSet::box(S[i]), segments, i);
            const IVec2 dA = numerics::multiply(f.d, IVec2{Interval(tA[i][0]), Interval(tA[i][1])});
            const IVec2 dB = numerics::multiply(f.d, IVec2{Interval(tB[i][0]), Interval(tB[i][1])});
            for (int r = 0; r < 2; ++r) {
                const auto k = std::size_t(r);
                G[i][k] = image[k] - Interval(xhat[j][k]) - (r == 0 ? twoPi * Interval(double(turns[i])) : Interval(0))
                          + (dA[k] + f.amplitude[k] - Interval(tA[j][k])) * HA + (dB[k] + f.beta[k] - Interval(tB[j][k])) * HB;
            }
        }
        for (const double radius : radii) {
            std::vector<IVec2> Y(p, IVec2{Interval(-radius, radius), Interval(-radius, radius)}), X(p);
            std::vector<IMat2> D(p);
            for (std::size_t i = 0; i < p; ++i) {
                X[i] = {S[i][0] + Y[i][0], S[i][1] + Y[i][1]};
                D[i] = firstJets(o, LohnerSet::box(X[i]), segments, i).d;
            }
            bool inside = true;
            for (std::size_t r = 0; r < n && inside; ++r) {
                Interval k(0);
                for (std::size_t i = 0; i < p; ++i) k -= Interval(C[r * n + 2 * i]) * G[i][0] + Interval(C[r * n + 2 * i + 1]) * G[i][1];
                for (std::size_t j = 0; j < p; ++j) {
                    const std::size_t prev = (j + p - 1) % p;
                    for (int m = 0; m < 2; ++m) {
                        const Interval cdf = Interval(C[r * n + 2 * j]) * D[j][std::size_t(m)] + Interval(C[r * n + 2 * j + 1]) * D[j][std::size_t(2 + m)]
                                             - Interval(C[r * n + 2 * prev + std::size_t(m)]);
                        k += ((r == 2 * j + std::size_t(m) ? Interval(1) : Interval(0)) - cdf) * Y[j][std::size_t(m)];
                    }
                }
                inside = numerics::interiorSubset(k, Y[r / 2][r % 2]);
            }
            if (!inside) continue;
            if (!detail::proveMinimalPeriod(X, segments)) return {};
            RangeCertificate out;
            out.certified = true;
            out.radius = radius;
            out.hull = X;
            return out;
        }
    } catch (const std::exception&) {}
    return {};
}

SaddleSensitivity saddleSensitivity(const DrivenSineOscillator& o, const std::vector<IVec2>& boxes, Interval au, Interval as,
                                    std::size_t segments) {
    const std::size_t p = boxes.size();
    if (p == 0 || segments == 0 || p % segments != 0) throw std::invalid_argument("saddle sensitivity: one box per shooting node");
    // Per point: A_i = D_x P, b_i = dP/dbeta, H_i = D_x^2 P, E_i = d(D_x P)/dbeta, over the box and the parameter cell.
    std::vector<IMat2> A(p), E(p);
    std::vector<IVec2> b(p);
    std::vector<std::array<IMat2, 2>> H(p);   // H[i][k][r * 2 + c] = d^2 P_r / dx_c dx_k
    for (std::size_t i = 0; i < p; ++i) {
        const auto j = enclosePeriodJet(jetBox(o, segments, i), LohnerSet::box(boxes[i]), 4, 2);
        for (int r = 0; r < 2; ++r) {
            const auto& f = j.map[std::size_t(r)];
            b[i][std::size_t(r)] = firstDerivative(f, 2);
            for (int c = 0; c < 2; ++c) {
                const auto e = std::size_t(r * 2 + c);
                A[i][e] = firstDerivative(f, c);
                E[i][e] = secondDerivative(f, c, 2);
                for (int k = 0; k < 2; ++k) H[i][std::size_t(k)][e] = secondDerivative(f, c, k);
            }
        }
    }
    const IMat2 I{Interval(1), Interval(0), Interval(0), Interval(1)};
    // dP^p/dbeta at fixed x_0 (the chain with x_0 held), M = D P^p, then the orbit's motion d x_0/dbeta = (I - M)^-1 dP^p/dbeta.
    IMat2 M = I;
    IVec2 B{Interval(0), Interval(0)};
    for (std::size_t i = 0; i < p; ++i) {
        M = numerics::multiply(A[i], M);
        const IVec2 ab = numerics::multiply(A[i], B);
        B = {ab[0] + b[i][0], ab[1] + b[i][1]};
    }
    const IMat2 N{I[0] - M[0], -M[1], -M[2], I[3] - M[3]};
    const Interval det = N[0] * N[3] - N[1] * N[2];
    SaddleSensitivity s;
    if (det.lo <= 0 && det.hi >= 0) return s;
    const IVec2 delta0{(N[3] * B[0] - N[1] * B[1]) / det, (N[0] * B[1] - N[2] * B[0]) / det};
    s.orbitShift = delta0;
    // dM/dbeta along the orbit: M_{i+1} = A_i M_i, dM_{i+1} = dA_i M_i + A_i dM_i, dA_i = H_i[delta_i] + E_i.
    IVec2 delta = delta0;
    IMat2 Mi = I, dM{Interval(0), Interval(0), Interval(0), Interval(0)};
    for (std::size_t i = 0; i < p; ++i) {
        IMat2 dA = E[i];
        for (std::size_t e = 0; e < 4; ++e) dA[e] += H[i][0][e] * delta[0] + H[i][1][e] * delta[1];
        const IMat2 left = numerics::multiply(dA, Mi), right = numerics::multiply(A[i], dM);
        for (std::size_t e = 0; e < 4; ++e) dM[e] = left[e] + right[e];
        Mi = numerics::multiply(A[i], Mi);
        const IVec2 ad = numerics::multiply(A[i], delta);
        delta = {ad[0] + b[i][0], ad[1] + b[i][1]};
    }
    s.trace = dM[0] + dM[3];
    // Liouville: det M = exp(-beta tau) exactly, so det' = -tau exp(-beta tau); a' = (a tr' - det') / (2a - tr), 2a_u - tr = a_u - a_s.
    const Interval tau = Interval(2) * numerics::piInterval() * Interval(double(p / segments)) / Interval(o.omega);
    const Interval dDet = -tau * numerics::exp(-o.beta * tau);
    s.unstable = (au * s.trace - dDet) / (au - as);
    s.stable = (as * s.trace - dDet) / (as - au);
    // r = L / (beta tau + L) with L = ln|a_u| (since -ln|a_s| = beta tau + L), and dr/dbeta = tau (beta L' - L) / (beta tau + L)^2.
    const Interval L = numerics::log(numerics::abs(au));
    s.logUnstable = s.unstable / au;
    const Interval S = o.beta * tau + L;
    s.ratio = numerics::intersect(L / S, L / (-numerics::log(numerics::abs(as))));
    s.ratioDerivative = tau * (o.beta * s.logUnstable - L) / (S * S);
    s.proved = true;
    return s;
}

}  // namespace dynsyslab::core
