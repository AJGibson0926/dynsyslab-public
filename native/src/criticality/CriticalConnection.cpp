// Float shooting for the heteroclinic crossover connections of the criticality ladder (core/criticality/CriticalityLadder.hpp).
//
// Start: f_0 = g_src + t v_w + a v_delta among even maps (double-double Chebyshev, LadderChebyshev.cpp), v_w the eigenvector of
// the weak unstable eigenvalue lambda = alpha_src^(src - k), v_delta that of delta_src. The side of a is decided by kneading
// theory: the kneading sequence of the critical value is compared, in the twisted lexicographic order of Milnor & Thurston
// (1988, LNM 1342:465), with the Feigenbaum sequence, on the last renormalization that exists. Renormalization preserves the
// comparison (the period-doubling substitution is order-preserving), so it is read after `levels` steps, where the distance
// from the stable manifold of the target has been amplified. The zero of the comparison along a is the crossing of the
// Feigenbaum kneading class, i.e. of W^s(g_target) (Sullivan 1992; Lyubich 1999, Ann. Math. 149:319, for z = 2; Avila &
// Lyubich 2011, Publ. IHES 114:171, for even z).
#include "LadderInternal.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

namespace dynsyslab::core::criticality {
namespace {
using detail::Cheb;
using detail::DD;
double toD(const DD& x) { return x.hi + x.lo; }

struct Source {
    Cheb g;
    std::vector<double> vw, vd;   // weak and delta eigenvectors (Chebyshev coefficients)
    double lambda{}, delta{}, alpha{};
};

double lowCoefficient(const Cheb& f, int k) { return toD(detail::chebTaylor(f, k / 2, false)); }   // x^k coefficient

Source sourceOf(int z, int k, int N) {
    Source src;
    src.g = detail::chebFixedPoint(z, N);
    src.alpha = 1 / toD(detail::chebValue(src.g, DD(1)));
    src.lambda = std::pow(src.alpha, z - k);
    const auto fs = detail::floatSpectrum(detail::chebJacobian(src.g));
    src.delta = fs.re.at(0);
    src.vd = detail::chebLift(fs.vectors.at(0));
    std::size_t best = 1;
    for (std::size_t i = 1; i < fs.re.size(); ++i)
        if (!fs.vectors[i].empty() && std::abs(fs.re[i] - src.lambda) < std::abs(fs.re[best] - src.lambda)) best = i;
    src.vw = detail::chebLift(fs.vectors.at(best));
    // The weak vector gets x^k coefficient -1 (a quadratic or quartic maximum for t > 0); v_delta unit l1 norm.
    Cheb vw(src.vw.size()); for (std::size_t i = 0; i < vw.size(); ++i) vw[i] = DD(src.vw[i]);
    const double ak = lowCoefficient(vw, k);
    for (auto& x : src.vw) x /= -ak;
    double nd = 0; for (double x : src.vd) nd += std::abs(x);
    for (auto& x : src.vd) x /= nd;
    return src;
}

Cheb startMap(const Source& src, int target, double t, DD a) {
    Cheb f = src.g;
    for (std::size_t i = 0; i < f.size(); ++i) f[i] = f[i] + DD(t) * DD(src.vw[i]) + a * DD(src.vd[i]);
    if (target >= 4) detail::chebProject(f, target);
    return f;
}

// psi decreasing on [0, 1] (sampled): x -> psi(x^2) is then unimodal with its maximum at 0.
bool unimodal(const Cheb& f) {
    double prev = detail::chebValue(f, 0.0);
    for (int i = 1; i <= 256; ++i) {
        const double v = detail::chebValue(f, i / 256.0);
        if (v >= prev) return false;
        prev = v;
    }
    return true;
}

// The side of a: the kneading comparison of the deepest renormalization that is still a period doubler. Renormalization
// preserves the comparison, and the deeper map resolves it with fewer iterates, i.e. with less rounding.
int sideOf(const Source& src, int target, double t, DD a, int levels) {
    Cheb f = startMap(src, target, t, a);
    int side = 0;
    for (int n = 0; n <= levels; ++n) {
        const double sv = toD(detail::chebValue(f, DD(1)));
        // f(1) < -1: the critical value leaves [-1, 1], beyond the full map, so above every kneading class (and psi
        // would be needed outside the Chebyshev interval [0, 1]).
        if (!std::isfinite(sv) || sv <= -1) { side = 1; break; }
        if (detail::kneadingSide(f, 2) != 0) { side = detail::kneadingSide(f, 2); break; }   // no longer a period doubler
        if (!unimodal(f)) break;   // kneading theory needs psi decreasing on [0, 1]; keep the last unimodal level's side
        const int sd = detail::kneadingSide(f, 4096);
        if (sd != 0) side = sd;
        if (n == levels) break;
        f = detail::chebRenormalize(f);
        if (target >= 4) detail::chebProject(f, target);
    }
    return side;
}

DD bisect(const Source& src, int target, double t, int levels, std::string& note) {
    const double theta = std::log(src.delta) / std::log(src.lambda);
    const double scale = std::pow(t, theta);
    const int s0 = sideOf(src, target, t, DD(0), levels);
    // Search outward for a sign change: |a| = scale * 10^j, j = -6..10, both signs.
    DD hi(0); bool found = false;
    for (int j = -6; j <= 10 && !found; ++j)
        for (const double sg : {1.0, -1.0}) {
            const DD a(sg * scale * std::pow(10.0, j));
            const int sa = sideOf(src, target, t, a, levels);
            if (sa != s0 && sa != 0) { hi = a; found = true; break; }
        }
    if (!found) { note += "no sign change of the kneading side near a = 0; "; return DD(0); }
    DD lo(0);
    for (int it = 0; it < 200; ++it) {
        const DD mid = (lo + hi) * DD(0.5);
        if (std::abs(toD(hi - lo)) <= 1e-30 * std::abs(toD(mid)) + 1e-300) break;
        const int sm = sideOf(src, target, t, mid, levels);
        if (sm == 0) return mid;
        if (sm == s0) lo = mid; else hi = mid;
    }
    return (lo + hi) * DD(0.5);
}

int weakOrder(int source, int target) {
    // The x^k direction that drives the connection: 4 -> 2 and 6 -> 2 along x^2, 6 -> 4 along x^4 (inside Sigma_4).
    if (source == 4 && target == 2) return 2;
    if (source == 6 && target == 4) return 4;
    if (source == 6 && target == 2) return 2;
    throw std::invalid_argument("criticality ladder: connections are 4->2, 6->4 and 6->2");
}
double norm1(const std::vector<DD>& v) { double s = 0; for (const auto& x : v) s += std::abs(toD(x)); return s; }
}  // namespace

std::vector<FloatEigen> evenSpectrum(int z, std::size_t count, const LadderSettings& settings) {
    const auto fs = detail::floatSpectrum(detail::chebJacobian(detail::chebFixedPoint(z, settings.chebyshev)));
    std::vector<FloatEigen> out;
    for (std::size_t i = 0; i < fs.re.size() && i < count; ++i) out.push_back({fs.re[i], fs.im[i]});
    return out;
}

ConnectionResult shootConnection(int source, int target, double t, int levels, const LadderSettings& settings) {
    const int k = weakOrder(source, target);
    const int N = settings.chebyshev;
    const Source src = sourceOf(source, k, N);
    ConnectionResult out;
    out.source = source; out.target = target;
    out.lambda = src.lambda; out.deltaSource = src.delta;
    out.theta = std::log(src.delta) / std::log(src.lambda);
    out.start = t;
    const DD a = bisect(src, target, t, levels, out.note);
    out.shift = toD(a);
    const Cheb gt = detail::chebFixedPoint(target, N);
    out.deltaTarget = detail::floatSpectrum(detail::chebJacobian(gt)).re.at(0);
    Cheb f = startMap(src, target, t, a);
    Cheb T(src.vd.size()); for (std::size_t i = 0; i < T.size(); ++i) T[i] = DD(src.vd[i]);
    for (int n = 0; n <= levels; ++n) {
        ConnectionStep st;
        st.level = n;
        st.a2 = lowCoefficient(f, 2);
        st.a4 = lowCoefficient(f, 4);
        st.alpha = 1 / toD(detail::chebValue(f, DD(1)));
        st.multiplier = 2 * toD(detail::chebTaylor(f, 1, true)) * std::pow(st.alpha, 1 - k);   // f'(1) alpha^(1-k)
        st.distanceSource = detail::chebDistance(f, src.g);
        st.distanceTarget = detail::chebDistance(f, gt);
        st.koenigs = std::pow(src.lambda, n) * t;
        st.correction = (k == 2 ? st.a2 : st.a4) / -st.koenigs;
        if (n == levels) { out.steps.push_back(st); break; }
        // The transverse tangent d f_n / d a, by a forward difference in double-double, renormalized to unit norm.
        const double eta = 1e-12;
        Cheb fp = f; for (std::size_t i = 0; i < f.size(); ++i) fp[i] = fp[i] + DD(eta) * T[i];
        Cheb r = detail::chebRenormalize(f), rp = detail::chebRenormalize(fp);
        if (target >= 4) { detail::chebProject(r, target); detail::chebProject(rp, target); }
        Cheb Tn(f.size()); for (std::size_t i = 0; i < f.size(); ++i) Tn[i] = (rp[i] - r[i]) / DD(eta);
        const double nn = norm1(Tn);
        st.ratio = nn / norm1(T);
        for (auto& x : Tn) x = x / DD(nn);
        T = std::move(Tn);
        f = std::move(r);
        out.steps.push_back(st);
        if (!std::isfinite(nn) || toD(detail::chebValue(f, DD(1))) <= -1 || detail::kneadingSide(f, 2) != 0) { out.note += "left the renormalizable maps after level " + std::to_string(n) + "; "; break; }
    }
    return out;
}

CrossoverGraph crossoverGraph(int source, const std::vector<double>& ys, int levels, const LadderSettings& settings) {
    const int target = 2, k = weakOrder(source, 2);
    const Source src = sourceOf(source, k, settings.chebyshev);
    CrossoverGraph out;
    out.lambda = src.lambda;
    out.theta = std::log(src.delta) / std::log(src.lambda);
    std::string note;
    for (const double y : ys) {
        const double G = toD(bisect(src, target, y, levels, note));
        out.y.push_back(y); out.G.push_back(G); out.profile.push_back(G / std::pow(y, out.theta));
    }
    // Least squares in the basis y^theta {1, cos, sin}(2 pi log_lambda y), y^2, y^3, each row scaled by 1/|G|.
    constexpr double twoPi = 6.283185307179586;
    std::vector<std::vector<double>> rows;
    std::vector<double> rhs;
    for (std::size_t i = 0; i < out.y.size(); ++i) {
        const double y = out.y[i], u = std::log(y) / std::log(out.lambda), yt = std::pow(y, out.theta);
        if (out.G[i] == 0) continue;
        const double w = 1 / std::abs(out.G[i]);
        rows.push_back({w * yt, w * yt * std::cos(twoPi * u), w * yt * std::sin(twoPi * u), w * y * y, w * y * y * y});
        rhs.push_back(w * out.G[i]);
    }
    if (rows.size() >= 6) {
        out.fit = detail::leastSquares(rows, rhs);
        for (std::size_t i = 0; i < rows.size(); ++i) {
            double r = rhs[i];
            for (std::size_t j = 0; j < out.fit.size(); ++j) r -= rows[i][j] * out.fit[j];
            out.fitResidual = std::max(out.fitResidual, std::abs(r));
        }
    }
    return out;
}

}  // namespace dynsyslab::core::criticality
