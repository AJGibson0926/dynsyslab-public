// The float connection orbit between F_c and F* (core/connection/PlanarConnection.hpp).
#include <dynsyslab/core/connection/PlanarConnection.hpp>

#include <dynsyslab/core/connection/PlanarFixedPoint.hpp>

#include <cmath>
#include <stdexcept>

namespace dynsyslab::core::connection {
namespace {
BiBall feigenbaumStart(int n, const Bidisc& D) {   // Lanford's coefficients of g, g(0) = 1
    static const double c[] = {1, -1.5276329970, 0.1048151948, 0.0267056705, -0.0035274096, 0.0000816009, 0.0000253684, -0.0000026873};
    const BiBall x = BiBall::affine(n, D, 0, Interval(D.cx), Interval(1));
    const BiBall x2 = x * x;
    BiBall phi = BiBall::constant(n, D, Interval(c[7]));
    for (int k = 6; k >= 0; --k) phi = phi * x2 + Interval(c[k]);
    phi.err = 0;
    return phi;
}
double mid(const Interval& x) { return x.mid(); }
double distance(const BiBall& a, const BiBall& b) { BiBall d = a - b; d.err = 0; return d.norm(); }
}  // namespace

ConnectionLevel describeLevel(const BiBall& phi, const PlanarSettings& s, const BiBall& fc, const BiBall& fstar, double tGuess) {
    ConnectionLevel l;
    l.distanceFc = distance(phi, fc);
    l.distanceFstar = distance(phi, fstar);
    try {
        double p = 0.3;
        for (int k = 0; k < 60; ++k) {
            const double g = mid(evaluate(phi, Interval(p), Interval(p))) - p;
            const double dg = mid(evaluateDx(phi, Interval(p), Interval(p))) + mid(evaluateDy(phi, Interval(p), Interval(p))) - 1;
            p -= g / dg;
        }
        l.p = p;
        const double fx = mid(evaluateDx(phi, Interval(p), Interval(p))), fy = mid(evaluateDy(phi, Interval(p), Interval(p)));
        l.sFix = -std::log(std::abs(fy));
        l.flip = 1 + fx - fy;
        const auto& D = phi.domain();
        for (int i = -8; i <= 8; ++i)
            for (int j = -8; j <= 8; ++j)
                l.jacobianMax = std::max(l.jacobianMax, std::abs(mid(evaluateDy(phi, Interval(D.cx + 0.1 * i * D.rx), Interval(D.cy + 0.1 * j * D.ry)))));
    } catch (const std::exception&) {
        l.p = l.sFix = l.flip = NAN;
    }
    try {
        const auto r = renormalize(phi, s, false, tGuess);
        l.t = r.n.t.mid(); l.sigma = r.n.sigma.mid(); l.xiCentre = r.n.xiCentre;
        const RenormalizationDerivative Dr(phi, r);
        for (double x : Dr.ratios()) l.ratioMax = std::max(l.ratioMax, x);
    } catch (const std::exception&) {
        l.ratioMax = INFINITY;
    }
    return l;
}

ConnectionOrbit floatConnection(const ConnectionSettings& settings) {
    PlanarSettings s = settings.planar;
    const Bidisc& D = s.domain;
    const int n = s.degree;
    ConnectionOrbit out;
    {
        const BiBall x = BiBall::affine(n, D, 0, Interval(D.cx), Interval(1)), y = BiBall::affine(n, D, 1, Interval(D.cy), Interval(1));
        BiBall henon = BiBall::constant(n, D, Interval(1)) - Interval(4.1361661) * (x * x) - y;
        henon.err = 0;
        s.xiStart = 0.49;
        out.fc = planarFixedPoint(renormalize(henon, s, false).phi, s, 12, 1e-13).phi;
        s.xiStart = 0.83;
        out.fstar = planarFixedPoint(feigenbaumStart(n, D), s, 12, 1e-13).phi;
    }
    s.xiStart = 0.49;
    const auto evc = planarSpectrum(out.fc, s, 2, 0.0593);
    out.deltaC = evc[0].value.real();
    const BiBall vDelta = evc[0].vector;
    BiBall v2 = evc[1].vector;
    {   // scale v_2 so that s_fix = -log|phi_y(p, p)| grows by 1 per unit: d phi_y(p, p) = -phi_y(p, p)
        const ConnectionLevel lc = describeLevel(out.fc, s, out.fc, out.fc, 0.0593);
        const double py = mid(evaluateDy(out.fc, Interval(lc.p), Interval(lc.p)));
        // the fixed point moves with phi, but to first order phi_y(p, p) changes by v_y(p, p) + phi_yx p' + phi_yy p';
        // a finite-difference step measures the whole change
        const double h = 1e-6;
        BiBall probe = out.fc + Interval(h) * v2;
        probe.err = 0;
        const double ds = (describeLevel(probe, s, out.fc, out.fc, 0.0593).sFix - lc.sFix) / h;
        (void)py;
        v2 = Interval(1 / ds) * v2;
    }
    // left eigenvectors of delta_c at F_c and delta_F at F* (power iteration on the transposed float matrices)
    const auto leftDominant = [](const DerivativeMatrix& M, double& value) {
        const int N = M.size;
        std::vector<double> ell(std::size_t(N), 1.0);
        for (int it = 0; it < 200; ++it) {
            std::vector<double> nx(std::size_t(N), 0.0);
            for (int r = 0; r < N; ++r)
                for (int c = 0; c < N; ++c) nx[std::size_t(c)] += M.m[std::size_t(r) * N + c] * ell[std::size_t(r)];
            double big = 0, dot = 0, nn = 0;
            for (int c = 0; c < N; ++c) { big = std::max(big, std::abs(nx[std::size_t(c)])); dot += nx[std::size_t(c)] * ell[std::size_t(c)]; nn += ell[std::size_t(c)] * ell[std::size_t(c)]; }
            value = dot / nn;
            for (int c = 0; c < N; ++c) ell[std::size_t(c)] = nx[std::size_t(c)] / big;
        }
        return ell;
    };
    s.xiStart = 0.49;
    double dc = 0;
    const auto ellC = leftDominant(derivativeMatrix(out.fc, s, 0.0593), dc);
    s.xiStart = 0.83;
    const auto ellF = leftDominant(derivativeMatrix(out.fstar, s), out.deltaF);
    const int N = int(ellF.size());
    out.vDelta = vDelta;
    out.v2 = v2;
    out.ellF = ellF;
    const auto fsC = scaledCoefficients(out.fstar), fcC = scaledCoefficients(out.fc);
    // the orbit of a for `levels` levels; the sign of the escape component at the last level reached (delta_c's at F_c in
    // the first stage, delta_F's at F* afterwards)
    const auto orbit = [&](double a, int levels, bool atFstar, std::vector<BiBall>* maps) {
        BiBall phi = out.fc + Interval(settings.eps) * v2 + Interval(a) * vDelta;   // s_fix = eps to first order
        phi.err = 0;
        PlanarSettings sk = settings.planar;
        sk.xiStart = 0.49;
        double t = 0.0593;
        int reached = 0;
        double proj = 0;
        for (int k = 0; k <= levels; ++k) {
            if (maps) maps->push_back(phi);
            const auto c = scaledCoefficients(phi);
            proj = 0;
            for (int i = 0; i < N; ++i)
                proj += atFstar ? ellF[std::size_t(i)] * (c[std::size_t(i)] - fsC[std::size_t(i)]) : ellC[std::size_t(i)] * (c[std::size_t(i)] - fcC[std::size_t(i)]);
            reached = k;
            if (k == levels) break;
            try {
                const auto r = renormalize(phi, sk, false, t);
                phi = r.phi;
                phi.err = 0;
                t = r.n.t.mid();
                sk.xiStart = r.n.xiCentre;
                double big = 0;
                for (double x : scaledCoefficients(phi)) big = std::max(big, std::abs(x));
                if (!(big < 1e6)) break;
            } catch (const std::exception&) {
                break;
            }
        }
        return std::pair<double, int>{proj, reached};
    };
    double lo = -settings.bracket, hi = settings.bracket;
    if (settings.aStart != 0) { lo = hi = settings.aStart; } else {
    // Stage 0: bisection on the delta_c component after 4 levels (the orbit is still near F_c).
    {
        const int K = std::min(4, settings.levels);
        auto flo = orbit(lo, K, false, nullptr), fhi = orbit(hi, K, false, nullptr);
        for (int widen = 0; widen < 6 && flo.first * fhi.first > 0; ++widen) {
            lo *= 10; hi *= 10;
            flo = orbit(lo, K, false, nullptr); fhi = orbit(hi, K, false, nullptr);
        }
        if (flo.first * fhi.first > 0) throw std::runtime_error("floatConnection: no sign change of the delta_c component");
        for (int b = 0; b < settings.bisections; ++b) {
            const double m = 0.5 * (lo + hi);
            const auto fm = orbit(m, K, false, nullptr);
            if (fm.first * flo.first > 0) { lo = m; flo = fm; } else { hi = m; fhi = fm; }
        }
        out.stageA.push_back(0.5 * (lo + hi));
    }
    // Then bisection by the side of escape. Along Gamma the flip value E = 1 + phi_x - phi_y at the fixed point stays in
    // [-0.64, -0.50] (F_c: -0.54, F*: -0.64); an orbit off Gamma leaves along the unstable direction, with E rising
    // through -0.3 on one side and falling below -0.9 on the other. The side is that of the first crossing (or, when the
    // normalization fails first, the sign of E + 0.57 at the last level).
    {
        const auto flipOf = [&](const BiBall& phi) {
            double p = 0.3;
            for (int k = 0; k < 40; ++k) {
                const double g = mid(evaluate(phi, Interval(p), Interval(p))) - p;
                const double dg = mid(evaluateDx(phi, Interval(p), Interval(p))) + mid(evaluateDy(phi, Interval(p), Interval(p))) - 1;
                p -= g / dg;
            }
            return 1 + mid(evaluateDx(phi, Interval(p), Interval(p))) - mid(evaluateDy(phi, Interval(p), Interval(p)));
        };
        const auto side = [&](double a, int* depth) {
            std::vector<BiBall> maps;
            const int reached = orbit(a, settings.levels, true, &maps).second;
            double last = -0.57;
            for (int k = 0; k <= reached; ++k) {
                double e = NAN;
                try { e = flipOf(maps[std::size_t(k)]); } catch (const std::exception&) {}
                if (!std::isfinite(e)) break;
                if (depth) *depth = k;
                if (e > -0.3) return 1;
                if (e < -0.9) return -1;
                last = e;
            }
            return last + 0.57 > 0 ? 1 : -1;
        };
        double c = out.stageA.back(), w = std::max(1e-4, 1e3 * (hi - lo));
        lo = c - w; hi = c + w;
        int slo = side(lo, nullptr), shi = side(hi, nullptr);
        for (int widen = 0; widen < 4 && slo == shi; ++widen) { w *= 10; lo = c - w; hi = c + w; slo = side(lo, nullptr); shi = side(hi, nullptr); }
        if (slo == shi) throw std::runtime_error("floatConnection: both ends escape on the same side");
        for (int b = 0; b < 60 && hi - lo > 2e-16 * std::max(1e-3, std::abs(c)); ++b) {
            const double m = 0.5 * (lo + hi);
            int depth = 0;
            const int sm = side(m, &depth);
            out.survival = depth;
            if (sm == slo) lo = m; else hi = m;
        }
    }
    }
    out.a = 0.5 * (lo + hi);
    out.reached = orbit(out.a, settings.levels, true, &out.maps).second;
    double t = 0.0593;
    for (const auto& phi : out.maps) {
        PlanarSettings sk = settings.planar;
        sk.xiStart = out.levels.empty() ? 0.49 : out.levels.back().xiCentre;
        out.levels.push_back(describeLevel(phi, sk, out.fc, out.fstar, t));
        if (out.levels.back().t != 0) t = out.levels.back().t;
    }
    return out;
}

}  // namespace dynsyslab::core::connection
