// Multiple shooting for the connection F_c -> F* (core/connection/ConnectionShooting.hpp; references there).
#include <dynsyslab/core/connection/ConnectionShooting.hpp>

#include <dynsyslab/core/connection/PlanarFixedPoint.hpp>

#include <Eigen/Dense>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core::connection {
namespace {
using Mat = Eigen::MatrixXd;
using Vec = Eigen::VectorXd;

Vec toVec(const BiBall& f, int degree) {
    const auto c = scaledCoefficients(withDegree(f, degree));
    return Eigen::Map<const Vec>(c.data(), Eigen::Index(c.size()));
}
BiBall toMap(const Vec& v, const PlanarSettings& s, const Bidisc& D) {
    std::vector<double> c(v.data(), v.data() + v.size());
    return fromScaled(c, s.degree, D);
}

// Normalization continuation data per level (t and the centre of xi), updated whenever a level is evaluated.
struct Continuation {
    std::vector<double> t, xi;
};

// R^m from `start` at level k0: the end map, and (when J is given) the product of the float derivative matrices.
// dom[k]: the bidisc of level k.
BiBall segment(const BiBall& start, int k0, int m, const PlanarSettings& base, const std::vector<Bidisc>& dom, Continuation& c, Mat* J,
               std::vector<BiBall>* maps) {
    BiBall phi = start;
    phi.err = 0;
    const Eigen::Index n = Eigen::Index(BiBall(base.degree, base.domain).size());
    if (J) *J = Mat::Identity(n, n);
    for (int k = k0; k < k0 + m; ++k) {
        if (maps) (*maps)[std::size_t(k)] = phi;
        PlanarSettings s = base;
        s.domain = dom[std::size_t(k) + 1];
        s.xiStart = c.xi[std::size_t(k)];
        const auto r = renormalize(phi, s, false, c.t[std::size_t(k)]);
        c.t[std::size_t(k)] = r.n.t.mid();
        c.xi[std::size_t(k)] = r.n.xiCentre;
        if (J) {
            const auto M = derivativeMatrix(phi, s, r.n.t.mid());
            const Mat L = Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>(M.m.data(), M.size, M.size);
            *J = L * *J;
        }
        phi = withDegree(r.phi, base.degree);
        phi.err = 0;
    }
    return phi;
}

// c_2^0 of Chapter Q (Q.7): N_0(h) <= c_2^0 sup_{D_out} |h| with D_out = {x : x^2 in D(c, rho_out)}.
double chapterQc20(double rhoOut) {
    const double c = 0.7, rho = 1.5, kphi = 2.2, kchi = 3.2631;
    return (kphi / (rhoOut - c) + kchi / std::pow(rhoOut - c, 1.5)) / std::sqrt(1 - rho * rho / (rhoOut * rhoOut));
}
}  // namespace

ShootingResult shootConnection(const ConnectionOrbit& guess, const ConnectionSettings& cs, const ShootingSettings& ss) {
    const auto start = std::chrono::steady_clock::now();
    const PlanarSettings& s = cs.planar;
    const int N = ss.levels, m = ss.segment;
    if (m < 1 || N % m != 0) throw std::invalid_argument("shootConnection: levels must be a multiple of segment");
    const int J = N / m;
    const Eigen::Index n = Eigen::Index(BiBall(s.degree, s.domain).size());
    std::vector<Bidisc> dom = ss.domains;
    if (dom.empty()) dom.assign(std::size_t(N) + 1, s.domain);
    if (int(dom.size()) != N + 1) throw std::invalid_argument("shootConnection: domains must have levels + 1 entries");
    const auto onLevel = [&](const BiBall& f, int k) {   // a common-bidisc map restricted to the bidisc of level k
        const Bidisc& E = dom[std::size_t(k)];
        if (E.cx == f.domain().cx && E.cy == f.domain().cy && E.rx == f.domain().rx && E.ry == f.domain().ry) return f;
        BiBall g = restrictTo(f, E, s.degree, false);
        g.err = 0;
        return g;
    };
    ShootingResult out;
    // Initial data: the single-shooting orbit wherever it is known (it is consistent level to level up to the float error of a),
    // F* itself beyond it. With N at most the orbit length the start is consistent and the end condition fixes the escape.
    int best = 0;
    for (std::size_t k = 0; k < guess.levels.size(); ++k)
        if (guess.levels[k].distanceFstar < guess.levels[std::size_t(best)].distanceFstar) best = int(k);
    const ConnectionLevel& lf = guess.levels[std::size_t(best)];
    Continuation c;
    for (int k = 0; k <= N; ++k) {
        const bool known = std::size_t(k) < guess.levels.size();
        c.t.push_back(known ? guess.levels[std::size_t(k)].t : lf.t);
        c.xi.push_back(known ? guess.levels[std::size_t(k)].xiCentre : lf.xiCentre);
    }
    std::vector<Vec> H(std::size_t(J) + 1);
    for (int j = 1; j <= J; ++j) {
        const int k = j * m;
        H[std::size_t(j)] = toVec(onLevel(std::size_t(k) < guess.maps.size() ? guess.maps[std::size_t(k)] : guess.fstar, k), s.degree);
    }
    double a = guess.a;
    const Vec vD = toVec(onLevel(guess.vDelta, 0), s.degree);
    // F* and the left eigenvector of delta_F on the bidisc of level N
    BiBall fstarN = guess.fstar;
    Vec ell = Eigen::Map<const Vec>(guess.ellF.data(), Eigen::Index(guess.ellF.size()));
    if (!(dom[std::size_t(N)].cx == s.domain.cx && dom[std::size_t(N)].rx == s.domain.rx && dom[std::size_t(N)].cy == s.domain.cy &&
          dom[std::size_t(N)].ry == s.domain.ry)) {
        PlanarSettings sN = s;
        sN.domain = dom[std::size_t(N)];
        sN.xiStart = guess.levels.back().xiCentre;
        const double tF = guess.levels.back().t;
        fstarN = planarFixedPoint(onLevel(guess.fstar, N), sN, 12, 1e-13).phi;
        const auto M = derivativeMatrix(fstarN, sN, tF);
        const Mat LT = Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>(M.m.data(), M.size, M.size).transpose();
        Eigen::EigenSolver<Mat> es(LT);
        Eigen::Index best = 0;
        for (Eigen::Index q = 1; q < es.eigenvalues().size(); ++q)
            if (std::abs(es.eigenvalues()[q]) > std::abs(es.eigenvalues()[best])) best = q;
        ell = es.eigenvectors().col(best).real();
        if (ss.log) ss.log("F* on the last bidisc: delta_F " + std::to_string(es.eigenvalues()[best].real()));
    }
    const Vec fs = toVec(fstarN, s.degree);
    const auto g0 = [&](double av) {
        BiBall phi = guess.fc + Interval(cs.eps) * guess.v2 + Interval(av) * guess.vDelta;
        phi.err = 0;
        return onLevel(phi, 0);
    };
    const Eigen::Index size = 1 + Eigen::Index(J) * n;
    // Residual (and, with A, the Jacobian) at (av, Hv); false when a level cannot be renormalized.
    const auto system = [&](double av, const std::vector<Vec>& Hv, Continuation& cv, Vec& F, Mat* A) {
        F = Vec(size);
        if (A) *A = Mat::Zero(size, size);
        int jAt = 0;
        try {
            for (int j = 1; j <= J; ++j) {
                jAt = j;
                Mat Mj;
                const BiBall from = j == 1 ? g0(av) : toMap(Hv[std::size_t(j) - 1], s, dom[std::size_t(j - 1) * std::size_t(m)]);
                const Vec end = toVec(segment(from, (j - 1) * m, m, s, dom, cv, A ? &Mj : nullptr, nullptr), s.degree);
                const Eigen::Index r0 = Eigen::Index(j - 1) * n, cj = 1 + Eigen::Index(j - 1) * n;
                F.segment(r0, n) = end - Hv[std::size_t(j)];
                if (!A) continue;
                A->block(r0, cj, n, n) = -Mat::Identity(n, n);
                if (j == 1) A->block(r0, 0, n, 1) = Mj * vD;
                else A->block(r0, cj - n, n, n) = Mj;
            }
        } catch (const std::exception& e) {
            if (ss.log) ss.log("segment " + std::to_string(jAt) + " (levels " + std::to_string((jAt - 1) * m) + " to " +
                               std::to_string(jAt * m) + "): " + e.what());
            return false;
        }
        F[size - 1] = ell.dot(Hv[std::size_t(J)] - fs);
        if (A) A->block(size - 1, 1 + Eigen::Index(J - 1) * n, 1, n) = ell.transpose();
        return F.allFinite();
    };
    // Damped Newton: halve the step until every level renormalizes and the residual decreases.
    for (int it = 0; it <= ss.iterations; ++it) {
        Vec F;
        Mat A;
        if (!system(a, H, c, F, &A)) throw std::runtime_error("shootConnection: the current orbit cannot be renormalized");
        out.residuals.push_back(F.lpNorm<1>());
        if (ss.log) ss.log("Newton " + std::to_string(it) + ": residual " + std::to_string(out.residuals.back()) + ", a " + std::to_string(a));
        if (out.residuals.back() < ss.tolerance || it == ss.iterations) break;
        const Vec d = A.partialPivLu().solve(-F);
        bool accepted = false;
        for (double step = 1; step > 1e-3 && !accepted; step *= 0.5) {
            std::vector<Vec> Ht = H;
            for (int j = 1; j <= J; ++j) Ht[std::size_t(j)] += step * d.segment(1 + Eigen::Index(j - 1) * n, n);
            Continuation ct = c;
            Vec Ft;
            if (system(a + step * d[0], Ht, ct, Ft, nullptr) && Ft.lpNorm<1>() < out.residuals.back()) {
                a += step * d[0];
                H = Ht;
                c = ct;
                accepted = true;
            }
        }
        if (ss.log) ss.log(accepted ? "  step accepted" : "  no damped step decreases the residual");
        if (!accepted) break;
    }
    out.a = a;
    if (ss.log) ss.log("orbit and level data");
    // The orbit: each segment from its node (so the maps are the computed iterates; defects are reported separately).
    out.maps.assign(std::size_t(N) + 1, BiBall());
    for (int j = 1; j <= J; ++j) {
        const BiBall from = j == 1 ? g0(a) : toMap(H[std::size_t(j) - 1], s, dom[std::size_t(j - 1) * std::size_t(m)]);
        const Vec end = toVec(segment(from, (j - 1) * m, m, s, dom, c, nullptr, &out.maps), s.degree);
        out.segmentDefect.push_back((end - H[std::size_t(j)]).lpNorm<1>());
    }
    out.maps[std::size_t(N)] = toMap(H[std::size_t(J)], s, dom[std::size_t(N)]);
    out.endCondition = ell.dot(H[std::size_t(J)] - fs);
    for (int k = 0; k <= N; ++k) {
        PlanarSettings sk = s;
        sk.domain = dom[std::size_t(std::min(k + 1, N))];
        sk.xiStart = c.xi[std::size_t(k)];
        out.levels.push_back(describeLevel(out.maps[std::size_t(k)], sk, onLevel(guess.fc, k), onLevel(guess.fstar, k), c.t[std::size_t(k)]));
    }
    if (ss.log) ss.log("outer diagnostics");
    // Outer diagnostics: one step of R onto the bidisc |x|, |y| <= r_out.
    const double ro = ss.outerRadius;
    out.c20 = chapterQc20(ro * ro - 0.7);
    PlanarSettings so = s;
    so.domain = Bidisc{0, 0, ro, ro};
    so.degree = ss.outerDegree;
    const auto outerOf = [&](const BiBall& phi, int k, double* ratio) {
        PlanarSettings sk = so;
        sk.xiStart = c.xi[std::size_t(k)];
        const auto r = renormalize(phi, sk, false, c.t[std::size_t(k)]);
        try {
            const RenormalizationDerivative D(phi, r);
            *ratio = 0;
            for (double x : D.ratios()) *ratio = std::max(*ratio, x);
        } catch (const std::exception&) {
            *ratio = INFINITY;
        }
        return r.phi;
    };
    double ratioF = 0;
    BiBall gOut;
    try { gOut = outerOf(guess.fstar, N, &ratioF); } catch (const std::exception&) { return out; }
    for (int k = std::max(0, N - ss.outerLevels); k < N; ++k) {
        OuterDiagnostic d;
        d.level = k + 1;
        try {
            const BiBall f = outerOf(out.maps[std::size_t(k)], k, &d.ratioMax);
            double sup = 0, jac = 0;
            for (int i = 0; i <= f.degree(); ++i) {
                sup += std::abs(f.coefficient(i, 0) - gOut.coefficient(i, 0)) * std::pow(ro, i);
                for (int j = 1; i + j <= f.degree(); ++j) jac += j * std::abs(f.coefficient(i, j)) * std::pow(ro, i + j - 1);
            }
            d.supDistance = sup;
            d.normNBound = out.cM * out.c20 * sup;
            d.jacobian = jac;
        } catch (const std::exception&) {
        }
        out.outer.push_back(d);
    }
    out.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    return out;
}

}  // namespace dynsyslab::core::connection
