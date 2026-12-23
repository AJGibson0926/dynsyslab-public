// Design of the family certificate (core/CertificateDesign.hpp): the head of f - g by least squares, the polynomial P in the
// amplitude parameter, the level and the interval J. Floating point only; port of research/pendulum-atlas/runs/famcert/
// {design,designP,fitP,famlib}.py. Householder least squares: Golub & Van Loan, Matrix Computations (2013), section 5.3.
// The target g is the Feigenbaum fixed point (Lanford 1982), extended by g(x) = alpha g(g(x / alpha)).
#include <dynsyslab/core/CertificateDesign.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using C = std::complex<double>;
}

C feigenbaumG(const FeigenbaumG& g, C x) {
    const double alpha = g.alpha.mid();
    const auto psi = [&](C z) {
        const C w = z - g.c;
        C r = 0;
        for (std::size_t k = g.q.size(); k-- > 0;) r = r * w + g.q[k].mid();
        return r;
    };
    const C inner = psi(x * x / (alpha * alpha));
    return alpha * psi(inner * inner);
}

std::vector<double> leastSquares(std::vector<double> A, std::size_t rows, std::size_t cols, std::vector<double> b) {
    if (rows < cols) throw std::invalid_argument("least squares: fewer samples than unknowns");
    for (std::size_t j = 0; j < cols; ++j) {   // Householder reflections, applied to b as they are formed
        double norm = 0;
        for (std::size_t i = j; i < rows; ++i) norm += A[i * cols + j] * A[i * cols + j];
        norm = std::sqrt(norm);
        if (norm == 0) continue;
        const double alpha = A[j * cols + j] > 0 ? -norm : norm;
        std::vector<double> v(rows - j);
        for (std::size_t i = j; i < rows; ++i) v[i - j] = A[i * cols + j];
        v[0] -= alpha;
        double vv = 0;
        for (double x : v) vv += x * x;
        if (vv == 0) continue;
        for (std::size_t k = j; k < cols; ++k) {
            double d = 0;
            for (std::size_t i = j; i < rows; ++i) d += v[i - j] * A[i * cols + k];
            d = 2 * d / vv;
            for (std::size_t i = j; i < rows; ++i) A[i * cols + k] -= d * v[i - j];
        }
        double d = 0;
        for (std::size_t i = j; i < rows; ++i) d += v[i - j] * b[i];
        d = 2 * d / vv;
        for (std::size_t i = j; i < rows; ++i) b[i] -= d * v[i - j];
    }
    std::vector<double> x(cols, 0.0);
    for (std::size_t j = cols; j-- > 0;) {
        double s = b[j];
        for (std::size_t k = j + 1; k < cols; ++k) s -= A[j * cols + k] * x[k];
        x[j] = A[j * cols + j] != 0 ? s / A[j * cols + j] : 0;
    }
    return x;
}

HeadSamples sampleHead(const ChartOracle& o, double gamma, const std::vector<C>& samples, double guess) {
    HeadSamples out;
    out.critical = designCritical(o, gamma, guess);
    out.values = o.extrapolated(samples, gamma, 0);
    return out;
}

HeadFit designHead(const ChartOracle& o, double gamma, const std::vector<C>& samples, const std::vector<double>& h, std::size_t L,
                   double guess, double c, double rhoOut) {
    return fitHead(sampleHead(o, gamma, samples, guess), h, L, c, rhoOut);
}

HeadResiduals headResiduals(const HeadSamples& hs, const std::vector<double>& h) {
    const auto& v = hs.values;
    const double cc = hs.critical.c, vv = hs.critical.v;
    const auto H = [&](C x) {
        const C t = (x - cc) / (vv - cc);
        C poly = 0;
        for (std::size_t k = h.size(); k-- > 0;) poly = poly * t + h[k];
        return t + t * (t - 1.0) * poly;
    };
    const auto g = certifiedFeigenbaumG();
    HeadResiduals out;
    for (std::size_t i = 0; i < v.x.size(); ++i) {
        const C x = H(v.x[i]), r = H(v.f2[i]) - feigenbaumG(g, x);
        if (!std::isfinite(std::abs(r))) continue;
        out.x.push_back(x); out.r.push_back(r);
        out.x.push_back(std::conj(x)); out.r.push_back(std::conj(r));   // real gamma: the frame is real
    }
    return out;
}

HeadFit fitHead(const HeadSamples& hs, const std::vector<double>& h, std::size_t L, double c, double rhoOut) {
    HeadFit out;
    out.critical = hs.critical;
    const auto all = headResiduals(hs, h);
    std::vector<C> xs, rs;
    for (std::size_t i = 0; i < all.x.size(); ++i)
        if (std::abs(all.x[i] * all.x[i] - c) <= rhoOut) { xs.push_back(all.x[i]); rs.push_back(all.r[i]); }
    const std::size_t n = xs.size(), cols = 2 * L;
    if (n < cols) throw std::runtime_error("design: too few samples inside D_out for the head fit");
    std::vector<double> A(2 * n * cols), b(2 * n);
    for (std::size_t i = 0; i < n; ++i) {
        const C x = xs[i], w = x * x - c, r = rs[i];
        C pw = 1;
        for (std::size_t k = 0; k < L; ++k) {
            const double scale = std::pow(1.5, -double(k));   // rho^k column scaling
            const C a2 = x * x * pw * scale, a3 = x * x * x * pw * scale;
            A[(2 * i) * cols + k] = a2.real(); A[(2 * i + 1) * cols + k] = a2.imag();
            A[(2 * i) * cols + L + k] = a3.real(); A[(2 * i + 1) * cols + L + k] = a3.imag();
            pw *= w;
        }
        b[2 * i] = r.real(); b[2 * i + 1] = r.imag();
    }
    auto sol = leastSquares(A, 2 * n, cols, b);
    for (std::size_t k = 0; k < cols; ++k) sol[k] *= std::pow(1.5, -double(k % L));
    out.head = sol;
    out.samples = int(n);
    for (std::size_t i = 0; i < n; ++i) {
        const C x = xs[i], w = x * x - c;
        C fit = 0, pw = 1;
        for (std::size_t k = 0; k < L; ++k) { fit += (sol[k] * x * x + sol[L + k] * x * x * x) * pw; pw *= w; }
        out.residual = std::max(out.residual, std::abs(rs[i] - fit));
    }
    return out;
}

std::vector<std::vector<double>> fitInParameter(const std::vector<double>& ps, const std::vector<std::vector<double>>& values, int degree) {
    const std::size_t m = ps.size(), d = std::size_t(degree) + 1;
    if (m < d || values.size() != m) throw std::invalid_argument("design: too few parameter points for the fit");
    std::vector<std::vector<double>> rows(d, std::vector<double>(values.front().size(), 0.0));
    for (std::size_t col = 0; col < values.front().size(); ++col) {
        std::vector<double> A(m * d), b(m);
        for (std::size_t i = 0; i < m; ++i) {
            double pw = 1;
            for (std::size_t l = 0; l < d; ++l) { A[i * d + l] = pw; pw *= ps[i]; }
            b[i] = values[i][col];
        }
        const auto x = leastSquares(A, m, d, b);
        for (std::size_t l = 0; l < d; ++l) rows[l][col] = x[l];
    }
    return rows;
}

LevelChoice chooseLevel(const std::vector<LevelCandidate>& levels, double c2sharp, double r1, double b0) {
    LevelChoice out;
    out.reason = "no level has Jacobian <= b0 and c2sharp * distance <= r1";
    std::vector<LevelCandidate> sorted = levels;
    std::sort(sorted.begin(), sorted.end(), [](const auto& a, const auto& b) { return a.level < b.level; });
    for (const auto& l : sorted)
        if (l.jacobian <= b0 && c2sharp * l.distance <= r1) {
            out.level = l.level;
            out.reason = "smallest level with Jacobian " + std::to_string(l.jacobian) + " <= b0 and c2sharp * distance " +
                         std::to_string(c2sharp * l.distance) + " <= r1";
            return out;
        }
    return out;
}

IntervalProposal proposeInterval(const AdaptedNorm& n, const HeadPolynomial& P, double delta, double R) {
    IntervalProposal best;
    best.note = "no interval satisfies items 1 to 3 at this defect";
    const double eta1 = n.c2sharp * delta;   // item 2 (|u_r| + N(w_r)); item 1 uses each part (Chapter Q, section Q.11)
    const double etaU = n.c2sharpU > 0 ? n.c2sharpU * delta : eta1, etaW = n.c2sharpW > 0 ? n.c2sharpW * delta : eta1;
    const double ru = n.ru > 0 ? n.ru : n.r1;   // anisotropic box (Chapter Q, section Q.12); Lemma S slope if certified
    const double kappa = std::max(n.r1 / ru, n.graphSlope > 0 ? 1 / n.graphSlope : 0.0);
    double bestScore = -std::numeric_limits<double>::infinity();
    for (int i = 1; i < 400; ++i) {
        const double a = i / 400.0;
        double supU = 0, supW = 0, duLow = std::numeric_limits<double>::infinity(), duHigh = 0, dwSup = 0;
        for (int k = 0; k < 8; ++k) {
            const double p0 = -a + 2 * a * k / 8, p1 = -a + 2 * a * (k + 1) / 8;
            const auto co = headCoordinates(n, P, p0, p1), dc = headDerivativeCoordinates(n, P, p0, p1);
            supU = std::max({supU, std::abs(co.u.lo), std::abs(co.u.hi)});
            supW = std::max(supW, co.w);
            duLow = std::min({duLow, std::abs(dc.u.lo), std::abs(dc.u.hi)});
            duHigh = std::max({duHigh, std::abs(dc.u.lo), std::abs(dc.u.hi)});
            dwSup = std::max(dwSup, dc.w);
        }
        const auto lo = headCoordinates(n, P, -a, -a), hi = headCoordinates(n, P, a, a);
        const double s = supW / kappa + std::min(eta1, etaU + etaW / kappa);   // |u_r| + |h(s)|, |h(s)| <= ||s|| / kappa
        const double m1 = std::min((ru - (supU + etaU)) / ru, (n.r1 - (supW + etaW)) / n.r1);
        const double m2 = (std::min(std::abs(lo.u.mid()), std::abs(hi.u.mid())) - s) / ru * (lo.u.mid() * hi.u.mid() < 0 ? 1 : -1);
        const double cauchy = std::min(n.c2sharp, (n.c2sharpU > 0 ? n.c2sharpU : n.c2sharp) + (n.c2sharpW > 0 ? n.c2sharpW : n.c2sharp) / kappa) * delta / (1 - a);
        const double l3 = duLow - dwSup / kappa - cauchy;
        const double score = std::min({m1, m2, l3 / std::max(duLow, 1e-300)});
        if (score > bestScore) {
            bestScore = score;
            best = IntervalProposal{a, m1, m2, l3 / R, (duHigh + dwSup / kappa + cauchy) / R, score > 0, ""};
        }
    }
    best.note = best.feasible ? "a maximizes the smallest relative margin of items 1 to 3 (design values)"
                              : "infeasible: lower the defect (finer pieces) or change R";
    return best;
}

// h of the chart (lever 3 of research/theory-compendium/LEVERS-AND-OVERVIEW.md). The level frames' conjugacy lives on
// the 1-D reduction along W^u, the chart's on its line y = 0 in the tilted frame. Composing the chart with h, h(0) = 0,
// h(1) = 1, keeps the normalized Henon-like form (Feigenbaum 1979; Chapter Q, Q.8), and the slowest stable direction of
// renormalization in an affine chart is such a coordinate change (eigenvalue 1 / alpha = -0.40). So h is chosen to minimize
// N(w), the part of f - g outside the unstable direction in the adapted norm, which items 1 and 2 must keep below r1,
// rather than a sup distance. Nelder-Mead (Nelder & Mead 1965) on all given coefficients (two at least).
std::vector<double> fitChartConjugacy(const HeadSamples& hs, std::vector<double> h, const AdaptedNorm& n, std::size_t L, double* w) {
    if (h.size() < 2) h.resize(2, 0.0);
    const std::size_t d = h.size();
    const auto objective = [&](const std::vector<double>& t) {
        try {
            HeadPolynomial P; P.L = L; P.coefficient = {fitHead(hs, t, L).head};
            return headCoordinates(n, P, 0, 0).w;
        } catch (const std::exception&) { return std::numeric_limits<double>::infinity(); }
    };
    std::vector<std::vector<double>> x(d + 1, h);
    std::vector<double> f(d + 1);
    for (std::size_t i = 0; i < d; ++i) x[i + 1][i] += std::max(1e-5 * std::pow(0.1, double(i)), 0.1 * std::abs(h[i]));
    for (std::size_t i = 0; i <= d; ++i) f[i] = objective(x[i]);
    const auto along = [&](const std::vector<double>& m, const std::vector<double>& worst, double t) {
        std::vector<double> r(d);
        for (std::size_t k = 0; k < d; ++k) r[k] = m[k] + t * (worst[k] - m[k]);
        return r;
    };
    for (int it = 0; it < 150 * int(d); ++it) {
        std::vector<std::size_t> o(d + 1);
        for (std::size_t i = 0; i <= d; ++i) o[i] = i;
        std::sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return f[a] < f[b]; });
        const std::size_t best = o[0], worst = o[d], second = o[d - 1];
        std::vector<double> m(d, 0.0);
        for (std::size_t i = 0; i < d; ++i) for (std::size_t k = 0; k < d; ++k) m[k] += x[o[i]][k] / double(d);
        const auto r = along(m, x[worst], -1);
        const double fr = objective(r);
        if (fr < f[best]) {
            const auto e = along(m, x[worst], -2);
            const double fe = objective(e);
            if (fe < fr) { x[worst] = e; f[worst] = fe; } else { x[worst] = r; f[worst] = fr; }
        } else if (fr < f[second]) { x[worst] = r; f[worst] = fr; }
        else {
            const auto k = along(m, x[worst], 0.5);
            const double fk = objective(k);
            if (fk < f[worst]) { x[worst] = k; f[worst] = fk; }
            else for (std::size_t i = 0; i <= d; ++i) if (i != best) {
                for (std::size_t q = 0; q < d; ++q) x[i][q] = (x[i][q] + x[best][q]) / 2;
                f[i] = objective(x[i]);
            }
        }
    }
    const std::size_t b = std::size_t(std::min_element(f.begin(), f.end()) - f.begin());
    if (w) *w = f[b];
    return x[b];
}

}  // namespace dynsyslab::core
