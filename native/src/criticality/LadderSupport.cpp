// Helpers of the criticality ladder (LadderInternal.hpp; references there).
#include "LadderInternal.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace dynsyslab::core::criticality {

LadderSettings defaultSettings(int z) {
    LadderSettings s;
    if (z == 4) { s.c = 0.575; s.rho = 0.765; s.terms = 40; }
    if (z == 6) { s.c = 0.525; s.rho = 0.575; s.terms = 64; }
    return s;
}

namespace detail {
namespace {
using certify::Ball;
using certify::Interval;
using certify::addUp;
using certify::mulUp;
using certify::up;

double polyAt(const std::vector<double>& c, double u) { double v = 0; for (std::size_t j = c.size(); j-- > 0;) v = v * u + c[j]; return v; }

// Gaussian elimination with partial pivoting (small dense systems of the collocation).
std::vector<double> solveDense(std::vector<std::vector<double>> a, std::vector<double> b) {
    const std::size_t n = b.size();
    for (std::size_t i = 0; i < n; ++i) {
        std::size_t p = i;
        for (std::size_t k = i; k < n; ++k) if (std::abs(a[k][i]) > std::abs(a[p][i])) p = k;
        std::swap(a[i], a[p]); std::swap(b[i], b[p]);
        if (a[i][i] == 0) throw std::runtime_error("collocation: singular Jacobian");
        for (std::size_t k = i + 1; k < n; ++k) {
            const double f = a[k][i] / a[i][i];
            for (std::size_t j = i; j < n; ++j) a[k][j] -= f * a[i][j];
            b[k] -= f * b[i];
        }
    }
    for (std::size_t i = n; i-- > 0;) { for (std::size_t j = i + 1; j < n; ++j) b[i] -= a[i][j] * b[j]; b[i] /= a[i][i]; }
    return b;
}
}  // namespace

certify::Setup setupOf(int z, const LadderSettings& s) {
    certify::Setup out = certify::defaultSetup(s.terms);
    out.A.D.rho = s.rho;
    out.A.D.length = s.terms + 1;
    out.k.c = s.c;
    out.k.power = z;
    return out;
}

std::vector<double> collocationSeed(int z, int degree) {
    if (z < 2 || z % 2) throw std::invalid_argument("criticality ladder: z must be even and >= 2");
    // Continuation in the degree from Phi = 1 - a u (a direct start at full degree diverges for z >= 4).
    std::vector<double> c{1.0, z == 2 ? -1.5 : -1.8};
    for (int d = 1; d <= degree; ++d) {
        const int n = d;
        c.resize(std::size_t(d) + 1, 0.0);
        std::vector<double> u(static_cast<std::size_t>(n));
        for (int i = 0; i < n; ++i) u[std::size_t(i)] = 0.5 * (1 + std::cos(3.14159265358979323846 * (2 * i + 1) / (2.0 * n)));
        const auto residual = [&](const std::vector<double>& cc) {
            std::vector<double> F(static_cast<std::size_t>(n));
            const double alpha = 1 / polyAt(cc, 1), shrink = std::pow(alpha, -z);
            for (int i = 0; i < n; ++i) {
                const double ui = u[std::size_t(i)];
                F[std::size_t(i)] = polyAt(cc, ui) - alpha * polyAt(cc, std::pow(polyAt(cc, ui * shrink), z));
            }
            return F;
        };
        for (int it = 0; it < 80; ++it) {
            const auto F = residual(c);
            double norm = 0; for (double v : F) norm = std::max(norm, std::abs(v));
            if (!(norm >= 1e-15)) break;
            std::vector<std::vector<double>> J(static_cast<std::size_t>(n), std::vector<double>(static_cast<std::size_t>(n)));
            for (int k = 0; k < n; ++k) {
                auto cp = c; const double h = 1e-7;
                cp[std::size_t(1 + k)] += h;
                const auto Fp = residual(cp);
                for (int i = 0; i < n; ++i) J[std::size_t(i)][std::size_t(k)] = (Fp[std::size_t(i)] - F[std::size_t(i)]) / h;
            }
            const auto step = solveDense(J, std::vector<double>(F.begin(), F.end()));
            double lam = 1;
            bool moved = false;
            for (int tries = 0; tries < 30 && !moved; ++tries, lam *= 0.5) {   // damped: the first step that lowers the residual
                auto cn = c; for (int k = 0; k < n; ++k) cn[std::size_t(1 + k)] -= lam * step[std::size_t(k)];
                const auto Fn = residual(cn);
                double nn = 0; for (double v : Fn) nn = std::max(nn, std::abs(v));
                if (std::isfinite(nn) && nn < norm) { c = cn; moved = true; }
            }
            if (!moved) break;
        }
    }
    return c;
}

std::vector<DD> phiFromPsi(const std::vector<double>& Phi, double c, std::size_t L) {
    std::vector<DD> p(Phi.size() > 1 ? Phi.size() - 1 : 1, DD(0));
    for (std::size_t n = 0; n + 1 < Phi.size(); ++n) p[n] = DD(Phi[n + 1]);
    std::vector<DD> out(L, DD(0));
    for (std::size_t k = 0; k < L; ++k) {
        DD sum(0);
        for (std::size_t n = k; n < p.size(); ++n) {
            DD b(1); for (std::size_t i = 0; i < k; ++i) b = b * DD(double(n - i)) / DD(double(i + 1));
            DD q(1); for (std::size_t i = 0; i < n - k; ++i) q = q * DD(c);
            sum = sum + p[n] * b * q;
        }
        out[k] = sum;
    }
    return out;
}

Interval taylorAt(const certify::Setup& s, const Ball& phi, double u0, int m) {
    // sum_k phi_k C(k, m) w0^(k - m), w0 = u0 - c; error ball: |E^(m)(w0)| / m! <= err binomialSup(m, |w0| / rho) / rho^m.
    const Interval w0 = Interval(u0) - Interval(s.k.c);
    Interval sum(0);
    for (std::size_t k = std::size_t(m); k < phi.a.size(); ++k) {
        Interval b(1); for (int i = 0; i < m; ++i) b = b * Interval(double(k - std::size_t(i))) / Interval(double(i + 1));
        Interval q(1); for (std::size_t i = 0; i < k - std::size_t(m); ++i) q = q * w0;
        sum += phi.a[k] * b * q;
    }
    const double e = up(phi.err * certify::binomialSup(m, w0.mag() / s.A.D.rho) / numerics::roundDown(std::pow(s.A.D.rho, m)));
    return sum + Interval(DD(0), e);
}

connection::OperatorEnclosure enclosureOf(const certify::Setup& s, const certify::Operator& B) {
    // As in UniversalSpectrum.cpp (C1 stream): column k of DR in the unit vectors w^k / rho^k, the double midpoints with
    // their distance to the double-double centres in eps, and the high-mode bound as the tail column.
    const int n = int(s.L);
    connection::OperatorEnclosure L;
    L.n = n;
    L.centre.assign(std::size_t(n) * std::size_t(n), 0.0);
    L.eps.assign(std::size_t(n), 0.0);
    double norm = 0;
    for (int k = 0; k < n; ++k) {
        const auto& col = B.column[std::size_t(k)];
        const double wk = s.A.D.weightLow(std::size_t(k));
        double e = col.err, mass = 0;
        for (std::size_t i = 0; i < col.a.size() && i < std::size_t(n); ++i) {
            const double wi = s.A.D.weight(i);
            const double m = col.a[i].mid();
            e = addUp(e, mulUp(addUp(col.a[i].r, mulUp(2.3e-16, std::abs(m))), wi));
            const double c = m * wi / wk;
            L.centre[std::size_t(k) * std::size_t(n) + i] = c;
            mass = addUp(mass, std::abs(c));
        }
        L.eps[std::size_t(k)] = addUp(up(e / wk), mulUp(8 * 2.3e-16, mass));
        norm = std::max(norm, addUp(mass, L.eps[std::size_t(k)]));
    }
    L.tail.assign(std::size_t(n), 0.0);
    L.tailErr = B.tail;
    L.norm = std::max(norm, B.tail);
    return L;
}

FloatSpectrum floatSpectrum(const std::vector<std::vector<double>>& rows) {
    const Eigen::Index n = Eigen::Index(rows.size());
    Eigen::MatrixXd M(n, n);
    for (Eigen::Index i = 0; i < n; ++i) for (Eigen::Index j = 0; j < n; ++j) M(i, j) = rows[std::size_t(i)][std::size_t(j)];
    Eigen::EigenSolver<Eigen::MatrixXd> es(M);
    std::vector<Eigen::Index> order(static_cast<std::size_t>(n));
    std::iota(order.begin(), order.end(), Eigen::Index(0));
    std::sort(order.begin(), order.end(), [&](Eigen::Index a, Eigen::Index b) { return std::abs(es.eigenvalues()[a]) > std::abs(es.eigenvalues()[b]); });
    FloatSpectrum out;
    for (const auto k : order) {
        const auto mu = es.eigenvalues()[k];
        out.re.push_back(mu.real());
        out.im.push_back(mu.imag());
        std::vector<double> v;
        if (std::abs(mu.imag()) <= 1e-12 * (1 + std::abs(mu))) {
            v.resize(static_cast<std::size_t>(n));
            for (Eigen::Index i = 0; i < n; ++i) v[std::size_t(i)] = es.eigenvectors()(i, k).real();
        }
        out.vectors.push_back(std::move(v));
    }
    return out;
}

std::vector<double> leastSquares(const std::vector<std::vector<double>>& rows, const std::vector<double>& b) {
    const Eigen::Index m = Eigen::Index(rows.size()), n = rows.empty() ? 0 : Eigen::Index(rows[0].size());
    Eigen::MatrixXd A(m, n);
    Eigen::VectorXd y(m);
    for (Eigen::Index i = 0; i < m; ++i) { for (Eigen::Index j = 0; j < n; ++j) A(i, j) = rows[std::size_t(i)][std::size_t(j)]; y[i] = b[std::size_t(i)]; }
    const Eigen::VectorXd x = A.colPivHouseholderQr().solve(y);
    return std::vector<double>(x.data(), x.data() + x.size());
}

Enclosure toEnclosure(const Interval& x) { return {x.lower(), x.upper(), certify::decimal(x, 20)}; }

}  // namespace detail
}  // namespace dynsyslab::core::criticality
