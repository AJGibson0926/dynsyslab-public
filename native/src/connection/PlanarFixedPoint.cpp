// Newton's method for fixed points of planar renormalization and the spectrum of its derivative
// (core/connection/PlanarFixedPoint.hpp; references there; docs/architecture/GLOBAL_CONNECTION.md).
#include <dynsyslab/core/connection/PlanarFixedPoint.hpp>

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core::connection {

std::vector<double> scaledCoefficients(const BiBall& f) {
    std::vector<double> v(f.size());
    for (int i = 0; i <= f.degree(); ++i)
        for (int j = 0; j <= f.degree() - i; ++j) v[f.index(i, j)] = f.coefficient(i, j) * f.weight(i, j);
    return v;
}
BiBall fromScaled(const std::vector<double>& v, int degree, Bidisc domain) {
    BiBall f(degree, domain);
    if (v.size() != f.size()) throw std::invalid_argument("fromScaled: wrong length");
    for (int i = 0; i <= degree; ++i)
        for (int j = 0; j <= degree - i; ++j) f.coefficient(i, j) = v[f.index(i, j)] / f.weight(i, j);
    return f;
}

DerivativeMatrix derivativeMatrix(const BiBall& phi, const PlanarSettings& s, double tGuess) {
    const Renormalized r = renormalize(phi, s, false, tGuess);
    const RenormalizationDerivative D(phi, r, false);
    const BiBall shape(s.degree, s.domain);
    DerivativeMatrix M;
    M.size = int(shape.size());
    M.n = r.n;
    M.m.assign(std::size_t(M.size) * std::size_t(M.size), 0.0);
    for (int i = 0; i <= s.degree; ++i)
        for (int j = 0; j <= s.degree - i; ++j) {
            if (i + j > phi.degree()) continue;
            const BiBall col = D.applyMonomial(i, j);
            const double w = phi.weight(i, j);
            const auto sc = scaledCoefficients(withDegree(col, s.degree));
            const std::size_t k = shape.index(i, j);
            for (std::size_t l = 0; l < sc.size(); ++l) M.m[l * std::size_t(M.size) + k] = sc[l] / w;
        }
    return M;
}

PlanarFixedPoint planarFixedPoint(const BiBall& phi0, const PlanarSettings& s, int maxIterations, double tolerance) {
    PlanarFixedPoint out;
    BiBall phi = withDegree(phi0, s.degree);
    phi.err = 0;
    double t = 0;
    for (int it = 0; it < maxIterations; ++it) {
        const Renormalized r = renormalize(phi, s, false, t);
        t = r.n.t.mid();
        const auto a = scaledCoefficients(phi), b = scaledCoefficients(withDegree(r.phi, s.degree));
        Eigen::VectorXd F(Eigen::Index(a.size()));
        for (std::size_t k = 0; k < a.size(); ++k) F[Eigen::Index(k)] = b[k] - a[k];
        out.residual = F.lpNorm<1>();
        out.iterations = it;
        out.n = r.n;
        if (out.residual < tolerance) break;
        const auto M = derivativeMatrix(phi, s, t);
        Eigen::MatrixXd J = Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>(M.m.data(), M.size, M.size);
        J -= Eigen::MatrixXd::Identity(M.size, M.size);
        const Eigen::VectorXd d = J.partialPivLu().solve(-F);
        std::vector<double> v(a);
        for (std::size_t k = 0; k < v.size(); ++k) v[k] += d[Eigen::Index(k)];
        phi = fromScaled(v, s.degree, s.domain);
    }
    out.phi = phi;
    return out;
}

std::vector<PlanarEigen> planarSpectrum(const BiBall& phi, const PlanarSettings& s, int count, double tGuess) {
    const auto M = derivativeMatrix(phi, s, tGuess);
    const Eigen::MatrixXd J = Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>(M.m.data(), M.size, M.size);
    Eigen::EigenSolver<Eigen::MatrixXd> es(J);
    std::vector<Eigen::Index> order(std::size_t(M.size));
    for (Eigen::Index k = 0; k < M.size; ++k) order[std::size_t(k)] = k;
    std::sort(order.begin(), order.end(), [&](Eigen::Index a, Eigen::Index b) { return std::abs(es.eigenvalues()[a]) > std::abs(es.eigenvalues()[b]); });
    std::vector<PlanarEigen> out;
    for (int k = 0; k < count && k < M.size; ++k) {
        const auto idx = order[std::size_t(k)];
        std::vector<double> v(std::size_t(M.size));
        double norm = 0;
        for (Eigen::Index l = 0; l < M.size; ++l) { v[std::size_t(l)] = es.eigenvectors()(l, idx).real(); norm += std::abs(v[std::size_t(l)]); }
        if (norm > 0) for (auto& x : v) x /= norm;
        out.push_back({es.eigenvalues()[idx], fromScaled(v, s.degree, s.domain)});
    }
    return out;
}

}  // namespace dynsyslab::core::connection
