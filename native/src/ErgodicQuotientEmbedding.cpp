// Diffusion map of the ergodic quotient (ErgodicQuotientEmbedding.hpp; Coifman & Lafon 2006; Budisic & Mezic 2012).
#include <dynsyslab/core/ErgodicQuotientEmbedding.hpp>

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {

DiffusionMap diffusionMap(const std::vector<double>& distances, std::size_t n, const DiffusionMapSettings& settings) {
    if (n < 2 || distances.size() != n * n) throw std::invalid_argument("diffusion map: an n x n distance matrix with n >= 2 is needed");
    for (const double d : distances) if (!std::isfinite(d) || d < 0) throw std::invalid_argument("diffusion map: distances must be finite and non-negative");
    DiffusionMap result;
    double h = settings.bandwidth;
    if (!(h > 0)) {
        const std::size_t k = std::clamp<std::size_t>(settings.neighbours, 1, n - 1);
        double largest = 0;
        std::vector<double> row(n);
        for (std::size_t i = 0; i < n; ++i) {
            std::copy(distances.begin() + long(i * n), distances.begin() + long((i + 1) * n), row.begin());
            row[i] = -1;   // not its own neighbour
            std::nth_element(row.begin(), row.begin() + long(k), row.end());
            largest = std::max(largest, row[k]);
        }
        h = std::max(largest * largest / 4.0, 1e-300);
    }
    result.bandwidth = h;
    Eigen::MatrixXd A(n, n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            const double d = 0.5 * (distances[i * n + j] + distances[j * n + i]);
            A(long(i), long(j)) = std::exp(-d * d / (4.0 * h));
        }
    const Eigen::VectorXd p = A.rowwise().sum();
    const Eigen::MatrixXd B = p.cwiseInverse().asDiagonal() * A * p.cwiseInverse().asDiagonal();
    const Eigen::VectorXd degree = B.rowwise().sum();
    const Eigen::VectorXd root = degree.cwiseSqrt().cwiseInverse();
    const Eigen::MatrixXd S = root.asDiagonal() * B * root.asDiagonal();
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(S);
    if (solver.info() != Eigen::Success) throw std::runtime_error("diffusion map: eigensolver failed");
    // Eigenvalues ascending: the last is lambda_0 = 1.
    const Eigen::VectorXd v0 = solver.eigenvectors().col(long(n - 1));
    const std::size_t count = std::min(settings.coordinates, n - 1);
    result.coordinates.assign(n, std::vector<double>(count));
    for (std::size_t k = 0; k < count; ++k) {
        const long column = long(n - 2 - k);
        const double lambda = solver.eigenvalues()(column);
        result.eigenvalues.push_back(lambda);
        Eigen::VectorXd chi = solver.eigenvectors().col(column).cwiseQuotient(v0);
        // Deterministic sign: the entry of largest modulus is positive.
        Eigen::Index at = 0;
        chi.cwiseAbs().maxCoeff(&at);
        if (chi(at) < 0) chi = -chi;
        for (std::size_t i = 0; i < n; ++i) result.coordinates[i][k] = lambda * chi(long(i));
    }
    return result;
}

}  // namespace dynsyslab::core
