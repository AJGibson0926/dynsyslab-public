// Spectral discretizations of the transfer operator (core/TransferOperator.hpp; docs/architecture/TRANSFER_OPERATORS.md).
//
//  - Chebyshev collocation on an interval: L f(x_i) = sum_{T y = x_i} f(y)/|T'(y)| at the Chebyshev points, expanded back
//    on T_0 .. T_{N-1}. For an analytic expanding map with full branches the matrix converges to L on spaces of functions
//    analytic on a Bernstein ellipse, eigenvalues exponentially fast (Bandtlow & Jenkinson 2008, Adv. Math. 218:902;
//    Wormell 2019, Numer. Math. 142:421). On polynomials it is exact: the doubling map gives 2^-k to rounding.
//  - Fourier Galerkin on the circle and the torus: L_{mn} = conj <e_n, e_m o T> by the trapezoidal rule (exponentially
//    accurate for analytic maps). Truncation to |n| <= K is the orthogonal projection in every space whose weights depend
//    on n alone (L^2, H^s, the Hardy space of an annulus, the anisotropic spaces of Slipantschuk, Bandtlow & Just 2017), so
//    the square matrix is the same in all of them and its eigenvalues converge to the resonances where L is compact
//    (Slipantschuk, Bandtlow & Just 2020, Commun. Nonlinear Sci. Numer. Simul. 84:105179). The space shows in the residual
//    ||(L - z) v|| of the rectangular matrix |m| <= 2K in that space's weighted norm, and in its pseudospectrum, the
//    smallest singular value over the truncation: the Galerkin analogue of ResDMD's residual (Colbrook & Townsend 2024,
//    Comm. Pure Appl. Math. 77:221), here with exact quadrature instead of snapshots.
#include <dynsyslab/core/TransferOperator.hpp>

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core::transfer_detail {
namespace {
using cplx = std::complex<double>;
constexpr double kPi = 3.141592653589793238462643383279502884;
double frac(double x) { return x - std::floor(x); }

// ---------------------------------------------------------------- Chebyshev collocation
std::vector<cplx> chebyshevMatrix(const TransferMap& map, std::size_t n) {
    const double mid = 0.5 * (map.lower + map.upper), half = 0.5 * (map.upper - map.lower);
    std::vector<double> t(n);
    for (std::size_t i = 0; i < n; ++i) t[i] = std::cos(kPi * (double(i) + 0.5) / double(n));
    // values[i][j] = (L T_j)(x_i)
    std::vector<double> values(n * n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
        for (const auto& [y, w] : preimages(map, mid + half * t[i])) {
            const double angle = std::acos(std::clamp((y - mid) / half, -1.0, 1.0));
            for (std::size_t j = 0; j < n; ++j) values[i * n + j] += w * std::cos(double(j) * angle);
        }
    // coefficient c_k of g from its values: (2 - delta_k0)/n sum_i g(x_i) T_k(t_i), T_k(t_i) = cos(k pi (i + 1/2)/n)
    std::vector<cplx> matrix(n * n);
    for (std::size_t k = 0; k < n; ++k)
        for (std::size_t j = 0; j < n; ++j) {
            double c = 0;
            for (std::size_t i = 0; i < n; ++i) c += values[i * n + j] * std::cos(kPi * double(k) * (double(i) + 0.5) / double(n));
            matrix[k * n + j] = (k == 0 ? 1.0 : 2.0) / double(n) * c;
        }
    return matrix;
}

// ---------------------------------------------------------------- Fourier Galerkin
struct IndexSet {
    std::size_t dimension{1};
    int cut{};
    std::vector<std::array<int, 2>> modes;   // n (second entry 0 in 1-D)
    std::size_t position(const std::array<int, 2>& n) const {
        const auto side = std::size_t(2 * cut + 1);
        return dimension == 1 ? std::size_t(n[0] + cut) : std::size_t(n[0] + cut) * side + std::size_t(n[1] + cut);
    }
};
IndexSet indexSet(std::size_t dimension, int cut) {
    IndexSet s{dimension, cut, {}};
    for (int a = -cut; a <= cut; ++a) {
        if (dimension == 1) { s.modes.push_back({a, 0}); continue; }
        for (int b = -cut; b <= cut; ++b) s.modes.push_back({a, b});
    }
    return s;
}

// The weight of e_n in the space's norm.
struct Weights {
    std::string kind;
    double order{}, radius{};
    std::array<double, 2> unstable{1, 0}, stable{0, 1};   // unit eigenvectors of A^T (torus)
    double operator()(const std::array<int, 2>& n) const {
        const double norm = std::hypot(double(n[0]), double(n[1]));
        if (kind == "l2") return 1;
        if (kind == "sobolev") return std::pow(1 + norm * norm, 0.5 * order);
        if (kind == "analytic") return std::exp(2 * kPi * radius * norm);
        const double nu = std::abs(n[0] * unstable[0] + n[1] * unstable[1]), ns = std::abs(n[0] * stable[0] + n[1] * stable[1]);
        if (radius > 0) return std::exp(2 * kPi * radius * (nu - ns));
        return std::pow(1 + nu, order) * std::pow(1 + ns, -order);
    }
};

// L restricted to the square set S, as rows over R (S inside R): L[r][s] = conj((1/M^d) sum_x conj(e_s(x)) e_r(T x)).
// Row-major |R| x |S|.
std::vector<cplx> fourierMatrix(const TransferMap& map, const IndexSet& square, const IndexSet& rows) {
    const std::size_t d = square.dimension, S = square.modes.size(), R = rows.modes.size();
    std::vector<cplx> out(R * S);
    if (d == 1) {
        double slope = 1;
        for (int j = 0; j < 64; ++j) slope = std::max(slope, std::abs(map.df((j + 0.5) / 64)));
        std::size_t M = 256;
        while (double(M) < 4 * (std::ceil(slope) * rows.cut + square.cut) + 64) M *= 2;
        std::vector<double> theta(M);
        for (std::size_t j = 0; j < M; ++j) theta[j] = frac(map.f(double(j) / double(M)));
        std::vector<cplx> e(S * M);   // e^{-2 pi i n x_j}
        for (std::size_t s = 0; s < S; ++s)
            for (std::size_t j = 0; j < M; ++j) e[s * M + j] = std::polar(1.0, -2 * kPi * square.modes[s][0] * double(j) / double(M));
        std::vector<cplx> g(M);
        for (std::size_t r = 0; r < R; ++r) {
            for (std::size_t j = 0; j < M; ++j) g[j] = std::polar(1.0, 2 * kPi * rows.modes[r][0] * theta[j]);
            for (std::size_t s = 0; s < S; ++s) {
                cplx sum = 0;
                for (std::size_t j = 0; j < M; ++j) sum += e[s * M + j] * g[j];
                out[r * S + s] = std::conj(sum / double(M));
            }
        }
        return out;
    }
    const double norm = std::max(std::abs(map.linear[0]) + std::abs(map.linear[1]), std::abs(map.linear[2]) + std::abs(map.linear[3]));
    std::size_t M = 64;
    while (double(M) < 2 * (norm * rows.cut + square.cut) + 16) M *= 2;
    std::vector<double> t1(M * M), t2(M * M);
    for (std::size_t a = 0; a < M; ++a)
        for (std::size_t b = 0; b < M; ++b) {
            const auto y = map.image({double(a) / double(M), double(b) / double(M)});
            t1[a * M + b] = y[0]; t2[a * M + b] = y[1];
        }
    const int K = square.cut;
    const std::size_t side = std::size_t(2 * K + 1);
    std::vector<cplx> e(side * M);   // e^{-2 pi i k j / M}, k = -K..K
    for (std::size_t k = 0; k < side; ++k)
        for (std::size_t j = 0; j < M; ++j) e[k * M + j] = std::polar(1.0, -2 * kPi * (int(k) - K) * double(j) / double(M));
    std::vector<cplx> g(M * M), h(M * side);
    for (std::size_t r = 0; r < R; ++r) {
        const auto m = rows.modes[r];
        for (std::size_t x = 0; x < M * M; ++x) g[x] = std::polar(1.0, 2 * kPi * (m[0] * t1[x] + m[1] * t2[x]));
        for (std::size_t a = 0; a < M; ++a)
            for (std::size_t k2 = 0; k2 < side; ++k2) {
                cplx sum = 0;
                for (std::size_t b = 0; b < M; ++b) sum += g[a * M + b] * e[k2 * M + b];
                h[a * side + k2] = sum;
            }
        for (std::size_t k1 = 0; k1 < side; ++k1)
            for (std::size_t k2 = 0; k2 < side; ++k2) {
                cplx sum = 0;
                for (std::size_t a = 0; a < M; ++a) sum += e[k1 * M + a] * h[a * side + k2];
                out[r * S + k1 * side + k2] = std::conj(sum / double(M * M));
            }
    }
    return out;
}

std::vector<cplx> squareBlock(const std::vector<cplx>& rect, const IndexSet& square, const IndexSet& rows) {
    const std::size_t S = square.modes.size();
    std::vector<cplx> out(S * S);
    for (std::size_t i = 0; i < S; ++i) {
        const auto r = rows.position(square.modes[i]);
        for (std::size_t j = 0; j < S; ++j) out[i * S + j] = rect[r * S + j];
    }
    return out;
}

Weights weightsFor(const TransferMap& map, const FunctionSpace& space) {
    Weights w{space.kind, space.order, space.radius};
    if (map.kind == "torus") {
        Eigen::Matrix2d at;
        at << map.linear[0], map.linear[2], map.linear[1], map.linear[3];
        Eigen::EigenSolver<Eigen::Matrix2d> solver(at);
        if (std::abs(solver.eigenvalues()(0).imag()) > 1e-12) throw std::invalid_argument("torus map: the linear part is not hyperbolic");
        int u = std::abs(solver.eigenvalues()(0).real()) > 1 ? 0 : 1;
        const Eigen::Vector2d vu = solver.eigenvectors().col(u).real().normalized(), vs = solver.eigenvectors().col(1 - u).real().normalized();
        w.unstable = {vu(0), vu(1)}; w.stable = {vs(0), vs(1)};
    }
    return w;
}
}  // namespace

TransferSpectrum chebyshevSpectrum(const TransferMap& map, const FunctionSpace&, const TransferOptions& options) {
    TransferSpectrum out;
    out.discretization = "chebyshev";
    out.basis = "Chebyshev polynomials T_0 .. T_{N-1} on [lower, upper], collocation at the Chebyshev points";
    out.dualMeaning = "left eigenvectors: dual functionals on the Chebyshev coefficients (Koopman eigen-distributions)";
    out.size = out.dimension = options.size;
    const auto eig = denseEigen(chebyshevMatrix(map, options.size), options.size, std::max(options.vectors, options.count));
    if (options.refine > 1) {
        out.refinedDimension = std::size_t(std::lround(double(options.size) * options.refine));
        out.refinedValues = denseEigen(chebyshevMatrix(map, out.refinedDimension), out.refinedDimension, 0).values;
    }
    out.notes.push_back("noise is not applied to Chebyshev collocation: stability is checked by refinement");
    finishEigenpairs(out, eig, options.count);
    const double mid = 0.5 * (map.lower + map.upper), half = 0.5 * (map.upper - map.lower);
    for (int i = 0; i <= 200; ++i) out.gridX.push_back(map.lower + (map.upper - map.lower) * i / 200.0);
    for (std::size_t k = 0; k < std::min(options.vectors, eig.right.size()); ++k) {
        const auto& v = eig.right[k];
        std::vector<cplx> values;
        for (const double x : out.gridX) {
            const double u = (x - mid) / half;
            cplx sum = 0;
            for (std::size_t j = 0; j < v.size(); ++j) sum += v[j] * std::cos(double(j) * std::acos(std::clamp(u, -1.0, 1.0)));
            values.push_back(sum);
        }
        out.densities.push_back(std::move(values));
    }
    out.dual.assign(eig.left.begin(), eig.left.begin() + std::ptrdiff_t(out.densities.size()));
    return out;
}

TransferSpectrum fourierSpectrum(const TransferMap& map, const FunctionSpace& space, const TransferOptions& options) {
    const std::size_t d = map.kind == "torus" ? 2 : 1;
    const int K = int(options.size);
    if (d == 2 && K > 14) throw std::invalid_argument("torus Fourier Galerkin: size (the cut-off K) is at most 14");
    if (d == 1 && K > 400) throw std::invalid_argument("circle Fourier Galerkin: size (the cut-off K) is at most 400");
    const auto square = indexSet(d, K), rows = indexSet(d, 2 * K);
    const auto rect = fourierMatrix(map, square, rows);
    auto matrix = squareBlock(rect, square, rows);
    const std::size_t S = square.modes.size();
    TransferSpectrum out;
    out.discretization = "fourier";
    out.basis = d == 1 ? "Fourier modes e^{2 pi i n x}, |n| <= K" : "Fourier modes e^{2 pi i n.x}, |n_1|, |n_2| <= K";
    out.dualMeaning = "Koopman eigenfunctions (conjugate of the left eigenvector's Fourier series), same eigenvalue";
    out.size = options.size; out.dimension = S;
    const auto eig = denseEigen(matrix, S, std::max(options.vectors, options.count));
    if (options.refine > 1) {
        const int K2 = std::max(K + 1, int(std::lround(K * options.refine)));
        if (!(d == 2 && K2 > 14)) {
            const auto refined = indexSet(d, K2);
            out.refinedDimension = refined.modes.size();
            out.refinedValues = denseEigen(fourierMatrix(map, refined, refined), refined.modes.size(), 0).values;
        } else out.notes.push_back("refinement skipped: the refined cut-off exceeds 14");
    }
    if (options.noise > 0) {   // Gaussian noise after the map: multiply e_n by exp(-2 pi^2 sigma^2 |n|^2)
        out.noise = options.noise;
        auto noisy = matrix;
        for (std::size_t i = 0; i < S; ++i) {
            const auto n = square.modes[i];
            const double damp = std::exp(-2 * kPi * kPi * options.noise * options.noise * double(n[0] * n[0] + n[1] * n[1]));
            for (std::size_t j = 0; j < S; ++j) noisy[i * S + j] *= damp;
        }
        out.noisyValues = denseEigen(noisy, S, 0).values;
    }
    finishEigenpairs(out, eig, options.count);

    // Residuals and pseudospectrum in the space's norm: B = W_R L W_S^{-1}, rows |m| <= 2K.
    const auto weight = weightsFor(map, space);
    const std::size_t R = rows.modes.size();
    Eigen::MatrixXcd B{Eigen::Index(R), Eigen::Index(S)};
    std::vector<double> ws(S);
    for (std::size_t j = 0; j < S; ++j) ws[j] = weight(square.modes[j]);
    for (std::size_t i = 0; i < R; ++i) {
        const double wr = weight(rows.modes[i]);
        for (std::size_t j = 0; j < S; ++j) B(Eigen::Index(i), Eigen::Index(j)) = wr * rect[i * S + j] / ws[j];
    }
    Eigen::MatrixXcd Bsq{Eigen::Index(S), Eigen::Index(S)};
    for (std::size_t i = 0; i < S; ++i) Bsq.row(Eigen::Index(i)) = B.row(Eigen::Index(rows.position(square.modes[i])));
    for (std::size_t k = 0; k < out.eigenpairs.size() && k < eig.right.size(); ++k) {   // ||W_R (L v - lambda v)|| / ||W_S v||
        Eigen::VectorXcd v{Eigen::Index(S)};
        for (std::size_t j = 0; j < S; ++j) v(Eigen::Index(j)) = ws[j] * eig.right[k][j];
        v.normalize();
        Eigen::VectorXcd r = B * v;
        for (std::size_t i = 0; i < S; ++i) r(Eigen::Index(rows.position(square.modes[i]))) -= out.eigenpairs[k].value * v(Eigen::Index(i));
        out.eigenpairs[k].residual = r.norm();
    }
    if (!options.grid.empty()) {
        const Eigen::MatrixXcd gram = B.adjoint() * B;
        Pseudospectrum p;
        p.definition = "min over the Galerkin span of ||(L - z) g|| / ||g|| in the space's norm";
        p.scope = functionSpaceLabel(space) + ", rows |m| <= 2K (the tail beyond is neglected); floor about 1e-7";
        for (const auto z : options.grid) {
            const Eigen::MatrixXcd g = gram - z * Bsq.adjoint() - std::conj(z) * Bsq
                                       + std::norm(z) * Eigen::MatrixXcd::Identity(Eigen::Index(S), Eigen::Index(S));
            Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> solver(g, Eigen::EigenvaluesOnly);
            p.grid.push_back(z);
            p.minimum.push_back(std::sqrt(std::max(0.0, solver.eigenvalues()(0))));
        }
        out.pseudospectrum = std::move(p);
    }

    // Densities (right) and Koopman eigenfunctions (conjugated left) on a grid.
    const int side = d == 1 ? 256 : 48;
    for (int i = 0; i < side; ++i) out.gridX.push_back((i + 0.5) / side);
    if (d == 2) out.gridY = out.gridX;
    const auto evaluate = [&](const std::vector<cplx>& c, bool conjugate) {
        std::vector<cplx> values;
        const std::size_t points = d == 1 ? std::size_t(side) : std::size_t(side) * side;
        for (std::size_t p = 0; p < points; ++p) {
            const double x = out.gridX[d == 1 ? p : p % side], y = d == 1 ? 0.0 : out.gridY[p / side];
            cplx sum = 0;
            for (std::size_t j = 0; j < S; ++j) sum += c[j] * std::polar(1.0, 2 * kPi * (square.modes[j][0] * x + square.modes[j][1] * y));
            values.push_back(conjugate ? std::conj(sum) : sum);
        }
        double big = 0; cplx phase = 1;   // scale: largest modulus 1, real positive there
        for (const auto v : values) if (std::abs(v) > big) { big = std::abs(v); phase = v / std::abs(v); }
        if (big > 0) for (auto& v : values) v /= big * phase;
        return values;
    };
    for (std::size_t k = 0; k < std::min(options.vectors, eig.right.size()); ++k) {
        out.densities.push_back(evaluate(eig.right[k], false));
        out.dual.push_back(evaluate(eig.left[k], true));
    }
    return out;
}

}  // namespace dynsyslab::core::transfer_detail
