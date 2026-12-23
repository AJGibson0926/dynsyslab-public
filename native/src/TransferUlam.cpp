// Ulam's method for the transfer operator on L^1 / BV (core/TransferOperator.hpp; docs/architecture/TRANSFER_OPERATORS.md).
//
//  - 1-D: the bins of IntervalTransfer.cpp (ulamOperator; Ulam 1960; Li 1976, J. Approx. Theory 17:177), with eigenvectors:
//    densities on the bins (right) and Koopman eigenfunctions on the bins (left; Dellnitz, Froyland & Sertl 2000,
//    Nonlinearity 13:1171). Noise: the Ulam matrix followed by a Gaussian smoothing of the bins (Blank, Keller & Liverani
//    2002, Nonlinearity 15:1905).
//  - 2-D: boxes of a rectangle, sampled, the images of the samples counted (Dellnitz & Junge 1999, SIAM J. Numer. Anal.
//    36:491; Froyland 2001, in Nonlinear Dynamics and Statistics, Birkhauser, 281). The chain is restricted to its closed
//    communicating classes (strongly connected components, Tarjan 1972, SIAM J. Comput. 1:146) that carry its
//    quasi-stationary distribution: the boxes of the attractors, conditioned to stay there, so that 1 is an eigenvalue. Leading eigenvalues by
//    Arnoldi's method with full reorthogonalization (Arnoldi 1951; Saad 2011, Numerical Methods for Large Eigenvalue
//    Problems, ch. 6). Noise: each sample's image displaced by a Gaussian of the given width (times the box size).
#include <dynsyslab/core/IntervalErgodicTheory.hpp>
#include <dynsyslab/core/TransferOperator.hpp>

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <random>
#include <stdexcept>

namespace dynsyslab::core::transfer_detail {
namespace {
using cplx = std::complex<double>;

std::vector<double> denseUlam(const UlamOperator& u) {
    std::vector<double> p(u.bins * u.bins, 0.0);
    for (std::size_t i = 0; i < u.bins; ++i)
        for (std::size_t k = u.rows[i]; k < u.rows[i + 1]; ++k) p[i * u.bins + u.columns[k]] = u.weights[k];
    return p;
}
// L = P^T as a complex matrix.
std::vector<cplx> transposed(const std::vector<double>& p, std::size_t n) {
    std::vector<cplx> l(n * n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) l[j * n + i] = p[i * n + j];
    return l;
}
std::vector<cplx> normalized(std::vector<cplx> v, double scale) {
    double big = 0; cplx phase = 1;
    for (const auto x : v) if (std::abs(x) > big) { big = std::abs(x); phase = x / std::abs(x); }
    if (big > 0) for (auto& x : v) x = x / (big * phase) * scale;
    return v;
}

// A sparse row-stochastic chain: from i to cols[k] with w[k], k in [rows[i], rows[i+1]).
struct Chain {
    std::size_t n{};
    std::vector<std::size_t> rows, cols;
    std::vector<double> w;
};

struct Ritz {
    std::vector<cplx> values;
    std::vector<std::vector<cplx>> vectors;
};
// Arnoldi on y = A x (A real n x n), m steps, full reorthogonalization; the Ritz pairs by modulus.
Ritz arnoldi(const std::function<void(const Eigen::VectorXd&, Eigen::VectorXd&)>& apply, std::size_t n, std::size_t m, std::size_t vectors) {
    m = std::min(m, n);
    Eigen::MatrixXd V = Eigen::MatrixXd::Zero(Eigen::Index(n), Eigen::Index(m + 1));
    Eigen::MatrixXd H = Eigen::MatrixXd::Zero(Eigen::Index(m + 1), Eigen::Index(m));
    Eigen::VectorXd v{Eigen::Index(n)};
    for (std::size_t i = 0; i < n; ++i) v(Eigen::Index(i)) = 1 + 0.3 * std::sin(1.7 * double(i) + 0.3);
    V.col(0) = v.normalized();
    std::size_t steps = m;
    Eigen::VectorXd w{Eigen::Index(n)};
    for (std::size_t j = 0; j < m; ++j) {
        apply(V.col(Eigen::Index(j)), w);
        for (int pass = 0; pass < 2; ++pass) {
            const Eigen::VectorXd h = V.leftCols(Eigen::Index(j + 1)).transpose() * w;
            w -= V.leftCols(Eigen::Index(j + 1)) * h;
            H.block(0, Eigen::Index(j), Eigen::Index(j + 1), 1) += h;
        }
        const double norm = w.norm();
        H(Eigen::Index(j + 1), Eigen::Index(j)) = norm;
        if (norm < 1e-13) { steps = j + 1; break; }
        V.col(Eigen::Index(j + 1)) = w / norm;
    }
    Eigen::EigenSolver<Eigen::MatrixXd> solver(H.topLeftCorner(Eigen::Index(steps), Eigen::Index(steps)), true);
    std::vector<std::size_t> order(steps);
    for (std::size_t i = 0; i < steps; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        return std::abs(solver.eigenvalues()(Eigen::Index(a))) > std::abs(solver.eigenvalues()(Eigen::Index(b)));
    });
    Ritz out;
    for (const auto i : order) out.values.push_back(solver.eigenvalues()(Eigen::Index(i)));
    for (std::size_t k = 0; k < std::min(vectors, steps); ++k) {
        const Eigen::VectorXcd y = V.leftCols(Eigen::Index(steps)).cast<cplx>() * solver.eigenvectors().col(Eigen::Index(order[k]));
        out.vectors.emplace_back(y.data(), y.data() + y.size());
    }
    return out;
}

// The strongly connected components of a chain over nodes 0..n-1 (iterative Tarjan), and which are open: with an edge to
// another component or mass lost outside the box.
struct Components {
    std::vector<std::size_t> of;
    std::vector<char> open;
};
Components components(const Chain& c, const std::vector<double>& lost) {
    const std::size_t n = c.n, none = std::size_t(-1);
    std::vector<std::size_t> index(n, none), low(n, 0), component(n, none), stack, callStack, edge(n, 0);
    std::vector<char> onStack(n, 0);
    std::size_t counter = 0, components = 0;
    for (std::size_t s = 0; s < n; ++s) {
        if (index[s] != none) continue;
        callStack.push_back(s);
        index[s] = low[s] = counter++; stack.push_back(s); onStack[s] = 1; edge[s] = c.rows[s];
        while (!callStack.empty()) {
            const std::size_t v = callStack.back();
            if (edge[v] < c.rows[v + 1]) {
                const std::size_t w = c.cols[edge[v]++];
                if (index[w] == none) {
                    index[w] = low[w] = counter++; stack.push_back(w); onStack[w] = 1; edge[w] = c.rows[w];
                    callStack.push_back(w);
                } else if (onStack[w]) low[v] = std::min(low[v], index[w]);
                continue;
            }
            if (low[v] == index[v]) {
                std::size_t w;
                do { w = stack.back(); stack.pop_back(); onStack[w] = 0; component[w] = components; } while (w != v);
                ++components;
            }
            callStack.pop_back();
            if (!callStack.empty()) low[callStack.back()] = std::min(low[callStack.back()], low[v]);
        }
    }
    Components out{component, std::vector<char>(components, 0)};
    for (std::size_t v = 0; v < n; ++v) {
        if (lost[v] > 0) out.open[component[v]] = 1;
        for (std::size_t k = c.rows[v]; k < c.rows[v + 1]; ++k)
            if (component[c.cols[k]] != component[v]) out.open[component[v]] = 1;
    }
    return out;
}

struct BoxChain {
    Chain chain;                     // over the active boxes, renumbered
    std::vector<std::size_t> boxes;  // active box -> grid box
    std::size_t classes{};
    double escape{};
};

BoxChain boxChain(const TransferMap& map, std::size_t nx, std::size_t ny, std::size_t samples, double noise) {
    const auto& b = map.box;
    const double hx = (b[1] - b[0]) / double(nx), hy = (b[3] - b[2]) / double(ny);
    const auto side = std::size_t(std::max(1.0, std::ceil(std::sqrt(double(samples)))));
    std::vector<Point2> points;
    points.reserve(nx * ny * side * side);
    for (std::size_t iy = 0; iy < ny; ++iy)
        for (std::size_t ix = 0; ix < nx; ++ix)
            for (std::size_t a = 0; a < side; ++a)
                for (std::size_t c = 0; c < side; ++c)
                    points.push_back({b[0] + (double(ix) + (double(a) + 0.5) / double(side)) * hx,
                                      b[2] + (double(iy) + (double(c) + 0.5) / double(side)) * hy});
    std::vector<Point2> images;
    if (map.batch) {
        images = map.batch(points);
        if (map.wrapX)
            for (auto& y : images) y[0] = b[0] + (b[1] - b[0]) * ((y[0] - b[0]) / (b[1] - b[0]) - std::floor((y[0] - b[0]) / (b[1] - b[0])));
    } else {
        images.reserve(points.size());
        for (const auto& p : points) images.push_back(map.image(p));
    }
    std::mt19937_64 random(12345);
    std::normal_distribution<double> gauss(0.0, 1.0);
    const std::size_t n = nx * ny;
    Chain full{n, {0}, {}, {}};
    std::vector<double> lost(n, 0.0);
    const double weight = 1.0 / double(side * side);
    for (std::size_t box = 0; box < n; ++box) {
        std::vector<std::pair<std::size_t, double>> row;
        for (std::size_t k = 0; k < side * side; ++k) {
            auto y = images[box * side * side + k];
            if (noise > 0) { y[0] += noise * (b[1] - b[0]) * gauss(random); y[1] += noise * (b[3] - b[2]) * gauss(random); }
            if (map.kind == "torus" || map.wrapX) y[0] = b[0] + (b[1] - b[0]) * ((y[0] - b[0]) / (b[1] - b[0]) - std::floor((y[0] - b[0]) / (b[1] - b[0])));
            if (map.kind == "torus") y[1] = y[1] - std::floor(y[1]);
            const double fx = std::floor((y[0] - b[0]) / hx), fy = std::floor((y[1] - b[2]) / hy);
            if (!(fx >= 0 && fx < double(nx) && fy >= 0 && fy < double(ny))) { lost[box] += weight; continue; }
            row.emplace_back(std::size_t(fy) * nx + std::size_t(fx), weight);
        }
        std::sort(row.begin(), row.end());
        for (std::size_t k = 0; k < row.size(); ++k) {
            if (k > 0 && row[k].first == row[k - 1].first) { full.w.back() += row[k].second; continue; }
            full.cols.push_back(row[k].first); full.w.push_back(row[k].second);
        }
        full.rows.push_back(full.cols.size());
    }
    // The classes kept: the closed ones and, since sampled boxes near a basin boundary leak, the components carrying the
    // quasi-stationary distribution of the sub-stochastic chain (Darroch & Seneta 1965, J. Appl. Probab. 2:88), its
    // largest and any with a quarter of its mass: the box covering of the attractors (Dellnitz & Junge 1999). Rows are
    // then conditioned on staying in them; `escape` is the mass that left per step before conditioning.
    BoxChain out;
    const auto comp = components(full, lost);
    std::vector<double> v(n, 1.0 / double(n)), next(n), average(n, 0.0);
    for (int it = 0; it < 400; ++it) {
        std::fill(next.begin(), next.end(), 0.0);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t k = full.rows[i]; k < full.rows[i + 1]; ++k) next[full.cols[k]] += v[i] * full.w[k];
        double sum = 0;
        for (const double x : next) sum += x;
        if (!(sum > 0)) break;
        for (std::size_t i = 0; i < n; ++i) v[i] = next[i] / sum;
        if (it >= 300) for (std::size_t i = 0; i < n; ++i) average[i] += v[i];
    }
    std::vector<double> mass(comp.open.size(), 0.0);
    for (std::size_t i = 0; i < n; ++i) mass[comp.of[i]] += average[i];
    const double top = *std::max_element(mass.begin(), mass.end());
    std::vector<char> keep(comp.open.size(), 0);
    for (std::size_t q = 0; q < keep.size(); ++q) {
        keep[q] = !comp.open[q] || (top > 0 && mass[q] >= 0.25 * top);
        out.classes += keep[q] ? 1 : 0;
    }
    std::vector<std::size_t> renumber(n, std::size_t(-1));
    for (std::size_t i = 0; i < n; ++i) if (keep[comp.of[i]]) { renumber[i] = out.boxes.size(); out.boxes.push_back(i); }
    out.chain.n = out.boxes.size();
    out.chain.rows.push_back(0);
    double kept = 0, weightSum = 0;
    for (const auto i : out.boxes) {
        const std::size_t first = out.chain.cols.size();
        double inside = 0;
        for (std::size_t k = full.rows[i]; k < full.rows[i + 1]; ++k)
            if (renumber[full.cols[k]] != std::size_t(-1)) { out.chain.cols.push_back(renumber[full.cols[k]]); out.chain.w.push_back(full.w[k]); inside += full.w[k]; }
        for (std::size_t k = first; k < out.chain.cols.size(); ++k) out.chain.w[k] /= inside > 0 ? inside : 1;
        kept += average[i] * inside; weightSum += average[i];
        out.chain.rows.push_back(out.chain.cols.size());
    }
    out.escape = weightSum > 0 ? 1 - kept / weightSum : 0;
    if (out.boxes.empty()) throw std::runtime_error("2-D Ulam: every box leaves the box: enlarge it");
    return out;
}

// Leading eigenvalues (and vectors) of L = P^T on the chain; transposed = false gives those of P (Koopman side).
Ritz chainSpectrum(const Chain& c, bool transposed, std::size_t vectors) {
    const std::size_t n = c.n;
    if (n <= 1500) {
        std::vector<cplx> m(n * n, 0.0);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t k = c.rows[i]; k < c.rows[i + 1]; ++k) (transposed ? m[c.cols[k] * n + i] : m[i * n + c.cols[k]]) += c.w[k];
        const auto eig = denseEigen(m, n, vectors);
        return {eig.values, eig.right};
    }
    return arnoldi([&](const Eigen::VectorXd& x, Eigen::VectorXd& y) {
        y.setZero(Eigen::Index(n));
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t k = c.rows[i]; k < c.rows[i + 1]; ++k) {
                if (transposed) y(Eigen::Index(c.cols[k])) += c.w[k] * x(Eigen::Index(i));
                else y(Eigen::Index(i)) += c.w[k] * x(Eigen::Index(c.cols[k]));
            }
    }, n, 80, vectors);
}
}  // namespace

TransferSpectrum ulamSpectrum1d(const TransferMap& map, const FunctionSpace&, const TransferOptions& options) {
    if (!map.interval) throw std::invalid_argument("1-D Ulam's method needs a catalogue interval map (IntervalMaps.hpp)");
    const std::size_t n = options.size;
    if (n > 1500) throw std::invalid_argument("1-D Ulam spectrum: at most 1500 bins (dense)");
    TransferSpectrum out;
    out.discretization = "ulam";
    out.basis = "indicator functions of N equal bins";
    out.dualMeaning = "Koopman eigenfunctions on the bins (left eigenvectors of the Ulam matrix)";
    out.size = out.dimension = n;
    const auto u = ulamOperator(*map.interval, n, std::max<std::size_t>(1, options.samples));
    const auto p = denseUlam(u);
    const auto eig = denseEigen(transposed(p, n), n, options.vectors);
    if (options.refine > 1) {
        out.refinedDimension = std::min<std::size_t>(1500, std::size_t(std::lround(double(n) * options.refine)));
        const auto ur = ulamOperator(*map.interval, out.refinedDimension, std::max<std::size_t>(1, options.samples));
        out.refinedValues = denseEigen(transposed(denseUlam(ur), out.refinedDimension), out.refinedDimension, 0).values;
    }
    if (options.noise > 0) {   // P G: a Gaussian of width noise * (upper - lower) over the bins, periodic on the circle
        out.noise = options.noise;
        const double sigma = options.noise * double(n);   // in bins
        const bool circle = map.interval->circle();
        std::vector<double> g(n * n, 0.0);
        for (std::size_t i = 0; i < n; ++i) {
            double sum = 0;
            for (std::size_t j = 0; j < n; ++j) {
                double d = std::abs(double(i) - double(j));
                if (circle) d = std::min(d, double(n) - d);
                g[i * n + j] = std::exp(-0.5 * d * d / std::max(1e-12, sigma * sigma));
                sum += g[i * n + j];
            }
            for (std::size_t j = 0; j < n; ++j) g[i * n + j] /= sum;
        }
        Eigen::Map<const Eigen::Matrix<double, -1, -1, Eigen::RowMajor>> P(p.data(), Eigen::Index(n), Eigen::Index(n)), G(g.data(), Eigen::Index(n), Eigen::Index(n));
        const Eigen::Matrix<double, -1, -1, Eigen::RowMajor> noisy = P * G;
        out.noisyValues = denseEigen(transposed(std::vector<double>(noisy.data(), noisy.data() + n * n), n), n, 0).values;
    }
    finishEigenpairs(out, eig, options.count);
    const double width = (u.upper - u.lower) / double(n);
    for (std::size_t j = 0; j < n; ++j) out.gridX.push_back(u.lower + (double(j) + 0.5) * width);
    for (const auto& v : eig.right) out.densities.push_back(normalized(v, 1.0));
    for (const auto& w : eig.left) out.dual.push_back(normalized(w, 1.0));
    return out;
}

TransferSpectrum ulamSpectrum2d(const TransferMap& map, const FunctionSpace&, const TransferOptions& options) {
    const std::size_t nx = options.size, ny = options.size;
    if (nx > 600) throw std::invalid_argument("2-D Ulam: at most 600 boxes a side");
    TransferSpectrum out;
    out.discretization = "ulam";
    out.basis = "indicator functions of the boxes of the closed communicating classes";
    out.dualMeaning = "Koopman eigenfunctions on the boxes (right eigenvectors of the Ulam matrix P)";
    out.size = nx;
    const auto chain = boxChain(map, nx, ny, options.samples, 0);
    out.dimension = chain.chain.n; out.activeBoxes = chain.chain.n; out.closedClasses = chain.classes; out.escape = chain.escape;
    const auto right = chainSpectrum(chain.chain, true, options.vectors);
    const auto left = chainSpectrum(chain.chain, false, options.vectors);
    if (options.refine > 1) {
        const auto m = std::size_t(std::lround(double(nx) * options.refine));
        const auto refined = boxChain(map, m, m, options.samples, 0);
        out.refinedDimension = refined.chain.n;
        out.refinedValues = chainSpectrum(refined.chain, true, 0).values;
    }
    if (options.noise > 0) {
        out.noise = options.noise;
        out.noisyValues = chainSpectrum(boxChain(map, nx, ny, options.samples, options.noise).chain, true, 0).values;
    }
    finishEigenpairs(out, DenseEigen{right.values, {}, {}, {}}, options.count);
    const auto& b = map.box;
    for (std::size_t i = 0; i < nx; ++i) out.gridX.push_back(b[0] + (double(i) + 0.5) * (b[1] - b[0]) / double(nx));
    for (std::size_t i = 0; i < ny; ++i) out.gridY.push_back(b[2] + (double(i) + 0.5) * (b[3] - b[2]) / double(ny));
    const auto onGrid = [&](const std::vector<cplx>& v) {
        std::vector<cplx> full(nx * ny, 0.0);
        for (std::size_t k = 0; k < v.size(); ++k) full[chain.boxes[k]] = v[k];
        return normalized(full, 1.0);
    };
    for (const auto& v : right.vectors) out.densities.push_back(onGrid(v));
    for (std::size_t k = 0; k < out.densities.size(); ++k) {   // the Koopman vector with the nearest eigenvalue
        std::size_t best = 0;
        for (std::size_t j = 1; j < left.vectors.size(); ++j)
            if (std::abs(left.values[j] - right.values[k]) < std::abs(left.values[best] - right.values[k])) best = j;
        if (!left.vectors.empty()) out.dual.push_back(onGrid(left.vectors[best]));
    }
    if (chain.escape > 1e-12) out.notes.push_back("rows conditioned on staying in the kept classes; escape per step before conditioning: " + std::to_string(chain.escape));
    return out;
}

}  // namespace dynsyslab::core::transfer_detail
