// Ruelle-Pollicott resonances from periodic orbits (core/TransferOperator.hpp; docs/architecture/TRANSFER_OPERATORS.md).
//
// The dynamical determinant d(z) = det(1 - z L) = exp(-sum_n z^n tr L^n / n) of an analytic expanding or analytic Anosov
// map is entire, with zeros at the inverse resonances (Ruelle 1976, Invent. Math. 34:231; Rugh 1992, Nonlinearity 5:1237;
// Baladi & Tsujii 2008, Contemp. Math. 469:29). The flat traces are sums over the fixed points of T^n,
//     tr L^n = sum_{T^n x = x} 1 / |det(D T^n(x) - I)|,   in 1-D  1 / |Lambda - 1|, Lambda = (T^n)'(x),
// and the Taylor coefficients of d follow from them by Newton's identities, c_0 = 1, c_k = -(1/k) sum_{j<=k} t_j c_{k-j}
// (the cycle expansion of Cvitanovic et al., ChaosBook.org, ch. 20; Christiansen, Cvitanovic & Rugh 1990, J. Phys. A
// 23:L713, for its super-exponential convergence). The roots of lambda^N d(1/lambda) truncated at N are the resonance
// estimates; the drift to the truncation at N - 1 tells converged ones from spurious ones.
//
// Fixed points: for a full-branch expanding interval map, one per word of inverse branches (each composition is a
// contraction, iterated to its fixed point); for an expanding circle map of degree d, the d^n - 1 roots of the monotone
// F^n(x) - x = k, k an integer, by bisection; for a torus map homotopic to a hyperbolic linear map A, the |det(A^n - I)|
// fixed points of A^n continued to the map by Newton's method on the lift (the count is a homotopy invariant: Franks
// 1969, Proc. Sympos. Pure Math. 14:61).
#include <dynsyslab/core/TransferOperator.hpp>

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using cplx = std::complex<double>;

std::vector<double> intervalTraces(const TransferMap& map, std::size_t maxPeriod, std::vector<double>& counts) {
    const std::size_t d = map.laps.size() - 1;
    // Inverse branch j: bisection on lap j (monotone, onto the domain).
    const auto branch = [&](std::size_t j, double x) {
        double a = map.laps[j], b = map.laps[j + 1];
        const bool rising = map.f(b - 1e-13 * (b - a)) > map.f(a + 1e-13 * (b - a));
        for (int i = 0; i < 60; ++i) { const double c = 0.5 * (a + b); ((map.f(c) < x) == rising ? a : b) = c; }
        return 0.5 * (a + b);
    };
    std::vector<double> traces;
    for (std::size_t n = 1; n <= maxPeriod; ++n) {
        const double words = std::pow(double(d), double(n));
        if (words > 32768) break;
        double trace = 0;
        std::vector<std::size_t> w(n, 0);
        for (std::size_t word = 0; word < std::size_t(words); ++word) {
            std::size_t code = word;
            for (std::size_t i = 0; i < n; ++i) { w[i] = code % d; code /= d; }
            double x = 0.5 * (map.lower + map.upper);
            std::vector<double> orbit(n);
            for (int it = 0; it < 80; ++it) {   // x <- h_{w0}(h_{w1}(... h_{w(n-1)}(x)))
                double y = x;
                for (std::size_t i = n; i-- > 0;) { y = branch(w[i], y); orbit[i] = y; }
                if (std::abs(y - x) < 1e-15) { x = y; break; }
                x = y;
            }
            double lambda = 1;
            for (const double p : orbit) lambda *= map.df(p);
            trace += 1 / std::abs(lambda - 1);
        }
        traces.push_back(trace);
        counts.push_back(words);
    }
    return traces;
}

std::vector<double> circleTraces(const TransferMap& map, std::size_t maxPeriod, std::vector<double>& counts) {
    std::vector<double> traces;
    for (std::size_t n = 1; n <= maxPeriod; ++n) {
        const auto power = [&](double x) { for (std::size_t i = 0; i < n; ++i) x = map.lift(x); return x; };
        const double d0 = power(0.0), d1 = power(1.0) - 1;
        const auto roots = std::llround(d1 - d0);
        if (roots > 40000) break;
        double trace = 0;
        for (long long k = (long long)std::floor(d0) + 1; k <= (long long)std::floor(d1); ++k) {
            double a = 0, b = 1;   // power(x) - x is increasing: bisection for power(x) - x = k
            for (int i = 0; i < 60; ++i) { const double c = 0.5 * (a + b); (power(c) - c < double(k) ? a : b) = c; }
            double x = 0.5 * (a + b), lambda = 1;
            for (std::size_t i = 0; i < n; ++i) { lambda *= map.df(x - std::floor(x)); x = map.lift(x); }
            trace += 1 / std::abs(lambda - 1);
        }
        traces.push_back(trace);
        counts.push_back(double(roots));
    }
    return traces;
}

std::vector<double> torusTraces(const TransferMap& map, std::size_t maxPeriod, std::vector<double>& counts, std::string& note) {
    Eigen::Matrix2d A;
    A << map.linear[0], map.linear[1], map.linear[2], map.linear[3];
    std::vector<double> traces;
    for (std::size_t n = 1; n <= maxPeriod; ++n) {
        Eigen::Matrix2d An = Eigen::Matrix2d::Identity();
        for (std::size_t i = 0; i < n; ++i) An = A * An;
        const Eigen::Matrix2d B = An - Eigen::Matrix2d::Identity();
        const long long expected = std::llabs(std::llround(B.determinant()));
        if (expected > 20000) break;
        // Fixed points of A^n on the torus: x = B^{-1} m in [0,1)^2, m integer in the parallelogram B [0,1)^2.
        const Eigen::Matrix2d Binv = B.inverse();
        double mx0 = 0, mx1 = 0, my0 = 0, my1 = 0;
        for (const auto& c : {Eigen::Vector2d(1, 0), Eigen::Vector2d(0, 1), Eigen::Vector2d(1, 1)}) {
            const Eigen::Vector2d v = B * c;
            mx0 = std::min(mx0, v(0)); mx1 = std::max(mx1, v(0)); my0 = std::min(my0, v(1)); my1 = std::max(my1, v(1));
        }
        std::vector<std::pair<Eigen::Vector2d, Eigen::Vector2d>> starts;   // (x, m)
        for (long long a = (long long)std::floor(mx0); a <= (long long)std::ceil(mx1); ++a)
            for (long long b = (long long)std::floor(my0); b <= (long long)std::ceil(my1); ++b) {
                const Eigen::Vector2d m{double(a), double(b)};
                const Eigen::Vector2d x = Binv * m;
                if (x(0) >= -1e-12 && x(0) < 1 - 1e-12 && x(1) >= -1e-12 && x(1) < 1 - 1e-12) starts.emplace_back(x, m);
            }
        double trace = 0;
        std::size_t found = 0;
        // Newton on T_s^n(x) - x - m at fixed s; false when it does not converge.
        const auto newton = [&](Eigen::Vector2d& x, const Eigen::Vector2d& m, double s) {
            for (int it = 0; it < 30; ++it) {
                Point2 y{x(0), x(1)};
                Eigen::Matrix2d D = Eigen::Matrix2d::Identity();
                for (std::size_t i = 0; i < n; ++i) {
                    const auto J = map.jacobian(y, s);
                    Eigen::Matrix2d j;
                    j << J[0], J[1], J[2], J[3];
                    D = j * D;
                    y = map.step(y, s);
                }
                const Eigen::Vector2d g(y[0] - x(0) - m(0), y[1] - x(1) - m(1));
                const Eigen::Vector2d dx = (D - Eigen::Matrix2d::Identity()).partialPivLu().solve(g);
                if (!(dx.norm() < 0.05)) return false;   // left the basin: the caller shortens the step in s
                x -= dx;
                if (dx.norm() < 1e-14 || g.norm() < 1e-12) return true;   // the lift grows like Lambda^n
            }
            return false;
        };
        for (auto [x, m] : starts) {   // continue from s = 0 (the linear map) to s = 1, halving the step on failure
            bool ok = true;
            double s = 0, ds = 0.05;
            while (s < 1 && ok) {
                Eigen::Vector2d trial = x;
                const double next = std::min(1.0, s + ds);
                if (newton(trial, m, next)) { x = trial; s = next; ds = std::min(0.2, ds * 1.5); }
                else if ((ds *= 0.5) < 1e-6) ok = false;
            }
            if (!ok) continue;
            Point2 y{x(0), x(1)};
            Eigen::Matrix2d D = Eigen::Matrix2d::Identity();
            for (std::size_t i = 0; i < n; ++i) {
                const auto J = map.jacobian(y, 1.0);
                Eigen::Matrix2d j;
                j << J[0], J[1], J[2], J[3];
                D = j * D;
                y = map.step(y, 1.0);
            }
            trace += 1 / std::abs((D - Eigen::Matrix2d::Identity()).determinant());
            ++found;
        }
        if (found != std::size_t(expected)) note += "period " + std::to_string(n) + ": " + std::to_string(found) + " of "
                                                    + std::to_string(expected) + " fixed points continued; ";
        traces.push_back(trace);
        counts.push_back(double(found));
    }
    return traces;
}

std::vector<cplx> roots(const std::vector<double>& c, std::size_t degree) {
    // lambda^N d(1/lambda) = sum_k c_k lambda^(N-k): companion matrix of the monic polynomial (c_0 = 1).
    Eigen::MatrixXd companion = Eigen::MatrixXd::Zero(Eigen::Index(degree), Eigen::Index(degree));
    for (std::size_t k = 0; k < degree; ++k) companion(0, Eigen::Index(k)) = -c[k + 1];
    for (std::size_t k = 1; k < degree; ++k) companion(Eigen::Index(k), Eigen::Index(k - 1)) = 1;
    Eigen::EigenSolver<Eigen::MatrixXd> solver(companion, false);
    std::vector<cplx> out(solver.eigenvalues().data(), solver.eigenvalues().data() + degree);
    std::sort(out.begin(), out.end(), [](cplx a, cplx b) { return std::abs(a) > std::abs(b); });
    return out;
}
}  // namespace

CycleExpansion cycleExpansion(const TransferMap& map, std::size_t maxPeriod, const std::string& geometry) {
    if (maxPeriod < 2) throw std::invalid_argument("cycle expansion: max_period must be at least 2");
    CycleExpansion out;
    out.formula = "tr L^n = sum over T^n x = x of 1/|det(DT^n(x) - I)|; d(z) = exp(-sum z^n tr L^n / n)";
    std::vector<double> counts;
    if (map.kind == "torus") out.traces = torusTraces(map, maxPeriod, counts, out.note);
    else if (map.kind == "circle" && geometry != "interval" && map.lift && map.degree >= 2) out.traces = circleTraces(map, maxPeriod, counts);
    else if (map.kind == "interval" || map.kind == "circle") {
        for (std::size_t k = 0; k + 1 < map.laps.size(); ++k) {
            const double a = map.laps[k], b = map.laps[k + 1], e = 1e-12 * (b - a);
            const double fa = map.f(a + e), fb = map.f(b - e), span = map.upper - map.lower;
            if (std::min(fa, fb) > map.lower + 1e-8 * span || std::max(fa, fb) < map.upper - 1e-8 * span)
                throw std::invalid_argument("cycle expansion: " + map.name + " has a lap that is not a full branch");
        }
        for (int i = 0; i < 400; ++i)
            if (std::abs(map.df(map.lower + (i + 0.5) / 400 * (map.upper - map.lower))) <= 1)
                throw std::invalid_argument("cycle expansion: " + map.name + " is not uniformly expanding");
        out.traces = intervalTraces(map, maxPeriod, counts);
    } else throw std::invalid_argument("cycle expansion: needs an expanding interval or circle map or a hyperbolic torus map");
    out.orbitCounts = counts;
    const std::size_t N = out.traces.size();
    if (N < 2) throw std::invalid_argument("cycle expansion: fewer than two periods within the orbit budget");
    if (N < maxPeriod) out.note += "stopped at period " + std::to_string(N) + " (orbit budget); ";
    out.coefficients.assign(N + 1, 0.0);
    out.coefficients[0] = 1;
    for (std::size_t k = 1; k <= N; ++k) {
        double sum = 0;
        for (std::size_t j = 1; j <= k; ++j) sum += out.traces[j - 1] * out.coefficients[k - j];
        out.coefficients[k] = -sum / double(k);
    }
    out.resonances = roots(out.coefficients, N);
    const auto previous = roots(out.coefficients, N - 1);
    for (const auto z : out.resonances) {
        double best = std::numeric_limits<double>::infinity();
        for (const auto w : previous) best = std::min(best, std::abs(z - w));
        out.drift.push_back(best);
    }
    return out;
}

}  // namespace dynsyslab::core
