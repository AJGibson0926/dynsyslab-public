// Principal eigenfunctions at an equilibrium as power series (EquilibriumSeries.hpp).
#include <dynsyslab/core/EquilibriumSeries.hpp>

#include "PowerSeries.hpp"
#include "TwistedExpansion.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

#if DYNSYSLAB_EIGENFUNCTIONS_NUMERICS
#include <dynsyslab/numerics/Eigensystem.hpp>
#include <dynsyslab/numerics/LeastSquares.hpp>
#endif

namespace dynsyslab::core {

using detail::Complex;

#if DYNSYSLAB_EIGENFUNCTIONS_NUMERICS
namespace {

using detail::MonomialTable;
using detail::Series;

struct Jacobian {
    std::vector<double> values;  // row-major
    double magnitude{};          // largest entry
};

Jacobian jacobianAt(const std::vector<AnalyticExpression>& field, const std::vector<double>& x) {
    const auto n = field.size();
    if (!n || x.size() != n) throw std::invalid_argument("equilibrium series: one expression and one equilibrium value per state");
    Jacobian out{std::vector<double>(n * n), 0};
    for (std::size_t i = 0; i < n; ++i) {
        if (field[i].stateDimension() != n) throw std::invalid_argument("equilibrium series: expressions must be functions of the state");
        for (std::size_t j = 0; j < n; ++j) {
            out.values[i * n + j] = field[i].derivative(j).evaluate(x.data());
            out.magnitude = std::max(out.magnitude, std::abs(out.values[i * n + j]));
        }
    }
    for (const auto& f : field)
        if (!(std::abs(f.evaluate(x.data())) <= 1e-8 * std::max(1.0, out.magnitude)))
            throw std::invalid_argument("equilibrium series: the point is not an equilibrium");
    return out;
}

// The coefficients (mode x monomial) of grad(psi) . F = lambda psi from the series F of the field about its equilibrium.
std::vector<Complex> seriesCoefficients(const std::vector<Series>& F, const LinearModes& modes, const std::vector<Complex>& all, double magnitude) {
    const auto table = F.front().shared();
    const auto n = F.size(), m = modes.eigenvalues.size(), order = table->order();
    std::vector<Complex> coefficients(m * table->size());
    std::vector<std::size_t> e(n);
    for (std::size_t k = 0; k < m; ++k) {
        const auto lambda = modes.eigenvalues[k];
        Series psi(table);
        for (std::size_t j = 0; j < n; ++j) psi.c[1 + j] = modes.gradients[k * n + j];
        for (std::size_t d = 2; d <= order; ++d) {
            // Degree d of grad(psi) . f - lambda psi, from the parts of psi below degree d.
            Series known(table);
            for (std::size_t i = 0; i < n; ++i) {
                Series partial(table);
                for (std::size_t t = 1; t < table->begin(d); ++t) {
                    std::copy(table->exponents(t), table->exponents(t) + n, e.begin());
                    if (!e[i]) continue;
                    const double factor = double(e[i]--);
                    partial.c[table->index(e.data())] += factor * psi.c[t];
                }
                known = known + partial * F[i];
            }
            const auto first = table->begin(d), count = table->end(d) - first;
            std::vector<Complex> M(count * count), rhs(count);
            double gap = magnitude;
            for (std::size_t t = 0; t < count; ++t) {
                Complex sum = -lambda;
                const auto* a = table->exponents(first + t);
                for (std::size_t i = 0; i < n; ++i) sum += double(a[i]) * all[i];
                gap = std::min(gap, std::abs(sum));
                rhs[t] = -known.c[first + t];
                M[t * count + t] -= lambda;
                for (std::size_t i = 0; i < n; ++i) {
                    if (!a[i]) continue;
                    for (std::size_t j = 0; j < n; ++j) {
                        std::copy(a, a + n, e.begin());
                        --e[i]; ++e[j];
                        M[(table->index(e.data()) - first) * count + t] += double(a[i]) * F[i].c[1 + j].real();
                    }
                }
            }
            if (gap <= 1e-9 * magnitude)
                throw std::invalid_argument("equilibrium series: the eigenvalue is resonant at degree " + std::to_string(d)
                                            + " (a sum of " + std::to_string(d) + " eigenvalues equals it); the mode has no power series");
            const auto solved = numerics::solveLeastSquares(M, count, count, rhs, 1);
            std::copy(solved.begin(), solved.end(), psi.c.begin() + std::ptrdiff_t(first));
        }
        std::copy(psi.c.begin(), psi.c.end(), coefficients.begin() + std::ptrdiff_t(k * table->size()));
    }
    return coefficients;
}

}  // namespace

std::vector<double> equilibriumNear(const std::vector<AnalyticExpression>& field, std::vector<double> x) {
    const auto n = field.size();
    if (x.size() != n) throw std::invalid_argument("equilibrium: the guess must have one value per state");
    std::vector<std::vector<AnalyticExpression>> jacobian(n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) jacobian[i].push_back(field[i].derivative(j));
    for (int iteration = 0; iteration < 60; ++iteration) {
        std::vector<double> f(n), J(n * n);
        double size = 0;
        for (std::size_t i = 0; i < n; ++i) {
            f[i] = field[i].evaluate(x.data());
            size = std::max(size, std::abs(f[i]));
            for (std::size_t j = 0; j < n; ++j) J[i * n + j] = jacobian[i][j].evaluate(x.data());
        }
        if (size < 1e-13) return x;
        const auto step = numerics::solveLeastSquares(J, n, n, f, 1);
        double change = 0;
        for (std::size_t i = 0; i < n; ++i) { x[i] -= step[i]; change = std::max(change, std::abs(step[i])); }
        if (!std::isfinite(change)) break;
        if (change < 1e-15 * (1 + *std::max_element(x.begin(), x.end(), [](double a, double b) { return std::abs(a) < std::abs(b); })))
            return x;
    }
    throw std::runtime_error("equilibrium: Newton's method did not converge");
}

LinearModes linearModes(const std::vector<AnalyticExpression>& field, const std::vector<double>& x0) {
    const auto J = jacobianAt(field, x0);
    const auto n = field.size();
    std::vector<double> transpose(n * n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) transpose[i * n + j] = J.values[j * n + i];
    const auto eig = numerics::eigensystem(transpose, n);
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    const double tiny = 1e-9 * (1 + J.magnitude);
    std::sort(order.begin(), order.end(), [&](auto a, auto b) {
        const auto la = eig.eigenvalues[a], lb = eig.eigenvalues[b];
        if (std::abs(la.real() - lb.real()) > tiny) return la.real() > lb.real();
        if (std::abs(std::abs(la.imag()) - std::abs(lb.imag())) > tiny) return std::abs(la.imag()) < std::abs(lb.imag());
        return la.imag() > lb.imag();
    });
    LinearModes out;
    for (const auto k : order) {
        std::vector<Complex> w(n);
        double largest = 0;
        for (std::size_t i = 0; i < n; ++i) { w[i] = eig.rightEigenvectors[i * n + k]; largest = std::max(largest, std::abs(w[i])); }
        Complex unit = 1;
        for (std::size_t i = n; i-- > 0;) if (std::abs(w[i]) > 1e-9 * largest) { unit = w[i]; break; }
        auto lambda = eig.eigenvalues[k];
        if (std::abs(lambda.imag()) <= tiny) lambda = lambda.real();
        out.eigenvalues.push_back(lambda);
        for (auto v : w) out.gradients.push_back(lambda.imag() == 0 ? Complex((v / unit).real()) : v / unit);
    }
    return out;
}

FunctionExpansion principalSeries(const std::vector<AnalyticExpression>& field, const std::vector<double>& x0,
                                  const LinearModes& modes, std::size_t order) {
    const auto J = jacobianAt(field, x0);
    const auto n = field.size(), m = modes.eigenvalues.size();
    if (!m || modes.gradients.size() != m * n) throw std::invalid_argument("equilibrium series: one gradient per mode");
    if (order < 1 || order > 40) throw std::invalid_argument("equilibrium series: order must be between 1 and 40");
    for (std::size_t k = 0; k < m; ++k) {
        double defect = 0, size = 0;
        for (std::size_t j = 0; j < n; ++j) {
            Complex wA = 0;
            for (std::size_t i = 0; i < n; ++i) wA += modes.gradients[k * n + i] * J.values[i * n + j];
            defect = std::max(defect, std::abs(wA - modes.eigenvalues[k] * modes.gradients[k * n + j]));
            size = std::max(size, std::abs(modes.gradients[k * n + j]));
        }
        if (!(size > 0) || defect > 1e-7 * size * (1 + J.magnitude))
            throw std::invalid_argument("equilibrium series: a linear part is not a left eigenvector of the Jacobian with its eigenvalue");
    }
    // The series is solved in balanced coordinates y = D^{-1} (x - x*), D = diag(s) making D^{-1} J D as near normal
    // as a diagonal can (Parlett and Reinsch 1969, Numer. Math. 13:293-304). Each degree's equations are L - lambda I with L the
    // Jacobian acting on the monomials of that degree; in raw coordinates its condition grows like the ratio of J's
    // off-diagonal entries to the power d (RPE: omega^2 = 39 against 1, about 1e30 at degree 40), and the solve then drops
    // components. The result keeps D as its dictionary's scale: monomials of (x - x*) / s.
    std::vector<double> s(n, 1.0);
    for (int sweep = 0; sweep < 40; ++sweep)
        for (std::size_t i = 0; i < n; ++i) {
            double column = 0, row = 0;
            for (std::size_t j = 0; j < n; ++j) {
                if (j == i) continue;
                column += std::abs(J.values[j * n + i]) * s[i] / s[j];
                row += std::abs(J.values[i * n + j]) * s[j] / s[i];
            }
            if (column > 0 && row > 0) s[i] *= std::sqrt(row / column);
        }
    for (std::size_t i = n; i-- > 0;) s[i] /= s[0];   // the first coordinate keeps its units
    const auto table = std::make_shared<const MonomialTable>(n, order);
    std::vector<Series> x, F;
    for (std::size_t i = 0; i < n; ++i) x.push_back(Series::variable(table, i) * s[i] + Series(table, x0[i]));
    for (std::size_t i = 0; i < n; ++i) {
        F.push_back(detail::evaluate(field[i].toJson(), x) * (1.0 / s[i]));
        F.back().c[0] = 0;
        for (std::size_t j = 0; j < n; ++j) F.back().c[1 + j] = J.values[i * n + j] * s[j] / s[i];
    }
    auto balanced = modes;
    for (std::size_t k = 0; k < m; ++k)
        for (std::size_t j = 0; j < n; ++j) balanced.gradients[k * n + j] *= s[j];
    const auto coefficients = seriesCoefficients(F, balanced, linearModes(field, x0).eigenvalues, 1 + J.magnitude);
    PolynomialDictionary dictionary;
    dictionary.coordinateDimension = n;
    dictionary.center = x0;
    dictionary.scale = s;
    for (std::size_t t = 0; t < table->size(); ++t)
        dictionary.exponents.insert(dictionary.exponents.end(), table->exponents(t), table->exponents(t) + n);
    return FunctionExpansion(std::move(dictionary), std::move(coefficients), FunctionDomain::physicalState(n));
}

FunctionExpansion principalContinuation(const std::vector<AnalyticExpression>& field, const std::vector<double>& x0,
                                        const LinearModes& modes, const std::vector<AnalyticExpression>& coordinates, std::size_t order) {
    const auto J = jacobianAt(field, x0);
    const std::size_t n = field.size(), m = modes.eigenvalues.size();
    if (n != 2 || coordinates.size() != 2 || !m || modes.gradients.size() != m * n)
        throw std::invalid_argument("principal continuation: a planar system, two coordinates and one gradient per mode");
    if (order < 2 || order > 40) throw std::invalid_argument("principal continuation: order must be between 2 and 40");
    for (const auto& l : modes.eigenvalues)
        if (l.imag() == 0 || std::abs(std::abs(l.imag()) - std::abs(modes.eigenvalues[0].imag())) > 1e-9 * std::abs(l))
            throw std::invalid_argument("principal continuation: the modes of one oscillation (a complex pair)");
    (void)principalSeries(field, x0, modes, 1);  // the linear parts are left eigenvectors
    std::vector<AnalyticExpression> q;
    for (const auto& e : coordinates) q.push_back(e - e.evaluate(x0.data()));
    std::vector<double> D(n * n);  // dq/dx at the equilibrium and its inverse
    for (std::size_t a = 0; a < n; ++a)
        for (std::size_t i = 0; i < n; ++i) D[a * n + i] = q[a].derivative(i).evaluate(x0.data());
    const double det = D[0] * D[3] - D[1] * D[2];
    if (!(std::abs(det) > 1e-12 * (std::abs(D[0] * D[3]) + std::abs(D[1] * D[2]))))
        throw std::invalid_argument("principal continuation: the coordinates are not independent at the equilibrium");
    const std::vector<double> I{D[3] / det, -D[1] / det, -D[2] / det, D[0] / det};
    // The state as a series in the coordinates: x <- x - D^-1 (q(x) - q), one more correct degree each time.
    const auto table = std::make_shared<const MonomialTable>(n, order);
    std::vector<Series> x;
    for (std::size_t i = 0; i < n; ++i) x.emplace_back(table, x0[i]);
    for (std::size_t i = 0; i < n; ++i) for (std::size_t a = 0; a < n; ++a) x[i].c[1 + a] = I[i * n + a];
    std::vector<json::Value> trees, rates;
    for (std::size_t a = 0; a < n; ++a) {
        trees.push_back(q[a].toJson());
        rates.push_back(q[a].flowDerivative(field).toJson());
    }
    for (std::size_t pass = 1; pass < order; ++pass) {
        std::vector<Series> miss;
        for (std::size_t a = 0; a < n; ++a) {
            miss.push_back(detail::evaluate(trees[a], x));
            miss.back().c[1 + a] -= 1.0;
        }
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t a = 0; a < n; ++a) x[i] = x[i] - miss[a] * Complex(I[i * n + a]);
    }
    std::vector<Series> F;  // the coordinates' rates
    for (std::size_t a = 0; a < n; ++a) {
        F.push_back(detail::evaluate(rates[a], x));
        F.back().c[0] = 0;
    }
    LinearModes local{modes.eigenvalues, std::vector<Complex>(m * n, 0)};
    for (std::size_t j = 0; j < m; ++j)
        for (std::size_t a = 0; a < n; ++a)
            for (std::size_t i = 0; i < n; ++i) local.gradients[j * n + a] += modes.gradients[j * n + i] * I[i * n + a];
    const auto psi = seriesCoefficients(F, local, linearModes(field, x0).eigenvalues, 1 + J.magnitude);
    // h(E): the angle average of ln(psi / linear part), degree by degree along rays, for the mode of positive frequency.
    const std::size_t size = table->size(), lead = modes.eigenvalues[0].imag() > 0 ? 0 : std::min<std::size_t>(1, m - 1);
    std::vector<Complex> h(order / 2);
    constexpr std::size_t angles = 512;
    for (std::size_t k = 0; k < angles; ++k) {
        const double angle = 2 * 3.14159265358979323846 * double(k) / double(angles), c = std::cos(angle), s = std::sin(angle);
        std::vector<Complex> part(order + 1), l(order, 0);
        for (std::size_t t = 0; t < size; ++t)
            part[table->degree(t)] += psi[lead * size + t] * std::pow(c, double(table->exponents(t)[0])) * std::pow(s, double(table->exponents(t)[1]));
        for (std::size_t d = 1; d < order; ++d) {  // ln(1 + sum g_d), g_d = part_{d+1} / part_1
            l[d] = part[d + 1] / part[1];
            for (std::size_t e = 1; e < d; ++e) l[d] -= double(e) * l[e] * part[d - e + 1] / part[1] / double(d);
        }
        for (std::size_t e = 1; 2 * e < order; ++e) h[e - 1] += l[2 * e] / double(angles);
    }
    if (modes.eigenvalues[lead].imag() < 0) for (auto& v : h) v = std::conj(v);
    while (!h.empty() && h.back() == Complex(0)) h.pop_back();
    // P = psi exp(-h(E)), truncated at the same order.
    Series energy(table);
    for (std::size_t a = 0; a < n; ++a) { std::size_t e[2]{0, 0}; e[a] = 2; energy.c[table->index(e)] = 1; }
    const auto factor = [&](bool conjugate) {
        Series sum(table);
        for (std::size_t k = h.size(); k-- > 0;) { sum.c[0] += conjugate ? std::conj(h[k]) : h[k]; sum = sum * energy; }
        return detail::exp(-sum);
    };
    const auto plain = factor(false), other = factor(true);
    std::vector<std::vector<Complex>> rows(m);
    std::vector<bool> conjugate(m);
    for (std::size_t j = 0; j < m; ++j) {
        conjugate[j] = modes.eigenvalues[j].imag() < 0;
        Series s(table);
        std::copy(psi.begin() + std::ptrdiff_t(j * size), psi.begin() + std::ptrdiff_t((j + 1) * size), s.c.begin());
        rows[j] = (s * (conjugate[j] ? other : plain)).c;
    }
    std::vector<std::vector<std::size_t>> orders;
    for (std::size_t t = 0; t < size; ++t) orders.push_back({table->exponents(t)[0], table->exponents(t)[1]});
    return detail::twistedExpansion({q, "monomial", orders, {1.0, 1.0}, h, 1.0}, rows, conjugate);
}
#else
std::vector<double> equilibriumNear(const std::vector<AnalyticExpression>&, std::vector<double>) {
    throw std::runtime_error("equilibrium series need the linear-algebra build");
}
LinearModes linearModes(const std::vector<AnalyticExpression>&, const std::vector<double>&) {
    throw std::runtime_error("equilibrium series need the linear-algebra build");
}
FunctionExpansion principalSeries(const std::vector<AnalyticExpression>&, const std::vector<double>&, const LinearModes&, std::size_t) {
    throw std::runtime_error("equilibrium series need the linear-algebra build");
}
FunctionExpansion principalContinuation(const std::vector<AnalyticExpression>&, const std::vector<double>&, const LinearModes&,
                                        const std::vector<AnalyticExpression>&, std::size_t) {
    throw std::runtime_error("equilibrium series need the linear-algebra build");
}
#endif

double seriesTail(const FunctionExpansion& series, std::size_t output, const double* x) {
    const auto& table = series.monomialTable();
    const auto n = table.coordinateDimension, features = table.featureCount();
    if (output >= series.outputCount()) throw std::invalid_argument("series tail: no such output");
    std::size_t order = 0;
    std::vector<std::size_t> degree(features);
    for (std::size_t f = 0; f < features; ++f) {
        for (std::size_t j = 0; j < n; ++j) degree[f] += table.exponents[f * n + j];
        order = std::max(order, degree[f]);
    }
    Complex value = 0, last = 0, before = 0;
    for (std::size_t f = 0; f < features; ++f) {
        double monomial = 1;
        for (std::size_t j = 0; j < n; ++j)
            for (std::size_t p = 0; p < table.exponents[f * n + j]; ++p) monomial *= (x[j] - table.center[j]) / table.scale[j];
        const auto term = series.coefficients()[output * features + f] * monomial;
        value += term;
        if (degree[f] == order) last += term;
        else if (degree[f] + 1 == order) before += term;
    }
    return (std::abs(last) + std::abs(before)) / std::max(std::abs(value), 1e-300);
}

}  // namespace dynsyslab::core
