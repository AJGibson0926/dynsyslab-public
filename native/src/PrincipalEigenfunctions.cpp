// Principal eigenfunctions on a basin: values along the flow, and their expansion (PrincipalEigenfunctions.hpp).
#include <dynsyslab/core/PrincipalEigenfunctions.hpp>

#include <dynsyslab/core/BasisFunctions.hpp>
#include <dynsyslab/core/Integrator.hpp>
#include <dynsyslab/numerics/LeastSquares.hpp>

#include "TwistedExpansion.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

using Complex = std::complex<double>;
constexpr double kPi = 3.14159265358979323846;

// A record with the continuation that takes it to where every mode's series can be trusted.
struct Path {
    std::vector<double> time, states;
    std::size_t own{};      // samples of the record itself
    std::size_t trusted{};  // the first sample with a trusted series
};

Path followed(ODESystem& system, const FreeRecord& record, const FunctionExpansion& series, const PrincipalFitOptions& options,
              double slowest) {
    const std::size_t n = system.descriptor().stateDimension, m = series.outputCount();
    Path path{record.time, record.states, record.time.size(), 0};
    if (path.own < 2 || path.states.size() != path.own * n)
        throw std::invalid_argument("principal eigenfunctions: a record needs at least two states of the system");
    const auto trusted = [&](std::size_t k) {
        for (std::size_t j = 0; j < m; ++j)
            if (!(seriesTail(series, j, path.states.data() + k * n) <= options.seriesTolerance)) return false;
        return true;
    };
    // The earliest sample of the final run of trusted ones.
    std::size_t first = path.own;
    while (first > 0 && trusted(first - 1)) --first;
    if (first < path.own) { path.trusted = first; return path; }
    const double step = (path.time.back() - path.time.front()) / double(path.own - 1);
    const double limit = options.maximumTime > 0 ? options.maximumTime : std::max(10.0, 400 / slowest);
    for (double used = 0; used < limit;) {
        const double length = std::max(20 * step, std::min(limit / 20, 2 / slowest));
        IntegrationOptions io;
        io.initialTime = 0;
        io.finalTime = std::ceil(length / step) * step;
        io.outputStep = step;
        io.relativeTolerance = 1e-12;
        io.absoluteTolerance = 1e-14;
        io.method = IntegrationMethod::dormandPrince853;
        const std::vector<double> start(path.states.end() - std::ptrdiff_t(n), path.states.end());
        const auto solved = integrate(system, start, 1, io);
        const double origin = path.time.back();
        for (std::size_t k = 1; k < solved.sampleCount; ++k) {
            path.time.push_back(origin + solved.time[k]);
            path.states.insert(path.states.end(), solved.state(0, k), solved.state(0, k) + n);
            if (trusted(path.time.size() - 1)) { path.trusted = path.time.size() - 1; return path; }
        }
        used += io.finalTime;
    }
    throw std::invalid_argument("principal eigenfunctions: a record does not reach the neighbourhood of the equilibrium where the "
                                "power series holds; is it in another basin of attraction, or the series order too low?");
}

// All exponent tuples of `count` coordinates with total degree <= degree.
std::vector<std::vector<std::size_t>> products(std::size_t count, std::size_t degree) {
    std::vector<std::vector<std::size_t>> out;
    std::vector<std::size_t> e(count, 0);
    const auto visit = [&](auto&& self, std::size_t at, std::size_t left) -> void {
        if (at == count) { out.push_back(e); return; }
        for (std::size_t k = 0; k <= left; ++k) { e[at] = k; self(self, at + 1, left - k); }
        e[at] = 0;
    };
    visit(visit, 0, degree);
    return out;
}

// The crossings of the q_1 axis by one path: position along it and ln(psi / linear part) there, by interpolation
// of degree 5 in the angle between the samples.
void axisCrossings(const std::vector<double>& coordinate, const std::vector<Complex>& winding, std::vector<double>& position,
                   std::vector<Complex>& value) {
    constexpr std::size_t width = 6;
    const auto count = winding.size();
    if (count < width) return;
    std::vector<double> angle(count);
    for (std::size_t k = 0; k < count; ++k) {
        angle[k] = std::atan2(coordinate[2 * k + 1], coordinate[2 * k]);
        if (k) angle[k] += 2 * kPi * std::round((angle[k - 1] - angle[k]) / (2 * kPi));
    }
    for (std::size_t k = 0; k + 1 < count; ++k) {
        const double turn = std::round((angle[k] + angle[k + 1]) / (2 * kPi)), target = turn * kPi;
        if ((angle[k] - target) * (angle[k + 1] - target) > 0 || angle[k + 1] == target) continue;  // counted once
        const auto first = std::min(k < width / 2 ? 0 : k - (width / 2 - 1), count - width);
        double radius = 0;
        Complex l = 0;
        for (std::size_t i = first; i < first + width; ++i) {
            double weight = 1;
            for (std::size_t j = first; j < first + width; ++j) if (j != i) weight *= (target - angle[j]) / (angle[i] - angle[j]);
            radius += weight * std::hypot(coordinate[2 * i], coordinate[2 * i + 1]);
            l += weight * winding[i];
        }
        if (!std::isfinite(radius) || !std::isfinite(std::abs(l))) continue;
        position.push_back(std::fmod(std::abs(turn), 2.0) == 0 ? radius : -radius);
        value.push_back(l);
    }
}

// Derivative of T_n at zero.
double chebyshevSlopeAtZero(std::size_t n) { return n % 2 ? double(n) * (n % 4 == 1 ? 1.0 : -1.0) : 0.0; }

}  // namespace

PrincipalFit fitPrincipalEigenfunctions(ODESystem& system, const std::vector<double>& equilibrium,
                                        const std::vector<FreeRecord>& records,
                                        const std::vector<AnalyticExpression>& coordinates, const PrincipalFitOptions& options) {
    const auto field = system.driftExpressions();
    const std::size_t n = system.descriptor().stateDimension;
    if (field.size() != n)
        throw std::invalid_argument("principal eigenfunctions: " + system.descriptor().identifier + " does not give its equations as expressions");
    if (records.empty()) throw std::invalid_argument("principal eigenfunctions need a record");
    if (!options.sampleStride || options.degree < 1) throw std::invalid_argument("principal eigenfunctions: degree and sample stride must be at least 1");
    const auto x0 = equilibriumNear(field, equilibrium);
    const auto modes = linearModes(field, x0);
    const std::size_t m = modes.eigenvalues.size();
    double slowest = INFINITY;
    for (const auto& l : modes.eigenvalues) {
        if (!(l.real() < -1e-9 * (1 + std::abs(l))))
            throw std::invalid_argument("principal eigenfunctions: the equilibrium does not attract (an eigenvalue with real part "
                                        + std::to_string(l.real()) + "); the flow does not extend the series there");
        slowest = std::min(slowest, -l.real());
    }
    const auto series = principalSeries(field, x0, modes, options.seriesOrder);

    // The coordinates, zero at the equilibrium.
    const bool planarPair = n == 2 && modes.eigenvalues[0].imag() != 0;
    std::vector<AnalyticExpression> q;
    if (coordinates.empty()) {
        std::vector<AnalyticExpression> d;
        for (std::size_t i = 0; i < n; ++i) d.push_back(AnalyticExpression::state(n, i) - x0[i]);
        if (planarPair)
            for (const bool imaginary : {false, true}) {
                auto e = AnalyticExpression::constant(0, n);
                for (std::size_t i = 0; i < n; ++i) e = e + d[i] * (imaginary ? modes.gradients[i].imag() : modes.gradients[i].real());
                q.push_back(e);
            }
        else q = d;
    } else {
        if (coordinates.size() != n) throw std::invalid_argument("principal eigenfunctions: give one coordinate per state component");
        for (const auto& e : coordinates) {
            if (e.stateDimension() != n) throw std::invalid_argument("principal eigenfunctions: coordinates are functions of the state");
            q.push_back(e - e.evaluate(x0.data()));
        }
    }
    const bool twist = options.twist && planarPair;

    // w = v dq/dx at the equilibrium: the gradient v of psi in the coordinates.
    std::vector<Complex> transposed(n * n), right(n * m);
    for (std::size_t a = 0; a < n; ++a)
        for (std::size_t i = 0; i < n; ++i) transposed[i * n + a] = q[a].derivative(i).evaluate(x0.data());
    for (std::size_t j = 0; j < m; ++j)
        for (std::size_t i = 0; i < n; ++i) right[i * m + j] = modes.gradients[j * n + i];
    const auto v = numerics::solveLeastSquares(transposed, n, n, right, m);  // coordinate x mode
    for (std::size_t j = 0; j < m; ++j)
        for (std::size_t i = 0; i < n; ++i) {
            Complex back = -right[i * m + j];
            for (std::size_t a = 0; a < n; ++a) back += transposed[i * n + a] * v[a * m + j];
            if (!(std::abs(back) <= 1e-8 * (1 + std::abs(right[i * m + j]))))
                throw std::invalid_argument("principal eigenfunctions: the coordinates are not smooth independent functions at the equilibrium");
        }

    PrincipalFit out{x0, modes, series, series, twist, records.size(), 0, {}, {}, 0, 0, {}, {}, {}};
    // Values of every mode at every sample of every record, and the samples of the fit.
    std::vector<double> Q;                        // fit sample x coordinate
    std::vector<Complex> psi;                     // fit sample x mode
    std::vector<double> axis;                     // crossings of the q_1 axis, and ln(psi_0 / linear part) there,
    std::vector<Complex> axisLogarithm;           // followed continuously along the path
    for (const auto& record : records) {
        const auto path = followed(system, record, series, options, slowest);
        if (path.trusted >= path.own) ++out.continued;
        out.samplesOf.push_back(path.own);
        const auto at = series.evaluate(path.states.data() + path.trusted * n);
        std::vector<Complex> value(path.own * m);
        for (std::size_t k = 0; k < path.own; ++k)
            for (std::size_t j = 0; j < m; ++j)
                value[k * m + j] = k > path.trusted ? series.evaluate(j, path.states.data() + k * n)
                                                    : std::exp(modes.eigenvalues[j] * (path.time[k] - path.time[path.trusted])) * at[j];
        std::vector<double> coordinate(path.time.size() * n);
        std::vector<Complex> winding(twist ? path.time.size() : 0);
        for (std::size_t k = 0; k < path.time.size(); ++k)
            for (std::size_t a = 0; a < n; ++a) coordinate[k * n + a] = q[a].evaluate(path.states.data() + k * n);
        if (twist) {  // backwards from the trusted sample: ln psi is exactly linear in time, arg of the linear part is unwrapped
            const auto linear = [&](std::size_t k) {
                Complex z = 0;
                for (std::size_t a = 0; a < n; ++a) z += v[a * m] * coordinate[k * n + a];
                return z;
            };
            for (std::size_t k = path.trusted + 1; k < path.own; ++k) winding[k] = std::log(value[k * m] / linear(k));
            Complex z = linear(path.trusted);
            winding[path.trusted] = std::log(at[0] / z);
            for (std::size_t k = path.trusted; k-- > 0;) {
                const auto next = linear(k);
                const auto change = std::log(next / z);
                if (std::abs(change.imag()) > 0.8 * kPi)
                    throw std::invalid_argument("principal eigenfunctions: the samples are too far apart to follow the phase of the "
                                                "oscillation; give a smaller sample interval, or settings \"twist\": false");
                winding[k] = winding[k + 1] + modes.eigenvalues[0] * (path.time[k] - path.time[k + 1]) - change;
                z = next;
            }
            axisCrossings(coordinate, winding, axis, axisLogarithm);
        }
        for (std::size_t k = 0; k < path.own; k += options.sampleStride) {
            if (k > path.trusted && std::abs(value[k * m]) < 1e-3 * std::abs(value[0])) break;  // the rest repeats the equilibrium
            Q.insert(Q.end(), coordinate.begin() + std::ptrdiff_t(k * n), coordinate.begin() + std::ptrdiff_t((k + 1) * n));
            psi.insert(psi.end(), value.begin() + std::ptrdiff_t(k * m), value.begin() + std::ptrdiff_t((k + 1) * m));
        }
        out.values.insert(out.values.end(), value.begin(), value.end());
    }
    std::size_t samples = Q.size() / n;
    if (samples > options.maximumSamples)
        throw std::invalid_argument("principal eigenfunctions: " + std::to_string(samples) + " samples; raise settings \"sample_stride\" (at most "
                                    + std::to_string(options.maximumSamples) + ")");
    out.scale.assign(n, 0);
    for (std::size_t k = 0; k < samples; ++k)
        for (std::size_t a = 0; a < n; ++a) out.scale[a] = std::max(out.scale[a], std::abs(Q[k * n + a]));
    if (twist) out.scale.assign(n, *std::max_element(out.scale.begin(), out.scale.end()));
    for (double s : out.scale) if (!(s > 0)) throw std::invalid_argument("principal eigenfunctions: the records do not move in every coordinate");

    // The twist: h(E) = sum_{k>=1} c_k (E / top)^k. Along the q_1 axis ln(psi / linear part) is a smooth function of
    // q_1; its even part is a smooth function of E, free of the part that oscillates around each orbit.
    std::vector<double> energy(samples);
    double top = 0;
    for (std::size_t k = 0; k < samples; ++k) {
        for (std::size_t a = 0; a < n; ++a) energy[k] += Q[k * n + a] * Q[k * n + a];
        top = std::max(top, energy[k]);
    }
    std::vector<Complex> h;
    const auto twistAt = [&](double E) {
        Complex sum = 0;
        for (std::size_t k = h.size(); k-- > 0;) sum = (sum + h[k]) * (E / top);
        return sum;
    };
    if (twist) {
        const auto degree = std::min(options.twistDegree, axis.size() / 6);
        if (!degree)
            throw std::invalid_argument("principal eigenfunctions: the records turn too few times around the equilibrium to find the twist; "
                                        "give longer or more records, or settings \"twist\": false");
        const std::size_t columns = 2 * degree;
        std::vector<double> A(axis.size() * columns), b(axis.size() * 2);
        for (std::size_t s = 0; s < axis.size(); ++s) {
            double power = 1;
            for (std::size_t k = 0; k < columns; ++k) A[s * columns + k] = (power *= axis[s] / std::sqrt(top));
            b[2 * s] = axisLogarithm[s].real();
            b[2 * s + 1] = axisLogarithm[s].imag();
        }
        const auto c = numerics::solveLeastSquares(A, axis.size(), columns, b, 2);
        for (std::size_t k = 1; k <= degree; ++k) h.emplace_back(c[2 * (2 * k - 1)], c[2 * (2 * k - 1) + 1]);
    }

    // The fit of each mode with a nonnegative frequency; a conjugate mode is its partner's conjugate.
    const auto orders = products(n, options.degree);
    const std::size_t K = orders.size();
    std::vector<std::size_t> fitted, held;
    for (std::size_t s = 0; s < samples; ++s) (s % 5 == 4 ? held : fitted).push_back(s);
    const std::size_t pins = n + 1;
    if (fitted.size() + pins < K) throw std::invalid_argument("principal eigenfunctions: fewer samples than terms; lower settings \"degree\" or give more records");
    std::vector<double> basisValues(samples * K);
    for (std::size_t s = 0; s < samples; ++s)
        for (std::size_t t = 0; t < K; ++t) {
            double value = 1;
            for (std::size_t a = 0; a < n; ++a) value *= basis::chebyshev(orders[t][a], Q[s * n + a] / out.scale[a]);
            basisValues[s * K + t] = value;
        }
    std::vector<std::vector<Complex>> solution(m);
    out.heldOutError.assign(m, 0);
    out.heldOutWorst.assign(m, 0);
    out.fitSamples = fitted.size();
    out.heldOutSamples = held.size();
    for (std::size_t j = 0; j < m; ++j) {
        if (j && modes.eigenvalues[j].imag() < 0 && std::abs(modes.eigenvalues[j] - std::conj(modes.eigenvalues[j - 1])) < 1e-8 * (1 + std::abs(modes.eigenvalues[j]))) {
            solution[j] = solution[j - 1];
            for (auto& c : solution[j]) c = std::conj(c);
            out.heldOutError[j] = out.heldOutError[j - 1];
            out.heldOutWorst[j] = out.heldOutWorst[j - 1];
            continue;
        }
        double largest = 0;
        for (std::size_t s = 0; s < samples; ++s) largest = std::max(largest, std::abs(psi[s * m + j]));
        const double floor = 1e-2 * largest;  // relative accuracy everywhere but at the zero
        const std::size_t rows = fitted.size() + pins;
        std::vector<double> A(rows * K), b(rows * 2);
        for (std::size_t r = 0; r < fitted.size(); ++r) {
            const auto s = fitted[r];
            const auto factor = twist ? std::exp(twistAt(energy[s])) : Complex(1);
            const double weight = std::abs(factor) / (floor + std::abs(psi[s * m + j]));
            for (std::size_t t = 0; t < K; ++t) A[r * K + t] = weight * basisValues[s * K + t];
            const auto target = weight * psi[s * m + j] / factor;
            b[2 * r] = target.real();
            b[2 * r + 1] = target.imag();
        }
        // psi(x*) = 0 and its gradient, weighted as 10^3 samples at the floor.
        const double heavy = 1e3 * std::sqrt(double(fitted.size())) / floor;
        for (std::size_t p = 0; p < pins; ++p) {
            const auto r = fitted.size() + p;
            for (std::size_t t = 0; t < K; ++t) {
                double value = heavy;
                for (std::size_t a = 0; a < n; ++a)
                    value *= p && a == p - 1 ? chebyshevSlopeAtZero(orders[t][a]) : basis::chebyshev(orders[t][a], 0.0);
                A[r * K + t] = value;
            }
            const auto target = p ? heavy * v[(p - 1) * m + j] * out.scale[p - 1] : Complex(0);
            b[2 * r] = target.real();
            b[2 * r + 1] = target.imag();
        }
        const auto c = numerics::solveLeastSquares(A, rows, K, b, 2);
        solution[j].resize(K);
        for (std::size_t t = 0; t < K; ++t) solution[j][t] = {c[2 * t], c[2 * t + 1]};
        double error = 0, norm = 0;
        for (const auto s : held) {
            Complex value = 0;
            for (std::size_t t = 0; t < K; ++t) value += solution[j][t] * basisValues[s * K + t];
            if (twist) value *= std::exp(twistAt(energy[s]));
            const auto exact = psi[s * m + j];
            error += std::norm(value - exact);
            norm += std::norm(exact);
            out.heldOutWorst[j] = std::max(out.heldOutWorst[j], std::abs(value - exact) / std::max(std::abs(exact), 1e-300));
        }
        out.heldOutError[j] = norm > 0 ? std::sqrt(error / norm) : 0;
    }

    std::vector<bool> conjugate;
    for (const auto& l : modes.eigenvalues) conjugate.push_back(l.imag() < 0);
    out.functions = detail::twistedExpansion({q, "chebyshev", orders, out.scale, h, top}, solution, conjugate);
    return out;
}

}  // namespace dynsyslab::core
