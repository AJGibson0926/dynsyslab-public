// Minimum-phase reading (Bode 1945) and Levy's rational fit (Levy 1959) of a sampled frequency response
// (FrequencyResponseFit.hpp). Ports research/krom-loops-2026-12-05/minphase.py and plantzero.py.
#include <dynsyslab/core/FrequencyResponseFit.hpp>

#include <dynsyslab/numerics/Eigensystem.hpp>
#include <dynsyslab/numerics/LeastSquares.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

constexpr double kPi = 3.14159265358979323846;

void checkGrid(const std::vector<double>& w, const std::vector<std::complex<double>>& h, std::size_t minimum) {
    if (w.size() != h.size() || w.size() < minimum)
        throw std::invalid_argument("frequency response needs matching frequencies and values, at least "
                                    + std::to_string(minimum) + " samples");
    for (std::size_t k = 0; k < w.size(); ++k)
        if (!(w[k] > 0) || (k && !(w[k] > w[k - 1])) || !(std::abs(h[k]) > 0))
            throw std::invalid_argument("frequency response needs a strictly increasing positive grid and nonzero values");
}

// Bode's integral at w0 by the trapezoid rule on u = ln(w / w0), the slope extended at both ends.
double bodePhase(const std::vector<double>& w, const std::vector<std::complex<double>>& h, double w0, double decades) {
    const std::size_t n = w.size();
    std::vector<double> u(n), g(n), s(n);
    for (std::size_t k = 0; k < n; ++k) { u[k] = std::log(w[k] / w0); g[k] = std::log(std::abs(h[k])); }
    for (std::size_t k = 0; k < n; ++k) {  // central differences, one-sided at the ends (numpy.gradient)
        const auto a = k ? k - 1 : 0, b = k + 1 < n ? k + 1 : n - 1;
        s[k] = (g[b] - g[a]) / (u[b] - u[a]);
    }
    const std::size_t edge = std::min<std::size_t>(20, n / 2);
    double low = 0, high = 0;
    for (std::size_t k = 0; k < edge; ++k) { low += s[k]; high += s[n - 1 - k]; }
    low /= double(edge); high /= double(edge);
    const double du = (u.back() - u.front()) / double(n - 1), span = decades * std::log(10.0);
    std::vector<double> uu, ss;
    for (double x = u.front() - span; x < u.front() - 0.5 * du; x += du) { uu.push_back(x); ss.push_back(low); }
    uu.insert(uu.end(), u.begin(), u.end()); ss.insert(ss.end(), s.begin(), s.end());
    for (double x = u.back() + du; x < u.back() + span; x += du) { uu.push_back(x); ss.push_back(high); }
    const auto kernel = [](double x) { return std::log(1.0 / std::tanh(std::max(std::abs(x), 1e-9) / 2.0)); };
    double integral = 0;
    for (std::size_t k = 1; k < uu.size(); ++k)
        integral += 0.5 * (ss[k] * kernel(uu[k]) + ss[k - 1] * kernel(uu[k - 1])) * (uu[k] - uu[k - 1]);
    return integral / kPi;
}

}  // namespace

MinimumPhaseReading minimumPhaseReading(const std::vector<double>& w, const std::vector<std::complex<double>>& h,
                                        double w0, double decades) {
    checkGrid(w, h, 40);
    if (!(w0 >= w.front() && w0 <= w.back())) throw std::invalid_argument("minimum-phase reading frequency is outside the grid");
    std::vector<double> phase(w.size());
    phase[0] = std::arg(h[0]);
    for (std::size_t k = 1; k < w.size(); ++k) {  // unwrap
        double step = std::arg(h[k]) - std::arg(h[k - 1]);
        step -= 2 * kPi * std::round(step / (2 * kPi));
        phase[k] = phase[k - 1] + step;
    }
    // The branch: the measured phase agrees with the minimum phase at the lowest frequency up to 2 pi k.
    const double shift = 2 * kPi * std::round((phase[0] - bodePhase(w, h, w.front(), decades)) / (2 * kPi));
    const auto at = static_cast<std::size_t>(std::min_element(w.begin(), w.end(),
        [&](double a, double b) { return std::abs(a - w0) < std::abs(b - w0); }) - w.begin());
    MinimumPhaseReading out;
    out.frequency = w[at];
    out.measuredPhase = phase[at] - shift;
    out.minimumPhase = bodePhase(w, h, w[at], decades);
    out.excessPhase = out.minimumPhase - out.measuredPhase;
    out.equivalentDelay = out.excessPhase / w[at];
    return out;
}

std::vector<std::complex<double>> polynomialRoots(std::vector<double> c) {
    while (!c.empty() && c.front() == 0.0) c.erase(c.begin());
    if (c.size() < 2) return {};
    const std::size_t n = c.size() - 1;
    std::vector<double> companion(n * n, 0.0);
    for (std::size_t j = 0; j < n; ++j) companion[j] = -c[j + 1] / c[0];
    for (std::size_t i = 1; i < n; ++i) companion[i * n + i - 1] = 1.0;
    return numerics::eigensystem(companion, n, false).eigenvalues;
}

RationalFit levyRationalFit(const std::vector<double>& w, const std::vector<std::complex<double>>& h,
                            std::size_t nn, std::size_t nd, double maximumFrequency) {
    checkGrid(w, h, 2);
    if (nd < 1 || nn > 12 || nd > 12) throw std::invalid_argument("rational fit degrees must be 0..12 (denominator at least 1)");
    // Unknowns [a_{nd-1} .. a_0, b_nn .. b_0] of D = s^nd + sum a_k s^k, N = sum b_k s^k:
    //   H (s^nd + sum a_k s^k) = N   ->   sum a_k H s^k - sum b_k s^k = -H s^nd.
    const std::size_t unknowns = nd + nn + 1;
    std::vector<double> A, y;
    std::vector<std::size_t> used;
    for (std::size_t k = 0; k < w.size(); ++k) if (maximumFrequency <= 0 || w[k] <= maximumFrequency) used.push_back(k);
    if (used.size() * 2 < unknowns) throw std::invalid_argument("rational fit has fewer samples than unknowns");
    std::vector<double> realRows, imagRows, realY, imagY;
    for (const auto k : used) {
        const std::complex<double> s(0.0, w[k]);
        const double weight = 1.0 / std::abs(std::pow(s, double(nd)) + 1.0);
        std::vector<std::complex<double>> row;
        for (std::size_t p = nd; p-- > 0;) row.push_back(weight * h[k] * std::pow(s, double(p)));
        for (std::size_t p = nn + 1; p-- > 0;) row.push_back(-weight * std::pow(s, double(p)));
        const auto rhs = -weight * h[k] * std::pow(s, double(nd));
        for (const auto& x : row) { realRows.push_back(x.real()); imagRows.push_back(x.imag()); }
        realY.push_back(rhs.real()); imagY.push_back(rhs.imag());
    }
    A = realRows; A.insert(A.end(), imagRows.begin(), imagRows.end());
    y = realY; y.insert(y.end(), imagY.begin(), imagY.end());
    const auto x = numerics::solveLeastSquares(A, 2 * used.size(), unknowns, y, 1);
    RationalFit out;
    out.denominator.push_back(1.0);
    out.denominator.insert(out.denominator.end(), x.begin(), x.begin() + nd);
    out.numerator.assign(x.begin() + nd, x.end());
    out.zeros = polynomialRoots(out.numerator);
    out.poles = polynomialRoots(out.denominator);
    out.samples = used.size();
    const auto horner = [](const std::vector<double>& c, std::complex<double> s) {
        std::complex<double> v = 0; for (const auto a : c) v = v * s + a; return v; };
    for (const auto k : used) {
        const std::complex<double> s(0.0, w[k]);
        out.maximumRelativeError = std::max(out.maximumRelativeError,
            std::abs(horner(out.numerator, s) / horner(out.denominator, s) - h[k]) / std::abs(h[k]));
    }
    return out;
}

}  // namespace dynsyslab::core
