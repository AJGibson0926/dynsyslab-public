#include "LiuShapeModes.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

// Equations and references: LiuShapeModes.hpp and research/bubble-shape-derivation/DERIVATION.md.
namespace dynsyslab::core::detail::liu {
namespace {

using Complex = std::complex<double>;
constexpr double kPi = 3.14159265358979323846;

double bendingFactor(const Parameters& p, int k) { return k * k + k - 1.0 + p.bendingRatio; }

// Modified spherical Bessel function k_n(z) = sqrt(pi/(2z)) K_{n+1/2}(z), from its finite sum (DLMF 10.49.12).
Complex besselK(int n, Complex z) {
    Complex sum = 0.0, term = 1.0;
    double factor = 1.0;  // (n+j)! / (j! (n-j)!)
    for (int j = 0; j <= n; ++j) {
        if (j > 0) factor *= double(n + j) * double(n - j + 1) / double(j);
        sum += factor * term;
        term /= 2.0 * z;
    }
    return kPi / (2.0 * z) * std::exp(-z) * sum;
}

// At-rest stress-balance entries of mode k, without the vorticity terms (DERIVATION.md sec. 4).
struct RestRows { Complex na, nb, ta, tb; };
RestRows restRows(const Parameters& p, int k, Complex s) {
    const double r = p.radius0, mu = p.viscosity, gs = p.shearModulus, gb = p.bendingModulus, ms = p.shellViscosity;
    const double cc = bendingFactor(p, k), c0 = k * k + k - 1.0, kk = k * (k + 1.0);
    RestRows rows;
    rows.na = p.density * r / (k + 1.0) * s * s + 2.0 * (k + 2.0) * mu / r * s
        + (k + 2.0) * (k - 1.0) * p.surfaceTension / (r * r) + 12.0 * gs / (r * r)
        + gb * kk * cc / std::pow(r, 4) + 4.0 * ms * s / (r * r);
    rows.nb = -(6.0 * kk * gs / (r * r) + gb * kk * cc / std::pow(r, 4) + 2.0 * ms * kk * s / (r * r));
    rows.ta = mu * (2.0 * k + 4.0) * s / r + 6.0 * (k + 1.0) * gs / (r * r) + gb * (k + 1.0) * cc / std::pow(r, 4)
        + 2.0 * ms * (k + 1.0) * s / (r * r);
    rows.tb = -(gs * (k + 1.0) / (r * r) * (3.0 * kk + (k - 1.0) * (k + 2.0)) + gb * (k + 1.0) * cc / std::pow(r, 4)
        + 2.0 * ms * (k + 1.0) * c0 * s / (r * r));
    return rows;
}

Complex exactDeterminant(const Parameters& p, int k, Complex s) {
    const double r = p.radius0, mu = p.viscosity;
    const Complex q = std::sqrt(s * p.density / mu);
    const Complex tr = q * r * besselK(k, q * r), moment = std::pow(r, 1.0 - k) * besselK(k - 1, q * r);
    const auto rows = restRows(p, k, s);
    Complex m[3][3] = {
        {rows.na, rows.nb, k * mu * tr / r - 2.0 * k * (k + 1.0) * mu * std::pow(r, k - 2.0) * moment},
        {rows.ta, rows.tb, -mu * (k + 1.0) * (tr / r + 2.0 * std::pow(r, k - 2.0) * moment)},
        {s / (k + 1.0), s, -std::pow(r, k - 1.0) * moment}};
    for (auto& row : m) {  // row scaling keeps the determinant O(1)
        double big = 0.0;
        for (const auto& v : row) big = std::max(big, std::abs(v));
        if (big > 0.0) for (auto& v : row) v /= big;
    }
    return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
}

// Polynomials in s of degree <= 4, ascending coefficients.
using Poly = std::array<Complex, 5>;
Poly multiply(const std::array<Complex, 3>& a, const std::array<Complex, 3>& b) {
    Poly out{};
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) out[i + j] += a[i] * b[j];
    return out;
}

// Roots of a polynomial by the Durand-Kerner (Weierstrass) iteration (Kerner 1966, Numer. Math. 8:290).
std::vector<Complex> polynomialRoots(std::vector<Complex> c) {
    while (c.size() > 1 && std::abs(c.back()) == 0.0) c.pop_back();
    const std::size_t n = c.size() - 1;
    for (auto& v : c) v /= c.back();
    std::vector<Complex> z(n);
    for (std::size_t i = 0; i < n; ++i) z[i] = std::pow(Complex(0.4, 0.9), double(i));
    for (int it = 0; it < 500; ++it) {
        double change = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            Complex value = 0.0, denominator = 1.0;
            for (std::size_t j = n + 1; j-- > 0;) value = value * z[i] + c[j];
            for (std::size_t j = 0; j < n; ++j) if (j != i) denominator *= z[i] - z[j];
            const Complex step = value / denominator;
            z[i] -= step;
            change = std::max(change, std::abs(step) / std::max(1.0, std::abs(z[i])));
        }
        if (change < 1e-15) break;
    }
    return z;
}

}  // namespace

double gasPressure0(const Parameters& p) {
    return p.ambientPressure - p.vaporPressure + 2.0 * p.surfaceTension / p.radius0;
}

double radialAcceleration(const Parameters& p, double radius, double velocity, double controlPressure) {
    const double r0 = p.radius0;
    const double liquid = gasPressure0(p) * std::pow(r0 / radius, 3.0 * p.kappa) + p.vaporPressure
        - 2.0 * p.surfaceTension / radius - 4.0 * p.viscosity * velocity / radius
        - (p.ambientPressure + controlPressure)
        - 2.0 * p.shearModulus * (std::pow(radius, 6) - std::pow(r0, 6)) / std::pow(radius, 7)
        - 4.0 * p.shellViscosity * velocity / (radius * radius);
    return (liquid / p.density - 1.5 * velocity * velocity) / radius;
}

RadialLinear radialLinearization(const Parameters& p) {
    const double r0 = p.radius0;
    return {(3.0 * p.kappa * gasPressure0(p) - 2.0 * p.surfaceTension / r0 + 12.0 * p.shearModulus / r0)
                / (p.density * r0 * r0),
            4.0 * p.viscosity / (p.density * r0 * r0) + 4.0 * p.shellViscosity / (p.density * r0 * r0 * r0)};
}

Closure closure(const Parameters& p, int k, double modeFrequency, double radius) {
    const double nu = p.viscosity / p.density;
    return {std::sqrt(modeFrequency / (2.0 * nu)) + k / radius, 1.0 / std::sqrt(2.0 * nu * modeFrequency)};
}

std::array<double, 2> shapeAcceleration(const Parameters& p, int k, double modeFrequency,
                                        double R, double Rd, double Rdd, const ShapeState& s) {
    const double mu = p.viscosity, rho = p.density, r0 = p.radius0, gs = p.shearModulus;
    const double gb = p.bendingModulus, ms = p.shellViscosity, gam = p.surfaceTension;
    const double cc = bendingFactor(p, k), c0 = k * k + k - 1.0, kk = k * (k + 1.0);
    const double R2 = R * R, R6 = std::pow(R, 6), R06 = std::pow(r0, 6), R8 = std::pow(R, 8);
    const auto [c1, c2] = closure(p, k, modeFrequency, R);
    const double a = s.a, ad = s.ad, b = s.b, bd = s.bd;
    const double tau0 = gs * (1.0 - R06 / R6) + 2.0 * ms * Rd / R;
    // No slip (exact): R^(k-1) I = V. Its time derivative without the unknown accelerations:
    const double V = bd - Rd * b / R + (ad + 2.0 * a * Rd / R) / (k + 1.0);
    const double Vdot0 = -Rdd * b / R - Rd * bd / R + Rd * Rd * b / R2
        + (2.0 * ad * Rd / R + 2.0 * a * Rdd / R - 2.0 * a * Rd * Rd / R2) / (k + 1.0);
    const double tr0 = R * (c1 * V + c2 * Vdot0);  // T(R) = tr0 + R c2 (add/(k+1) + bdd)
    const double membraneN = gs / R8 * (2.0 * (R6 - 7.0 * R06) * a + 6.0 * kk * R06 * b)
        - gb / std::pow(R, 4) * kk * cc * (a - b) - 2.0 * ms / (R * R2) * (-4.0 * a * Rd + 2.0 * R * ad + kk * (Rd * b - R * bd));
    const double membraneT = gs * (k + 1.0) / R8 * ((R6 - 7.0 * R06) * a + (3.0 * kk * R06 + (k - 1.0) * (k + 2.0) * R6) * b)
        - gb / std::pow(R, 4) * (k + 1.0) * cc * (a - b) + 2.0 * ms * (k + 1.0) / (R * R2) * (2.0 * a * Rd - R * ad + c0 * (R * bd - Rd * b));
    // Normal balance (corrected Liu & Wang 2016 eq. 2.11; J dropped; R^(k-2) I = V/R):
    const double n0 = (3.0 * rho * Rd / (k + 1.0) + 2.0 * (k + 2.0) * mu / R) * ad
        + (-(k - 1.0) / (k + 1.0) * rho * Rdd + (k + 2.0) * (k - 1.0) * gam / R2 + 4.0 * (k - 1.0) * mu * Rd / R2) * a
        + k * mu * tr0 / R - 2.0 * kk * mu * V / R + kk * tau0 * a / R2 - membraneN;
    const double na = rho * R / (k + 1.0) + k * mu * c2 / (k + 1.0), nb = k * mu * c2;
    // Tangential balance (corrected eq. 2.12):
    const double t0 = mu * ((2.0 * k + 4.0) * ad / R - (2.0 * k - 2.0) * a * Rd / R2 - (k + 1.0) * tr0 / R
        - 2.0 * (k + 1.0) * V / R) + (k + 1.0) * tau0 * a / R2 - membraneT;
    const double ta = -mu * c2, tb = -mu * (k + 1.0) * c2;
    const double det = na * tb - nb * ta;  // = -mu c2 rho R, never zero
    return {(-n0 * tb + nb * t0) / det, (-na * t0 + ta * n0) / det};
}

double undampedShapeFrequency(const Parameters& p, int k) {
    const double r = p.radius0, cc = bendingFactor(p, k), gs = p.shearModulus, gb = p.bendingModulus;
    const double base = (k - 1.0) * (k + 1.0) * (k + 2.0) / (p.density * r * r * r);
    const double denom = cc * gb + 2.0 * (2.0 * k * k + 2.0 * k - 1.0) * gs * r * r;
    const double membrane = denom > 0.0
        ? 2.0 * gs * ((2.0 * k * k + 2.0 * k - 3.0) * cc * gb + 6.0 * gs * r * r) / denom : 0.0;
    return std::sqrt(std::max(0.0, base * (p.surfaceTension + membrane)));
}

Complex exactShapeEigenvalue(const Parameters& p, int k, Complex guess) {
    Complex s = guess;
    for (int it = 0; it < 80; ++it) {
        const Complex h = 1e-7 * std::abs(s);
        const Complex d = exactDeterminant(p, k, s);
        const Complex dd = (exactDeterminant(p, k, s + h) - exactDeterminant(p, k, s - h)) / (2.0 * h);
        const Complex step = d / dd;
        s -= step;
        if (!std::isfinite(s.real()) || !std::isfinite(s.imag())) break;
        if (std::abs(step) < 1e-13 * std::abs(s)) return s;
    }
    throw std::runtime_error("Liu model: the exact shape eigenvalue did not converge");
}

std::vector<Complex> modelShapeEigenvalues(const Parameters& p, int k, double modeFrequency) {
    const double r = p.radius0, mu = p.viscosity;
    const auto [c1, c2] = closure(p, k, modeFrequency, r);
    const double w = modeFrequency;  // scale s = w z so the coefficients are O(1)
    // Each entry is a quadratic in z: [z^0, z^1, z^2].
    auto rows = [&](Complex z) { return restRows(p, k, z * w); };
    auto quad = [&](auto pick) {  // exact quadratic from three samples
        const Complex f0 = pick(rows(0.0)), f1 = pick(rows(1.0)), fm = pick(rows(-1.0));
        return std::array<Complex, 3>{f0, (f1 - fm) / 2.0, (f1 + fm) / 2.0 - f0};
    };
    auto na = quad([](const RestRows& x) { return x.na; }), nb = quad([](const RestRows& x) { return x.nb; });
    auto ta = quad([](const RestRows& x) { return x.ta; }), tb = quad([](const RestRows& x) { return x.tb; });
    // Vorticity terms with T(R) = R (c1 + c2 s) V, V = s (a/(k+1) + b), R^(k-2) I = V/R:
    const double kp = k + 1.0;
    na[1] += (k * mu * c1 / kp - 2.0 * k * mu / r) * w; na[2] += k * mu * c2 * w * w / kp;
    nb[1] += (k * mu * c1 - 2.0 * k * kp * mu / r) * w; nb[2] += k * mu * c2 * w * w;
    ta[1] -= mu * (c1 + 2.0 / r) * w;                    ta[2] -= mu * c2 * w * w;
    tb[1] -= mu * kp * (c1 + 2.0 / r) * w;               tb[2] -= mu * kp * c2 * w * w;
    const Poly left = multiply(na, tb), right = multiply(nb, ta);
    std::vector<Complex> c(5);
    for (int i = 0; i < 5; ++i) c[i] = left[i] - right[i];
    auto roots = polynomialRoots(c);
    for (auto& z : roots) z *= w;
    std::sort(roots.begin(), roots.end(), [](Complex x, Complex y) {
        return x.imag() != y.imag() ? x.imag() > y.imag() : x.real() > y.real(); });
    return roots;
}

}  // namespace dynsyslab::core::detail::liu
