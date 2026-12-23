// The maps of the transfer-operator module (core/TransferOperator.hpp): the interval-map catalogue (IntervalMaps.hpp), an
// analytic expanding circle map with known resonances (the degree-2 Blaschke product of Slipantschuk, Bandtlow & Just 2013,
// Nonlinearity 26:3231), the analytic Anosov torus map with known resonances (Slipantschuk, Bandtlow & Just 2017,
// Nonlinearity 30:2667, eq. (1)-(3) and Theorem 1.1), Arnold's cat map and the Henon map (Henon 1976, Commun. Math. Phys.
// 50:69); and the 1-D preimages that every 1-D discretization uses.
#include <dynsyslab/core/TransferOperator.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
constexpr double kPi = 3.141592653589793238462643383279502884;
constexpr double kTwoPi = 2 * kPi;

double value(const std::map<std::string, double>& p, const std::string& key, double fallback) {
    const auto it = p.find(key);
    return it == p.end() ? fallback : it->second;
}
double frac(double x) { return x - std::floor(x); }

// arg(1 - mu e^{-2 pi i x}) / pi: the periodic part of the lift of z b_mu(z) and of z^2 (b_mu(z)/z), where
// b_mu(z) = (z - mu)/(1 - conj(mu) z) and b_mu(z)/z = w / conj(w), w = 1 - mu conj(z), Re w > 0 on the circle.
double blaschkePhase(std::complex<double> mu, double x) {
    return std::arg(1.0 - mu * std::polar(1.0, -kTwoPi * x)) / kPi;
}
// d/dx of x + blaschkePhase: the angular derivative of b_mu on the circle, (1 - |mu|^2)/|e^{2 pi i x} - mu|^2.
double blaschkeSlope(std::complex<double> mu, double x) {
    return (1 - std::norm(mu)) / std::norm(std::polar(1.0, kTwoPi * x) - mu);
}

TransferMap fromIntervalMap(const std::string& name, const std::map<std::string, double>& parameters) {
    TransferMap m;
    m.name = name; m.parameters = parameters;
    m.interval.emplace(name, parameters);
    const IntervalMap& im = *m.interval;
    m.kind = im.circle() ? "circle" : "interval";
    m.label = intervalMapDescriptor(name).label;
    m.reference = intervalMapDescriptor(name).reference;
    m.parameters = im.parameters();
    m.lower = im.lower(); m.upper = im.upper();
    m.f = [im](double x) { return im.apply(x); };
    m.df = [im](double x) { return im.derivative(x); };
    if (im.circle()) {
        m.lift = [im](double x) { return im.lift(x); };
        m.degree = static_cast<int>(std::lround(im.lift(1.0 - 1e-15) - im.lift(0.0)));
    }
    if (!im.finitelyManyLaps()) throw std::invalid_argument("transfer operator: " + name + " has infinitely many laps");
    m.laps.push_back(m.lower);
    for (const double c : im.cuts()) m.laps.push_back(c);
    m.laps.push_back(m.upper);
    if (name == "doubling_map") {   // b x mod 1 on analytic functions of [0, 1]: eigenvalues b^-k (Bernoulli polynomials)
        for (int k = 0; k < 40; ++k) m.exactResonances.emplace_back(std::pow(im.parameter("b"), -k), 0.0);
        m.exactGeometry = "interval";
        m.exactSource = "b^{-k} with the Bernoulli polynomials on analytic functions of [0,1] (Mayer 1980; Ruelle 1976)";
    }
    return m;
}

TransferMap blaschkeCircle(const std::map<std::string, double>& parameters) {
    TransferMap m;
    m.name = "blaschke_circle"; m.kind = "circle"; m.label = "Blaschke product z (z - mu)/(1 - conj(mu) z)";
    m.reference = "Slipantschuk, Bandtlow & Just 2013, Nonlinearity 26:3231";
    const double r = value(parameters, "r", 0.5), alpha = value(parameters, "alpha", 0.7);
    if (!(r >= 0 && r < 1)) throw std::invalid_argument("blaschke_circle: r = |mu| must lie in [0, 1)");
    m.parameters = {{"r", r}, {"alpha", alpha}};
    const auto mu = std::polar(r, alpha);
    m.lift = [mu](double x) { return 2 * x + blaschkePhase(mu, x); };
    m.f = [mu](double x) { return frac(2 * x + blaschkePhase(mu, x)); };
    m.df = [mu](double x) { return 1 + blaschkeSlope(mu, x); };
    m.degree = 2;
    m.laps.push_back(0);
    for (int k = 1; k <= 3; ++k) {   // the lift crosses an integer at most twice in [0, 1)
        const double level = std::floor(m.lift(0)) + k;
        if (!(m.lift(1 - 1e-15) > level)) break;
        double a = 0, b = 1;
        for (int i = 0; i < 80; ++i) { const double c = 0.5 * (a + b); (m.lift(c) < level ? a : b) = c; }
        m.laps.push_back(0.5 * (a + b));
    }
    m.laps.push_back(1);
    // The Koopman operator has the eigenvalues B'(0)^n = (-mu)^n at the attracting fixed point 0 of the disc and their
    // conjugates at infinity (Koenigs); the transfer operator, its adjoint, the same set (closed under conjugation).
    m.exactResonances.emplace_back(1.0, 0.0);
    for (int n = 1; n <= 30; ++n) {
        const auto z = std::pow(-mu, n);
        m.exactResonances.push_back(z);
        if (std::abs(z.imag()) > 1e-14 * std::abs(z)) m.exactResonances.push_back(std::conj(z));
    }
    m.exactSource = "{1} and (-mu)^n, (-conj mu)^n, n >= 1 (Slipantschuk, Bandtlow & Just 2013)";
    m.exactGeometry = "circle";
    return m;
}

void torusCommon(TransferMap& m) {
    m.kind = "torus"; m.box = {0, 1, 0, 1}; m.linear = {2, 1, 1, 1};
}

TransferMap anosovTorus(const std::map<std::string, double>& parameters, bool linearOnly) {
    TransferMap m;
    torusCommon(m);
    const double r = linearOnly ? 0 : value(parameters, "r", 0.4), alpha = linearOnly ? 0 : value(parameters, "alpha", 0.3);
    if (!(r >= 0 && r < 1)) throw std::invalid_argument("anosov_torus: r = |lambda| must lie in [0, 1)");
    m.name = linearOnly ? "cat_map" : "anosov_torus";
    m.label = linearOnly ? "Arnold's cat map (2x + y, x + y)" : "analytic Anosov map (z1 b(z1) z2, b(z1) z2)";
    m.reference = linearOnly ? "Arnold & Avez 1968, Ergodic Problems of Classical Mechanics"
                             : "Slipantschuk, Bandtlow & Just 2017, Nonlinearity 30:2667";
    if (!linearOnly) m.parameters = {{"r", r}, {"alpha", alpha}};
    const auto lambda = std::polar(r, alpha);
    // Lift (SBJ eq. 2 in turns): x1' = 2 x1 + x2 + h(x1), x2' = x1 + x2 + h(x1), h(x) = arg(1 - lambda e^{-2 pi i x})/pi.
    m.step = [lambda](const Point2& x, double s) {
        const double h = blaschkePhase(s * lambda, x[0]);
        return Point2{2 * x[0] + x[1] + h, x[0] + x[1] + h};
    };
    m.jacobian = [lambda](const Point2& x, double s) {
        const double dh = blaschkeSlope(s * lambda, x[0]) - 1;
        return std::array<double, 4>{2 + dh, 1, 1 + dh, 1};
    };
    m.exactResonances.emplace_back(1.0, 0.0);
    if (r > 0)
        for (int n = 1; n <= 30; ++n) {
            const auto z = std::pow(-lambda, n);
            m.exactResonances.push_back(z);
            if (std::abs(z.imag()) > 1e-14 * std::abs(z)) m.exactResonances.push_back(std::conj(z));
        }
    m.exactSource = linearOnly ? "{1} (and 0) on anisotropic spaces: the cat map's Fourier modes leave every finite set"
                               : "{1} and (-lambda)^n, (-conj lambda)^n, n >= 1 (SBJ 2017, Theorem 1.1)";
    return m;
}

TransferMap henon(const std::map<std::string, double>& parameters) {
    TransferMap m;
    m.name = "henon_map"; m.kind = "plane"; m.label = "Henon map (1 - a x^2 + y, b x)";
    m.reference = "Henon 1976, Commun. Math. Phys. 50:69";
    const double a = value(parameters, "a", 1.4), b = value(parameters, "b", 0.3);
    m.parameters = {{"a", a}, {"b", b}};
    m.step = [a, b](const Point2& x, double) { return Point2{1 - a * x[0] * x[0] + x[1], b * x[0]}; };
    m.jacobian = [a, b](const Point2& x, double) { return std::array<double, 4>{-2 * a * x[0], 1, b, 0}; };
    m.box = {-1.5, 1.5, -0.45, 0.45};
    return m;
}
}  // namespace

Point2 TransferMap::image(const Point2& x) const {
    Point2 y = step(x, 1.0);
    if (kind == "torus") return {frac(y[0]), frac(y[1])};
    if (wrapX) y[0] = box[0] + frac((y[0] - box[0]) / (box[1] - box[0])) * (box[1] - box[0]);
    return y;
}

std::vector<std::string> transferMapNames() {
    std::vector<std::string> names;
    for (const auto& d : intervalMapCatalogue()) names.push_back(d.identifier);
    for (const char* n : {"blaschke_circle", "anosov_torus", "cat_map", "henon_map"}) names.emplace_back(n);
    return names;
}

TransferMap transferMap(const std::string& name, const std::map<std::string, double>& parameters) {
    if (name == "blaschke_circle") return blaschkeCircle(parameters);
    if (name == "anosov_torus") return anosovTorus(parameters, false);
    if (name == "cat_map") return anosovTorus(parameters, true);
    if (name == "henon_map") return henon(parameters);
    if (isIntervalMap(name)) return fromIntervalMap(name, parameters);
    throw std::invalid_argument("transfer operator: unknown map " + name);
}

std::string functionSpaceLabel(const FunctionSpace& s) {
    char buffer[96];
    if (s.kind == "bv") return "L^1 / BV";
    if (s.kind == "l2") return "L^2";
    if (s.kind == "ck") { std::snprintf(buffer, sizeof buffer, "C^%g", s.order); return buffer; }
    if (s.kind == "sobolev") { std::snprintf(buffer, sizeof buffer, "H^%g", s.order); return buffer; }
    if (s.kind == "analytic") { std::snprintf(buffer, sizeof buffer, "analytic (radius %g)", s.radius); return buffer; }
    if (s.kind == "anisotropic") {
        if (s.radius > 0) std::snprintf(buffer, sizeof buffer, "anisotropic analytic (a = %g)", s.radius);
        else std::snprintf(buffer, sizeof buffer, "anisotropic H^{%g,-%g}", s.order, s.order);
        return buffer;
    }
    throw std::invalid_argument("unknown function space " + s.kind + " (bv, analytic, ck, l2, sobolev, anisotropic)");
}

namespace transfer_detail {
std::vector<std::pair<double, double>> preimages(const TransferMap& map, double x) {
    std::vector<std::pair<double, double>> out;
    for (std::size_t k = 0; k + 1 < map.laps.size(); ++k) {
        double a = map.laps[k], b = map.laps[k + 1];
        const double eps = 1e-13 * (b - a);
        const double fa = map.f(a + eps), fb = map.f(b - eps);
        const double lo = std::min(fa, fb), hi = std::max(fa, fb), pad = 1e-11 * (map.upper - map.lower);
        if (x < lo - pad || x > hi + pad) continue;
        const bool rising = fb > fa;
        a += eps; b -= eps;
        for (int i = 0; i < 64; ++i) { const double c = 0.5 * (a + b); ((map.f(c) < x) == rising ? a : b) = c; }
        const double y = 0.5 * (a + b);
        const double d = std::abs(map.df(y));
        if (d > 0 && std::isfinite(d)) out.emplace_back(y, 1 / d);
    }
    return out;
}
}  // namespace transfer_detail

}  // namespace dynsyslab::core
