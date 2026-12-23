#include <dynsyslab/core/BubbleTwist.hpp>
#include <dynsyslab/numerics/ParallelRows.hpp>

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <vector>

namespace dynsyslab::core {
namespace {
using numerics::Interval;
constexpr double kInf = std::numeric_limits<double>::infinity();

// x^e for x >= 0, increasing or decreasing in x; at x = 0 only for e > 0.
Interval power(Interval x, Interval e) {
    if (x.lo > 0) return exp(e * log(x));
    if (x.lo < 0 || !(e.lo > 0)) throw std::domain_error("power outside its domain");
    return x.hi > 0 ? Interval(0, exp(e * log(Interval(x.hi))).hi) : Interval(0.0);
}

// Truncated Taylor series with interval coefficients a[n] = f^(n) / n!.
using Series = std::vector<Interval>;
Series operator+(Series a, const Series& b) { for (std::size_t i = 0; i < a.size(); ++i) a[i] += b[i]; return a; }
Series operator*(const Series& a, const Series& b) {
    Series out(a.size());
    for (std::size_t n = 0; n < a.size(); ++n) for (std::size_t i = 0; i <= n; ++i) out[n] += a[i] * b[n - i];
    return out;
}
Series scaled(Interval s, Series a) { for (auto& x : a) x = s * x; return a; }
Series inverse(const Series& a) {
    Series b(a.size());
    b[0] = Interval(1) / a[0];
    for (std::size_t n = 1; n < a.size(); ++n) {
        Interval t(0.0);
        for (std::size_t i = 1; i <= n; ++i) t += a[i] * b[n - i];
        b[n] = -t / a[0];
    }
    return b;
}
// a^e = a0^e sum_n binom(e, n) (a / a0 - 1)^n
Series power(const Series& a, Interval e) {
    Series t(a.size()), term(a.size()), out(a.size());
    for (std::size_t i = 1; i < a.size(); ++i) t[i] = a[i] / a[0];
    term[0] = out[0] = 1;
    Interval binomial(1);
    for (std::size_t n = 1; n < a.size(); ++n) {
        binomial = binomial * (e - Interval(double(n - 1))) / Interval(double(n));
        term = term * t;
        out = out + scaled(binomial, term);
    }
    return scaled(power(a[0], e), out);
}
Series variable(Interval at, std::size_t order) { Series s(order + 1); s[0] = at; s[1] = 1; return s; }

struct Bubble {
    Interval k, c, one, a, k3;             // one = 1 + c; a = (1 + c) / (3 (kappa - 1)); k3 = 3 kappa
    Bubble(Interval kappa, Interval tension) : k(kappa), c(tension), one(Interval(1) + c), a(one / (Interval(3) * (k - 1))), k3(Interval(3) * k) {}

    Interval energy(Interval r) const {    // U(r), 0 at rest
        return a * (power(r, Interval(3) - k3) - 1) + (r * r * r - 1) / Interval(3) + c * (r * r - 1) / Interval(2);
    }
    Series potential(const Series& q) const {   // V(q) = U(r(q))
        const auto r = power(scaled(Interval(5) / Interval(2), q), Interval(2) / Interval(5));
        const auto square = r * r;
        auto out = scaled(a, power(r, Interval(3) - k3)) + scaled(Interval(1) / Interval(3), square * r) + scaled(c / Interval(2), square);
        out[0] = out[0] - a - Interval(1) / Interval(3) - c / Interval(2);
        return out;
    }
    // Beyond the reach, with s = 1 / r+: X''(r+) sqrt(r+) and U(r+) s^3.
    std::pair<Interval, Interval> large(Interval s) const {
        const auto gas = power(s, k3), cube = s * s * s;
        const auto p = one * gas - 1 - c * s;
        const auto u = a * (gas - cube) + (Interval(1) - cube) / Interval(3) + c * (s - cube) / Interval(2);
        const auto n = p * p + u * p + Interval(2) * u * s * (c - k3 * one * power(s, k3 - 1));
        return {-n / (p * p * p), u};
    }
    // The partner r- = t: X''(r-) t^(1/2 - 3 kappa) and U(r-) t^(3 kappa - 3).
    std::pair<Interval, Interval> small(Interval t) const {
        const auto gas = power(t, k3), film = power(t, k3 - 1), base = power(t, k3 - 3);
        const auto p = one - gas - c * film;
        const auto u = a * (Interval(1) - base) + (gas - base) / Interval(3) + c * (film - base) / Interval(2);
        const auto d = -k3 * one + c * film;
        return {-(p * p + u * p + Interval(2) * u * d) / (p * p * p), u};
    }
};

// Contains every r < 1 whose energy lies in [low, high]: U decreases there. Bisection in doubles, then a step to certified ends.
Interval partner(const Bubble& b, double low, double high) {
    const auto find = [&](double e, bool lower) {
        double x = 1e-300, y = 1 - 1e-15;
        for (int i = 0; i < 1200 && y - x > 4e-16 * y; ++i) {
            const double m = y / x > 4 ? std::sqrt(x) * std::sqrt(y) : 0.5 * (x + y);
            (b.energy(m).mid() > e ? x : y) = m;
        }
        double at = lower ? x : y;
        for (int i = 0; i < 4000; ++i) {
            const auto u = b.energy(at);
            if (lower ? u.lo > e : u.hi < e) return at;
            at = lower ? at * (1 - 2e-15) : std::min(1.0, at * (1 + 2e-15));
        }
        throw std::runtime_error("the partner radius of energy " + std::to_string(e) + " could not be enclosed");
    };
    return {find(high, true), find(low, false)};
}

// X'' = -u'' / u'^3 as a series in q, with u = +-sqrt(2 V).
Series secondDerivative(const Bubble& b, Interval q, bool right, std::size_t order) {
    auto u = power(scaled(2, b.potential(variable(q, order + 2))), Interval(1) / Interval(2));
    if (!right) u = scaled(-1, u);
    Series first(order + 1), second(order + 1);
    for (std::size_t n = 0; n <= order; ++n) {
        first[n] = u[n + 1] * Interval(double(n + 1));
        second[n] = u[n + 2] * Interval(double((n + 1) * (n + 2)));
    }
    return scaled(-1, second * inverse(first * first * first));
}
Interval secondDerivative(const Bubble& b, Interval r, bool right) {   // over a box of radii: a Taylor model of order 4
    constexpr std::size_t order = 4;
    const auto q = Interval(2) / Interval(5) * power(r, Interval(5) / Interval(2));
    const Interval centre(q.mid()), h = q - centre;
    const auto point = secondDerivative(b, centre, right, order), box = secondDerivative(b, q, right, order);
    auto sum = box[order];
    for (std::size_t n = order; n-- > 0;) sum = sum * h + point[n];
    return sum;
}

// X''' > 0 for |q - q0| <= delta, as 3 u''^2 - u' u''' > 0. u = x sqrt(2 V / x^2) is expanded at rest; the last
// coefficient is enclosed over the whole region (Lagrange). V(q0) = V'(q0) = 0 exactly, so the first two coefficients are left out.
void centre(const Bubble& b, double delta, BubbleTwistCertificate& out) {
    constexpr std::size_t order = 12, top = order + 3;
    const auto rest = Interval(2) / Interval(5);
    const Interval region(-delta, delta);
    const auto root = [&](Interval q, Interval x) {
        const auto v = b.potential(variable(q, top));
        Series phi(top + 1), linear(top + 1);
        for (std::size_t i = 0; i + 2 <= top; ++i) phi[i] = Interval(2) * v[i + 2];
        linear[0] = x; linear[1] = 1;
        return linear * power(phi, Interval(1) / Interval(2));
    };
    const auto point = root(rest, 0.0), wide = root(rest + region, region);
    const auto falling = [](std::size_t n, std::size_t j) { double f = 1; for (std::size_t i = 0; i < j; ++i) f *= double(n - i); return Interval(f); };
    const auto derivative = [&](std::size_t j, Interval x) {
        Interval sum = wide[order + 1] * falling(order + 1, j);
        for (std::size_t n = order + 1; n-- > j;) sum = sum * x + point[n] * falling(n, j);
        return sum;
    };
    out.centreMargin = kInf;
    const std::function<void(double, double, int)> check = [&](double x, double y, int depth) {
        const Interval box(x, y);
        const auto u1 = derivative(1, box), u2 = derivative(2, box), u3 = derivative(3, box), f = Interval(3) * u2 * u2 - u1 * u3;
        if (f.lo > 0 && u1.lo > 0) { out.centreMargin = std::min(out.centreMargin, f.lo); return; }
        if (depth > 25) throw std::runtime_error("the region around rest could not be certified near q - q0 = " + std::to_string(x));
        const double m = 0.5 * (x + y);
        check(x, m, depth + 1); check(m, y, depth + 1);
    };
    constexpr int pieces = 200;
    const auto edge = [&](int i) { return i == pieces ? delta : -delta + 2 * delta * i / pieces; };
    for (int i = 0; i < pieces; ++i) check(edge(i), edge(i + 1), 0);
    const auto energy = [&](double x) { return b.energy(power((rest + Interval(x)) * Interval(5) / Interval(2), Interval(2) / Interval(5))).lo; };
    out.centreEnergy = std::min(energy(-delta), energy(delta));
}

void middle(const Bubble& b, const BubbleTwistSettings& s, BubbleTwistCertificate& out) {
    double lo = 1, hi = 3;                 // begin inside the energies of the centre
    for (int i = 0; i < 200; ++i) { const double m = 0.5 * (lo + hi); (b.energy(m).hi <= out.centreEnergy ? lo : hi) = m; }
    if (!(lo > 1) || !(b.energy(lo).hi <= out.centreEnergy)) throw std::runtime_error("the regions do not meet");
    out.middleFrom = lo;
    const double ratio = std::log(s.reach / lo) / double(s.boxes);
    const auto edge = [&](std::size_t i) { return i == 0 ? lo : i == s.boxes ? s.reach : lo * std::exp(ratio * double(i)); };
    std::vector<double> margin(s.boxes, kInf);
    std::vector<std::size_t> boxes(s.boxes);
    std::vector<std::string> failure(s.boxes);
    numerics::parallelRows(s.boxes, [&](std::size_t i) {
        const std::function<void(double, double, int)> check = [&](double x, double y, int depth) {
            const Interval r(x, y);
            Interval d(-1, 1);
            ++boxes[i];
            try { d = secondDerivative(b, r, true) - secondDerivative(b, partner(b, b.energy(x).lo, b.energy(y).hi), false); }
            catch (const std::domain_error&) {}          // too wide a box
            if (d.lo > 0) { margin[i] = std::min(margin[i], d.lo); return; }
            if (depth > 40) throw std::runtime_error("the radii near " + std::to_string(x) + " could not be certified");
            const double m = std::sqrt(x * y);
            check(x, m, depth + 1); check(m, y, depth + 1);
        };
        try { check(edge(i), edge(i + 1), 0); } catch (const std::exception& e) { failure[i] = e.what(); }
    }, s.threads);
    for (const auto& f : failure) if (!f.empty()) throw std::runtime_error(f);
    out.middleMargin = *std::min_element(margin.begin(), margin.end());
    for (const auto n : boxes) out.middleBoxes += n;
}

// r+ >= reach: X''(r+) > X''(r-) follows from A(s) > s^e (U(r-) t^(3k-3) / (U(r+) s^3))^m B(t), m = (3k - 1/2) / (3k - 3), e = 3m - 1/2.
void tail(const Bubble& b, double reach, BubbleTwistCertificate& out) {
    const auto half = Interval(0.5), m = (b.k3 - half) / (b.k3 - 3), e = Interval(3) * m - half;
    const double energy = b.energy(reach).lo, last = numerics::roundUp(1 / reach);
    out.tailPartner = partner(b, energy, energy).hi;
    constexpr int pieces = 200;
    double left = kInf, below = kInf, above = -kInf, right = -kInf;
    for (int i = 0; i < pieces; ++i) {
        const auto piece = [&](double end) { return Interval(end * i / pieces, i + 1 == pieces ? end : end * (i + 1) / pieces); };
        const auto [x, u] = b.large(piece(last));
        const auto [y, v] = b.small(piece(out.tailPartner));
        left = std::min(left, x.lo); below = std::min(below, u.lo);
        right = std::max(right, y.hi); above = std::max(above, v.hi);
    }
    if (!(below > 0) || !(left > 0)) throw std::runtime_error("the tail beyond radius " + std::to_string(reach) + " could not be certified");
    out.tailLeft = left;
    out.tailRight = (power(Interval(last), e) * power(Interval(std::max(above, 0.0)) / Interval(below), m) * Interval(std::max(right, 0.0))).hi;
    if (!(out.tailLeft > out.tailRight)) throw std::runtime_error("the tail beyond radius " + std::to_string(reach) + " could not be certified");
}
}  // namespace

numerics::Interval rationalInterval(const std::string& text) {
    const auto number = [&](const std::string& part) {
        std::size_t used = 0;
        double value = 0;
        try { value = std::stod(part, &used); } catch (const std::exception&) {}
        if (!used || used != part.size() || !std::isfinite(value)) throw std::invalid_argument("not a number or a fraction: " + text);
        // Exact for an integer below 2^53; a decimal fraction is within one step of its double.
        const bool exact = part.find_first_not_of("+-0123456789") == std::string::npos && std::abs(value) < 9007199254740992.0;
        return exact ? Interval(value) : Interval(numerics::roundDown(value), numerics::roundUp(value));
    };
    const auto slash = text.find('/');
    return slash == std::string::npos ? number(text) : number(text.substr(0, slash)) / number(text.substr(slash + 1));
}

BubbleTwistCertificate certifyBubbleTwist(Interval kappa, Interval c, const BubbleTwistSettings& settings) {
    if (!(kappa.lo > 1) || !(c.lo >= 0)) throw std::invalid_argument("bubble twist: kappa must exceed 1 and c must not be negative");
    if (!(settings.centre > 0 && settings.centre < 0.2) || !(settings.reach > 3 && std::isfinite(settings.reach)) || !settings.boxes)
        throw std::invalid_argument("bubble twist: the centre must lie in (0, 0.2), the reach above 3, and there must be boxes");
    BubbleTwistCertificate out;
    const Bubble bubble(kappa, c);
    try {
        centre(bubble, settings.centre, out);
        middle(bubble, settings, out);
        tail(bubble, settings.reach, out);
        out.proved = true;
    } catch (const std::exception& error) { out.failure = error.what(); }
    return out;
}

}  // namespace dynsyslab::core
