// The map families of core/MapCascade.hpp: one step with its derivatives (MapFamilyStep.hpp), the family names, and the
// double-double constants. Families: logistic, quadratic, sine, quartic-quadratic (Feigenbaum 1978, J. Stat. Phys. 19:25);
// Henon (Henon 1976, Commun. Math. Phys. 50:69), its variable-Jacobian variant, and the dissipative standard map (Chirikov
// 1979, Phys. Rep. 52:263; Zaslavsky 1978, Phys. Lett. A 69:145).
#include "MapFamilyStep.hpp"

#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace detail::mapcascade {

Eval evaluate(const MapFamily& f, const Vec& z, DD a) {
    Eval e;
    const DD x = z[0];
    switch (f.kind) {
        case MapFamilyKind::Logistic:
            e.z[0] = a * x * (DD(1) - x);
            e.J[0][0] = a * (DD(1) - DD(2) * x);
            e.fa[0] = x * (DD(1) - x);
            e.dJdz[0][0][0] = DD(-2) * a;
            e.dJda[0][0] = DD(1) - DD(2) * x;
            break;
        case MapFamilyKind::Quadratic:
        case MapFamilyKind::QuarticQuadratic: {
            const DD x2 = x * x, eps(f.kind == MapFamilyKind::Quadratic ? 0.0 : f.epsilon);
            e.z[0] = DD(1) - a * x2 + eps * x2 * x2;
            e.J[0][0] = DD(-2) * a * x + DD(4) * eps * x2 * x;
            e.fa[0] = -x2;
            e.dJdz[0][0][0] = DD(-2) * a + DD(12) * eps * x2;
            e.dJda[0][0] = DD(-2) * x;
            break;
        }
        case MapFamilyKind::Sine: {
            DD s, c;
            numerics::sinCos(numerics::kDoubleDoublePi * x, s, c);
            const DD pi = numerics::kDoubleDoublePi;
            e.z[0] = a * s;
            e.J[0][0] = a * pi * c;
            e.fa[0] = s;
            e.dJdz[0][0][0] = -(a * pi * pi * s);
            e.dJda[0][0] = pi * c;
            break;
        }
        case MapFamilyKind::Henon:
            e.z[0] = DD(1) - a * x * x + z[1];
            e.z[1] = DD(f.b) * x;
            e.J[0][0] = DD(-2) * a * x; e.J[0][1] = DD(1); e.J[1][0] = DD(f.b);
            e.fa[0] = -(x * x);
            e.dJdz[0][0][0] = DD(-2) * a;
            e.dJda[0][0] = DD(-2) * x;
            break;
        case MapFamilyKind::HenonVariable: {   // (1 - a x^2 + y, -b x + epsilon x^2)
            const DD eps(f.epsilon);
            e.z[0] = DD(1) - a * x * x + z[1];
            e.z[1] = eps * x * x - DD(f.b) * x;
            e.J[0][0] = DD(-2) * a * x; e.J[0][1] = DD(1); e.J[1][0] = DD(2) * eps * x - DD(f.b);
            e.fa[0] = -(x * x);
            e.dJdz[0][0][0] = DD(-2) * a;
            e.dJdz[0][1][0] = DD(2) * eps;
            e.dJda[0][0] = DD(-2) * x;
            break;
        }
        case MapFamilyKind::StandardDissipative: {   // y' = b y + a sin x, x' = x + y'
            DD s, c;
            numerics::sinCos(x, s, c);
            const DD y1 = DD(f.b) * z[1] + a * s;
            e.z[0] = x + y1;
            e.z[1] = y1;
            e.J[0][0] = DD(1) + a * c; e.J[0][1] = DD(f.b);
            e.J[1][0] = a * c;         e.J[1][1] = DD(f.b);
            e.fa[0] = s; e.fa[1] = s;
            e.dJdz[0][0][0] = -(a * s); e.dJdz[0][1][0] = -(a * s);
            e.dJda[0][0] = c; e.dJda[1][0] = c;
            break;
        }
    }
    return e;
}

// A difference of states, the angle (standard map's x) reduced modulo 2 pi.
DD difference(const MapFamily& f, DD d, std::size_t i) {
    if (!f.angular() || i != 0) return d;
    const DD twoPi = numerics::kDoubleDoublePi * DD(2);
    return d - twoPi * DD(std::round(d.toDouble() / twoPi.toDouble()));
}

}  // namespace detail::mapcascade

using namespace detail::mapcascade;

double MapFamily::criticalPoint() const {
    return kind == MapFamilyKind::Logistic || kind == MapFamilyKind::Sine ? 0.5 : 0.0;
}

MapFamilyKind mapFamilyKind(const std::string& name) {
    if (name == "logistic") return MapFamilyKind::Logistic;
    if (name == "quadratic") return MapFamilyKind::Quadratic;
    if (name == "sine") return MapFamilyKind::Sine;
    if (name == "quartic_quadratic") return MapFamilyKind::QuarticQuadratic;
    if (name == "henon") return MapFamilyKind::Henon;
    if (name == "henon_variable") return MapFamilyKind::HenonVariable;
    if (name == "standard_dissipative") return MapFamilyKind::StandardDissipative;
    throw std::invalid_argument("map family must be logistic, quadratic, sine, quartic_quadratic, henon, henon_variable or "
                                "standard_dissipative");
}

std::vector<DD> mapStep(const MapFamily& family, const std::vector<DD>& z, DD a) {
    if (z.size() != family.dimension()) throw std::invalid_argument("map step: state dimension");
    Vec v{};
    for (std::size_t i = 0; i < z.size(); ++i) v[i] = z[i];
    const Vec w = evaluate(family, v, a).z;
    return {w.begin(), w.begin() + std::ptrdiff_t(z.size())};
}

DD parseDoubleDouble(const std::string& s) {
    DD value(0);
    int exponent = 0;
    bool fraction = false, negative = false;
    std::size_t i = 0;
    if (i < s.size() && (s[i] == '-' || s[i] == '+')) negative = s[i++] == '-';
    for (; i < s.size(); ++i) {
        const char ch = s[i];
        if (ch == '.') { fraction = true; continue; }
        if (ch == 'e' || ch == 'E') { exponent += std::stoi(s.substr(i + 1)); break; }
        if (ch < '0' || ch > '9') throw std::invalid_argument("parseDoubleDouble: not a decimal number");
        value = value * DD(10) + DD(double(ch - '0'));
        if (fraction) --exponent;
    }
    DD scale(1);
    for (int k = 0; k < std::abs(exponent); ++k) scale = scale * DD(10);
    value = exponent < 0 ? value / scale : value * scale;
    return negative ? -value : value;
}

DD feigenbaumDelta() { return parseDoubleDouble("4.6692016091029906718532038204662"); }

}  // namespace dynsyslab::core
