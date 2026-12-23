// Validated jets of the period map of the driven sine oscillator (OscillatorJets.hpp).
#include <dynsyslab/core/OscillatorJets.hpp>

#include <cmath>
#include <stdexcept>
#include <vector>

namespace dynsyslab::core {
namespace {
using numerics::Interval;
using numerics::IMat2;
using numerics::IVec2;
using numerics::Jet;
using numerics::JetSpace;
using numerics::Mat2;

struct Params { Jet beta, amplitude; };

// Time-Taylor coefficients 0..n (each a jet) of the solution through the jets (x0, v0) at time t (an interval: valid for every
// time in it): x_{k+1} = v_k / (k+1), v_{k+1} = (-beta v_k - a s_k + kappa A omega^k / k! cos^{(k)}(omega t + phi)) / (k+1).
struct Series { std::vector<Jet> x, v; };
Series series(const OscillatorBox& o, const Jet& x0, const Jet& v0, const Params& p, Interval t, std::size_t n) {
    const JetSpace& s = *x0.space;
    Series out;
    out.x.assign(n + 1, Jet(s));
    out.v.assign(n + 1, Jet(s));
    std::vector<Jet> sn(n + 1, Jet(s)), cs(n + 1, Jet(s));
    out.x[0] = x0;
    out.v[0] = v0;
    const Interval theta = Interval(o.omega) * t + Interval(o.phase);
    const Interval cf = numerics::cos(theta), sf = numerics::sin(theta);
    Interval scale(o.kappa);   // kappa omega^k / k!
    for (std::size_t k = 0; k < n; ++k) {
        if (k == 0) numerics::sinCos(x0, sn[0], cs[0]);
        else {
            Jet ss(s), cc(s);
            for (std::size_t i = 1; i <= k; ++i) {
                const Jet ix = Interval(double(i)) * out.x[i];
                ss += ix * cs[k - i];
                cc += ix * sn[k - i];
            }
            const Interval inv = Interval(1) / Interval(double(k));
            sn[k] = inv * ss;
            cs[k] = -(inv * cc);
        }
        const Interval phase = k % 4 == 0 ? cf : k % 4 == 1 ? -sf : k % 4 == 2 ? -cf : sf;
        const Interval inv = Interval(1) / Interval(double(k + 1));
        out.x[k + 1] = inv * out.v[k];
        out.v[k + 1] = inv * (-(p.beta * out.v[k]) - Interval(o.a) * sn[k] + (scale * phase) * p.amplitude);
        scale = scale * Interval(o.omega) / Interval(double(k + 1));
    }
    return out;
}

Jet horner(const std::vector<Jet>& coef, std::size_t n, Interval h) {
    Jet acc = coef[n];
    for (std::size_t k = n; k-- > 0;) acc = h * acc + coef[k];
    return acc;
}

Mat2 orthonormalBasis(const Mat2& m) {   // Gram-Schmidt on the columns; the identity if degenerate
    double c0[2] = {m[0], m[2]}, c1[2] = {m[1], m[3]};
    const double n0 = std::hypot(c0[0], c0[1]);
    if (!(n0 > 0)) return {1, 0, 0, 1};
    c0[0] /= n0; c0[1] /= n0;
    const double d = c0[0] * c1[0] + c0[1] * c1[1];
    c1[0] -= d * c0[0]; c1[1] -= d * c0[1];
    const double n1 = std::hypot(c1[0], c1[1]);
    if (!(n1 > 0)) return {c0[0], -c0[1], c0[1], c0[0]};
    return {c0[0], c1[0] / n1, c0[1], c1[1] / n1};
}

IMat2 linearPart(const std::array<Jet, 2>& f) {
    return {f[0][1], f[0][2], f[1][1], f[1][2]};
}

struct StepResult { IVec2 center; std::array<Jet, 2> jet; };

// One step from t0 by h: phi_h(center) for every parameter in the box, and the jet of phi_h at every point of X.
StepResult step(const OscillatorBox& o, const JetSpace& s, int variables, Interval t0, Interval h, const IVec2& X,
                const std::array<double, 2>& center) {
    const Interval H(0, h.hi), T = t0 + H;
    Params p{variables == 4 ? Jet::variable(s, o.beta, 2) : Jet::constant(s, o.beta),
             variables == 4 ? Jet::variable(s, o.amplitude, 3) : Jet::constant(s, o.amplitude)};
    const Jet x0 = Jet::variable(s, X[0], 0), v0 = Jet::variable(s, X[1], 1);
    const Interval force = Interval(o.kappa) * numerics::cos(Interval(o.omega) * T + Interval(o.phase));
    // A priori enclosure of the jet of the flow over [0, h] (Picard-Lindeloef in jet space).
    auto picard = [&](const Jet& x, const Jet& v, Jet& nx, Jet& nv) {
        Jet sn(s), cs(s);
        numerics::sinCos(x, sn, cs);
        nx = x0 + H * v;
        nv = v0 + H * (-(p.beta * v) - Interval(o.a) * sn + force * p.amplitude);
    };
    Jet bx(s), bv(s);
    picard(x0, v0, bx, bv);
    bx = numerics::inflate(bx, 0.5, 1e-13);
    bv = numerics::inflate(bv, 0.5, 1e-13);
    bool ok = false;
    for (int it = 0; it < 60 && !ok; ++it) {
        Jet nx(s), nv(s);
        picard(bx, bv, nx, nv);
        if (numerics::interiorSubset(nx, bx) && numerics::interiorSubset(nv, bv)) { bx = nx; bv = nv; ok = true; }
        else {   // epsilon-inflation of the coefficients that are not yet inside (inflating all of them feeds back)
            for (int i = 0; i < s.size; ++i) {
                if (!numerics::interiorSubset(nx[i], bx[i])) bx[i] = numerics::inflate(numerics::hull(bx[i], nx[i]), 0.2, 1e-13);
                if (!numerics::interiorSubset(nv[i], bv[i])) bv[i] = numerics::inflate(numerics::hull(bv[i], nv[i]), 0.2, 1e-13);
            }
        }
    }
    if (!ok) throw std::runtime_error("oscillator jets: no a priori enclosure; use more steps per period");
    const std::size_t n = o.order;
    const Series r = series(o, bx, bv, p, T, n + 1);
    Interval hn(1);
    for (std::size_t k = 0; k <= n; ++k) hn = hn * h;
    StepResult out;
    // The centre's image: scalar series (degree 0) with the parameters' intervals.
    const JetSpace& scalar = JetSpace::get(1, 0);
    const Series c = series(o, Jet::constant(scalar, Interval(center[0])), Jet::constant(scalar, Interval(center[1])),
                            Params{Jet::constant(scalar, o.beta), Jet::constant(scalar, o.amplitude)}, t0, n);
    out.center = {horner(c.x, n, h)[0] + r.x[n + 1][0] * hn, horner(c.v, n, h)[0] + r.v[n + 1][0] * hn};
    const Series d = series(o, x0, v0, p, t0, n);
    out.jet = {horner(d.x, n, h) + hn * r.x[n + 1], horner(d.v, n, h) + hn * r.v[n + 1]};
    return out;
}

LohnerSet advance(const LohnerSet& set, const StepResult& st) {
    const IMat2 jb = numerics::multiply(linearPart(st.jet), set.basis);
    LohnerSet out;
    out.center = {st.center[0].mid(), st.center[1].mid()};
    out.basis = orthonormalBasis(numerics::midpoint(jb));
    const IMat2 qi = numerics::inverseEnclosure(out.basis);
    const IVec2 shift{st.center[0] - out.center[0], st.center[1] - out.center[1]};
    const IVec2 a = numerics::multiply(numerics::multiply(qi, jb), set.radius), b = numerics::multiply(qi, shift);
    out.radius = {a[0] + b[0], a[1] + b[1]};
    return out;
}

}  // namespace

PeriodJet enclosePeriodJet(const OscillatorBox& o, const LohnerSet& start, int variables, int degree) {
    if (variables != 2 && variables != 4) throw std::invalid_argument("oscillator jets: 2 or 4 variables");
    if (degree < 1 || degree > 3) throw std::invalid_argument("oscillator jets: degree 1..3");
    if (!(o.omega > 0) || o.stepsPerPeriod < 4 || o.order < 4) throw std::invalid_argument("oscillator jets: bad settings");
    const JetSpace& s = JetSpace::get(variables, degree);
    const Interval h = Interval(2) * numerics::piInterval() / Interval(o.omega) / Interval(double(o.stepsPerPeriod));
    LohnerSet set = start;
    // Chain of the step jets in QR form: (x, v) jets = Q K.
    Mat2 q{1, 0, 0, 1};
    std::vector<Jet> k{Jet::variable(s, Interval(0), 0), Jet::variable(s, Interval(0), 1)};
    std::vector<Jet> identity;
    for (int v = 0; v < variables; ++v) identity.push_back(Jet::variable(s, Interval(0), v));
    const std::size_t steps = o.steps ? o.steps : o.stepsPerPeriod;
    for (std::size_t i = 0; i < steps; ++i) {
        StepResult st = step(o, s, variables, Interval(double(o.firstStep + i)) * h, h, set.hull(), set.center);
        set = advance(set, st);
        st.jet[0][0] = Interval(0);
        st.jet[1][0] = Interval(0);
        const auto psi = numerics::substituteLinear({st.jet[0], st.jet[1]}, q);   // phi(Q u)
        const Mat2 next = orthonormalBasis({psi[0][1].mid(), psi[0][2].mid(), psi[1][1].mid(), psi[1][2].mid()});
        const IMat2 qi = numerics::inverseEnclosure(next);
        const std::vector<Jet> rotated{qi[0] * psi[0] + qi[1] * psi[1], qi[2] * psi[0] + qi[3] * psi[1]};
        std::vector<Jet> inner = identity;
        inner[0] = k[0];
        inner[1] = k[1];
        k = numerics::compose(rotated, inner);
        q = next;
    }
    PeriodJet out;
    out.image = set;
    out.map = {Interval(q[0]) * k[0] + Interval(q[1]) * k[1], Interval(q[2]) * k[0] + Interval(q[3]) * k[1]};
    if (o.reflect) {   // S = -I: G = -phi, so the image set, its hull and every jet coefficient change sign
        out.image.center = {-out.image.center[0], -out.image.center[1]};
        for (auto& b : out.image.basis) b = -b;
        out.map = {Interval(-1) * out.map[0], Interval(-1) * out.map[1]};
    }
    const IVec2 hull = out.image.hull();
    out.map[0][0] = hull[0];
    out.map[1][0] = hull[1];
    return out;
}

namespace {
int monomial(const JetSpace& s, std::array<int, numerics::kJetMaxVariables> e) {
    const int i = s.index(e);
    if (i < 0) throw std::invalid_argument("oscillator jets: derivative beyond the jet's degree or variables");
    return i;
}
}  // namespace

Interval firstDerivative(const Jet& f, int i) {
    std::array<int, numerics::kJetMaxVariables> e{};
    ++e[std::size_t(i)];
    return f[monomial(*f.space, e)];
}
Interval secondDerivative(const Jet& f, int i, int j) {
    std::array<int, numerics::kJetMaxVariables> e{};
    ++e[std::size_t(i)];
    ++e[std::size_t(j)];
    return (i == j ? Interval(2) : Interval(1)) * f[monomial(*f.space, e)];
}
Interval thirdDerivative(const Jet& f, int i, int j, int k) {
    std::array<int, numerics::kJetMaxVariables> e{};
    ++e[std::size_t(i)];
    ++e[std::size_t(j)];
    ++e[std::size_t(k)];
    double factor = 1;   // alpha! for the multi-index
    for (int v = 0; v < numerics::kJetMaxVariables; ++v) for (int m = 2; m <= e[std::size_t(v)]; ++m) factor *= m;
    return Interval(factor) * f[monomial(*f.space, e)];
}

}  // namespace dynsyslab::core
