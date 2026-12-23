// Validated period map of the driven sine oscillator (ValidatedOscillator.hpp).
#include <dynsyslab/core/ValidatedOscillator.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using numerics::Interval;
using numerics::IMat2;
using numerics::IVec2;
using numerics::Mat2;

Interval square(Interval x) {   // tight: never negative
    const Interval p = x * x;
    return Interval(std::max(0.0, p.lo), p.hi);
}
Interval restoring(const DrivenSineOscillator& o, Interval x) {
    Interval f = Interval(o.a) * numerics::sin(x) - Interval(o.bias);
    if (o.linear != 0) f += Interval(o.linear) * x;
    if (o.cubic != 0) f += Interval(o.cubic) * (square(x) * x);
    return f;
}
Interval stiffness(const DrivenSineOscillator& o, Interval x) {   // its derivative
    Interval f = Interval(o.a) * numerics::cos(x) + Interval(o.linear);
    if (o.cubic != 0) f += Interval(3) * Interval(o.cubic) * square(x);
    return f;
}

using Jet = detail::OscillatorJet;   // Taylor coefficients 0..N of x, v, the variational columns and the amplitude column

// Coefficients of the solution through (x0, v0) at time t (an interval: valid for every time in it); variational columns
// start from phi (row-major 2x2, columns (dx, dv)) when given, and the amplitude column (d/dA, forced by kappa cos) from za.
Jet jet(const DrivenSineOscillator& o, Interval x0, Interval v0, const IMat2* phi, Interval t, std::size_t n,
        const IVec2* za = nullptr) {
    const int columns = phi ? (za ? 3 : 2) : 0;
    Jet j;
    j.x.assign(n + 1, Interval(0)); j.v = j.x;
    std::vector<Interval> s(n + 1, Interval(0)), c(n + 1, Interval(0)), x2(n + 1, Interval(0));
    std::vector<Interval> slope(n + 1, Interval(0));   // of the restoring force along the solution
    const bool polynomial = o.linear != 0 || o.cubic != 0 || o.bias != 0;
    j.x[0] = x0; j.v[0] = v0;
    for (int m = 0; m < columns; ++m) {
        j.dx[m].assign(n + 1, Interval(0)); j.dv[m] = j.dx[m];
        j.dx[m][0] = m < 2 ? (*phi)[0 * 2 + m] : (*za)[0];
        j.dv[m][0] = m < 2 ? (*phi)[1 * 2 + m] : (*za)[1];
    }
    const Interval theta = Interval(o.omega) * t + Interval(o.phase);
    const Interval cf = numerics::cos(theta), sf = numerics::sin(theta);
    Interval scale = Interval(o.kappa) * o.amplitude;   // kappa A omega^k / k!
    Interval scaleA = Interval(o.kappa);                // kappa omega^k / k!, its derivative in A
    for (std::size_t k = 0; k < n; ++k) {
        if (k == 0) { s[0] = numerics::sin(x0); c[0] = numerics::cos(x0); }
        else {
            Interval ss(0), cc(0);
            for (std::size_t i = 1; i <= k; ++i) {
                const Interval ix = Interval(double(i)) * j.x[i];
                ss += ix * c[k - i];
                cc += ix * s[k - i];
            }
            s[k] = ss / Interval(double(k));
            c[k] = -cc / Interval(double(k));
        }
        Interval force = Interval(o.a) * s[k];
        slope[k] = Interval(o.a) * c[k];
        if (polynomial) {
            x2[k] = k == 0 ? square(x0) : Interval(0);
            for (std::size_t i = 0; k > 0 && i <= k; ++i) x2[k] += j.x[i] * j.x[k - i];
            Interval x3(0);
            for (std::size_t i = 0; i <= k; ++i) x3 += x2[i] * j.x[k - i];
            force += Interval(o.linear) * j.x[k] + Interval(o.cubic) * x3 - Interval(k == 0 ? o.bias : 0.0);
            slope[k] += Interval(k == 0 ? o.linear : 0.0) + Interval(3) * Interval(o.cubic) * x2[k];
        }
        const Interval phase = k % 4 == 0 ? cf : k % 4 == 1 ? -sf : k % 4 == 2 ? -cf : sf;
        const Interval forcing = scale * phase;
        const Interval inv = Interval(1) / Interval(double(k + 1));
        j.x[k + 1] = j.v[k] * inv;
        j.v[k + 1] = ((-o.beta) * j.v[k] - force + forcing) * inv;
        for (int m = 0; m < columns; ++m) {
            Interval conv(0);
            for (std::size_t i = 0; i <= k; ++i) conv += slope[i] * j.dx[m][k - i];
            j.dx[m][k + 1] = j.dv[m][k] * inv;
            j.dv[m][k + 1] = ((-o.beta) * j.dv[m][k] - conv + (m == 2 ? scaleA * phase : Interval(0))) * inv;
        }
        scale = scale * Interval(o.omega) / Interval(double(k + 1));
        scaleA = scaleA * Interval(o.omega) / Interval(double(k + 1));
    }
    return j;
}

Interval horner(const std::vector<Interval>& coef, std::size_t n, Interval h) {   // sum_{k<=n} coef_k h^k
    Interval acc = coef[n];
    for (std::size_t k = n; k-- > 0;) acc = acc * h + coef[k];
    return acc;
}

bool inside(const IVec2& a, const IVec2& b) { return numerics::interiorSubset(a[0], b[0]) && numerics::interiorSubset(a[1], b[1]); }

struct Step { IVec2 center; IMat2 jacobian; IVec2 amplitude; };   // amplitude: d phi_h / dA over the box (when asked)

// One step from time t0 by h: enclosures of phi_h(point) and of D phi_h over the box X (both for every amplitude).
Step step(const DrivenSineOscillator& o, Interval t0, Interval h, const IVec2& X, const std::array<double, 2>& point,
          bool withAmplitude = false, const Interval* pointAmplitude = nullptr) {
    const Interval H(0, h.hi), T = t0 + H;
    const Interval force = Interval(o.kappa) * o.amplitude * numerics::cos(Interval(o.omega) * T + Interval(o.phase));
    auto field = [&](const IVec2& b) { return IVec2{b[1], (-o.beta) * b[1] - restoring(o, b[0]) + force}; };
    // A priori enclosure of the state over the step (Picard-Lindeloef). A candidate is the widened image of the last one, so a
    // component that already fits does not keep growing while the other is still being widened.
    IVec2 f = field(X), B{X[0] + H * f[0], X[1] + H * f[1]};
    B = {numerics::inflate(B[0], 0.5, 1e-13), numerics::inflate(B[1], 0.5, 1e-13)};
    bool ok = false;
    for (int it = 0; it < 40 && !ok; ++it) {
        f = field(B);
        const IVec2 next{X[0] + H * f[0], X[1] + H * f[1]};
        if (inside(next, B)) { B = next; ok = true; }
        else B = {numerics::inflate(next[0], 0.2, 1e-13), numerics::inflate(next[1], 0.2, 1e-13)};
    }
    if (!ok) throw std::runtime_error("validated oscillator: no a priori enclosure; use more steps per period");
    // A priori enclosure of the variational matrix, Phi' = J(B) Phi, Phi(0) = I.
    const IMat2 J{Interval(0), Interval(1), -stiffness(o, B[0]), (-o.beta)};
    const IMat2 I{Interval(1), Interval(0), Interval(0), Interval(1)};
    auto picard = [&](const IMat2& P) { IMat2 jp = numerics::multiply(J, P), out; for (int i = 0; i < 4; ++i) out[i] = I[i] + H * jp[i]; return out; };
    IMat2 P = picard(I);
    for (auto& e : P) e = numerics::inflate(e, 0.5, 1e-13);
    ok = false;
    for (int it = 0; it < 40 && !ok; ++it) {
        const IMat2 next = picard(P);
        bool in = true;
        for (int i = 0; i < 4; ++i) in = in && numerics::interiorSubset(next[i], P[i]);
        if (in) { P = next; ok = true; }
        else for (int i = 0; i < 4; ++i) P[i] = numerics::inflate(next[i], 0.2, 1e-13);
    }
    if (!ok) throw std::runtime_error("validated oscillator: no a priori enclosure of the variational equation");
    // A priori enclosure of the amplitude sensitivity, z' = J(B) z + (0, kappa cos(omega t + phi)), z(0) = 0.
    IVec2 Za{Interval(0), Interval(0)};
    if (withAmplitude) {
        const Interval g = Interval(o.kappa) * numerics::cos(Interval(o.omega) * T + Interval(o.phase));
        auto picardA = [&](const IVec2& z) { const IVec2 jz = numerics::multiply(J, z); return IVec2{H * jz[0], H * (jz[1] + g)}; };
        Za = picardA(Za);
        Za = {numerics::inflate(Za[0], 0.5, 1e-13), numerics::inflate(Za[1], 0.5, 1e-13)};
        ok = false;
        for (int it = 0; it < 40 && !ok; ++it) {
            const IVec2 next = picardA(Za);
            if (inside(next, Za)) { Za = next; ok = true; }
            else Za = {numerics::inflate(next[0], 0.2, 1e-13), numerics::inflate(next[1], 0.2, 1e-13)};
        }
        if (!ok) throw std::runtime_error("validated oscillator: no a priori enclosure of the amplitude sensitivity");
    }
    const std::size_t n = o.order;
    // Lagrange remainders: coefficient n+1 over the enclosure, times h^{n+1}.
    const Jet r = jet(o, B[0], B[1], &P, T, n + 1, withAmplitude ? &Za : nullptr);
    Interval hn(1);
    for (std::size_t k = 0; k <= n; ++k) hn = hn * h;
    // The point is integrated at pointAmplitude when given (the family form below); the remainder over B holds for every
    // amplitude of o, so also for that one.
    DrivenSineOscillator op = o;
    if (pointAmplitude) op.amplitude = *pointAmplitude;
    const Jet c = jet(op, Interval(point[0]), Interval(point[1]), nullptr, t0, n);
    Step out;
    out.center = {horner(c.x, n, h) + r.x[n + 1] * hn, horner(c.v, n, h) + r.v[n + 1] * hn};
    const IVec2 zero{Interval(0), Interval(0)};
    const Jet d = jet(o, X[0], X[1], &I, t0, n, withAmplitude ? &zero : nullptr);
    for (int m = 0; m < 2; ++m) {
        out.jacobian[0 * 2 + m] = horner(d.dx[m], n, h) + r.dx[m][n + 1] * hn;
        out.jacobian[1 * 2 + m] = horner(d.dv[m], n, h) + r.dv[m][n + 1] * hn;
    }
    if (withAmplitude) out.amplitude = {horner(d.dx[2], n, h) + r.dx[2][n + 1] * hn, horner(d.dv[2], n, h) + r.dv[2][n + 1] * hn};
    return out;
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

// Lohner update of x = center + B r under y in [c] + [J] (x - center): returns the new set.
LohnerSet advance(const LohnerSet& s, const Step& st) {
    const IMat2 jb = numerics::multiply(st.jacobian, s.basis);
    LohnerSet out;
    out.center = {st.center[0].mid(), st.center[1].mid()};
    out.basis = orthonormalBasis(numerics::midpoint(jb));
    const IMat2 qi = numerics::inverseEnclosure(out.basis);
    const IVec2 shift{st.center[0] - out.center[0], st.center[1] - out.center[1]};
    const IVec2 a = numerics::multiply(numerics::multiply(qi, jb), s.radius), b = numerics::multiply(qi, shift);
    out.radius = {a[0] + b[0], a[1] + b[1]};
    return out;
}

struct DerivativeChain {   // D = basis * K and dP/dA = basis * ka (the amplitude column of the extended map (x, A) -> (P, A))
    Mat2 basis{1, 0, 0, 1};
    IMat2 k{Interval(1), Interval(0), Interval(0), Interval(1)};
    IVec2 ka{Interval(0), Interval(0)};
    void apply(const IMat2& jacobian, const IVec2* amplitude = nullptr) {
        const IMat2 jb = numerics::multiply(jacobian, basis);
        basis = orthonormalBasis(numerics::midpoint(jb));
        const IMat2 qi = numerics::inverseEnclosure(basis), m = numerics::multiply(qi, jb);
        k = numerics::multiply(m, k);
        if (amplitude) {
            const IVec2 a = numerics::multiply(m, ka), g = numerics::multiply(qi, *amplitude);
            ka = {a[0] + g[0], a[1] + g[1]};
        }
    }
    [[nodiscard]] IMat2 value() const { return numerics::multiply(interval(basis), k); }
    [[nodiscard]] IVec2 amplitudeValue() const { return numerics::multiply(interval(basis), ka); }
    static IMat2 interval(const Mat2& b) { return {Interval(b[0]), Interval(b[1]), Interval(b[2]), Interval(b[3])}; }
};

Interval stepLength(const DrivenSineOscillator& o) {
    if (!(o.omega > 0) || o.stepsPerPeriod < 4 || o.order < 4) throw std::invalid_argument("validated oscillator: bad settings");
    return Interval(2) * numerics::piInterval() / Interval(o.omega) / Interval(double(o.stepsPerPeriod));
}

}  // namespace

numerics::IVec2 LohnerSet::hull() const {
    const numerics::IMat2 b{numerics::Interval(basis[0]), numerics::Interval(basis[1]), numerics::Interval(basis[2]), numerics::Interval(basis[3])};
    const auto r = numerics::multiply(b, radius);
    return {numerics::Interval(center[0]) + r[0], numerics::Interval(center[1]) + r[1]};
}

LohnerSet LohnerSet::box(const numerics::IVec2& b) {
    LohnerSet s;
    s.center = {b[0].mid(), b[1].mid()};
    s.radius = {b[0] - numerics::Interval(s.center[0]), b[1] - numerics::Interval(s.center[1])};
    return s;
}

LohnerSet lohnerImage(const LohnerSet& set, const numerics::IVec2& imageOfCenter, const numerics::IMat2& jacobian) {
    return advance(set, Step{imageOfCenter, jacobian, {}});
}

LohnerSet amplitudeShift(const LohnerSet& atCenter, const numerics::IVec2& column, double center, Interval amplitudes) {
    const Interval delta = amplitudes - Interval(center);
    const IVec2 moved = numerics::multiply(numerics::inverseEnclosure(atCenter.basis), IVec2{column[0] * delta, column[1] * delta});
    LohnerSet out = atCenter;
    out.radius = {atCenter.radius[0] + moved[0], atCenter.radius[1] + moved[1]};
    return out;
}

PeriodEnclosure enclosePeriod(const DrivenSineOscillator& o, const LohnerSet& start, bool derivative, bool amplitude) {
    const Interval h = stepLength(o);
    LohnerSet s = start;
    DerivativeChain chain;
    if (o.periods < 1) throw std::invalid_argument("validated oscillator: at least one period");
    for (std::size_t i = 0; i < o.stepsPerPeriod * o.periods; ++i) {
        const Step st = step(o, Interval(double(i)) * h, h, s.hull(), s.center, amplitude);
        if (derivative || amplitude) chain.apply(st.jacobian, amplitude ? &st.amplitude : nullptr);
        s = advance(s, st);
    }
    // A diverging enclosure (radius not finite, or wider than 1e8) is an error, never a silently useless result.
    for (const auto& r : s.radius)
        if (!std::isfinite(r.lo) || !std::isfinite(r.hi) || r.hi - r.lo > 1e8)
            throw std::runtime_error("validated oscillator: the enclosure diverged; use more steps per period");
    PeriodEnclosure out{s, derivative || amplitude ? chain.value() : numerics::IMat2{}, {}};
    if (amplitude) out.amplitudeDerivative = chain.amplitudeValue();
    return out;
}

FamilyEnclosure enclosePeriodFamily(const DrivenSineOscillator& o, const numerics::IVec2& box, double center) {
    if (!o.amplitude.contains(center)) throw std::invalid_argument("validated oscillator: the family centre lies outside the amplitudes");
    const Interval h = stepLength(o), a(center), delta = o.amplitude - a;
    LohnerSet s = LohnerSet::box(box);
    IVec2 g{Interval(0), Interval(0)};   // the set is { center + Q (r + g (A - center)) }
    for (std::size_t i = 0; i < o.stepsPerPeriod * o.periods; ++i) {
        // The step's Jacobians are taken over the hull of the whole family and the point the centre leaves from.
        const numerics::IMat2 q{Interval(s.basis[0]), Interval(s.basis[1]), Interval(s.basis[2]), Interval(s.basis[3])};
        const auto spread = numerics::multiply(q, IVec2{s.radius[0] + g[0] * delta, s.radius[1] + g[1] * delta});
        IVec2 hull{Interval(s.center[0]) + spread[0], Interval(s.center[1]) + spread[1]};
        for (int k = 0; k < 2; ++k) hull[k] = numerics::hull(hull[k], Interval(s.center[k]));
        const Step st = step(o, Interval(double(i)) * h, h, hull, s.center, true, &a);
        const numerics::IMat2 jb = numerics::multiply(st.jacobian, s.basis);
        LohnerSet next;
        next.center = {st.center[0].mid(), st.center[1].mid()};
        next.basis = orthonormalBasis(numerics::midpoint(jb));
        const numerics::IMat2 qi = numerics::inverseEnclosure(next.basis), m = numerics::multiply(qi, jb);
        const IVec2 r = numerics::multiply(m, s.radius);
        const IVec2 shift = numerics::multiply(qi, IVec2{st.center[0] - Interval(next.center[0]), st.center[1] - Interval(next.center[1])});
        const IVec2 mg = numerics::multiply(m, g), ga = numerics::multiply(qi, st.amplitude);
        next.radius = {r[0] + shift[0], r[1] + shift[1]};
        g = {mg[0] + ga[0], mg[1] + ga[1]};
        s = next;
    }
    return {s, g, center};
}

LohnerSet FamilyEnclosure::at(Interval amplitudes) const {
    const Interval d = amplitudes - Interval(center);
    LohnerSet out = image;
    out.radius = {image.radius[0] + column[0] * d, image.radius[1] + column[1] * d};
    return out;
}

PeriodEnclosure enclosePeriod(const DrivenSineOscillator& o, const numerics::IVec2& box) {
    return enclosePeriod(o, LohnerSet::box(box), true);
}

numerics::IMat2 encloseMonodromy(const DrivenSineOscillator& o, const std::vector<numerics::IVec2>& boxes) {
    const Interval h = stepLength(o);
    DerivativeChain chain;
    for (const auto& box : boxes) {
        LohnerSet s = LohnerSet::box(box);
        for (std::size_t i = 0; i < o.stepsPerPeriod; ++i) {
            const Step st = step(o, Interval(double(i)) * h, h, s.hull(), s.center);
            chain.apply(st.jacobian);
            s = advance(s, st);
        }
    }
    return chain.value();
}

detail::OscillatorJet detail::oscillatorJet(const DrivenSineOscillator& osc, Interval x0, Interval v0, const IMat2* phi, Interval t,
                                            std::size_t n, const IVec2* za) {
    return jet(osc, x0, v0, phi, t, n, za);
}

}  // namespace dynsyslab::core
