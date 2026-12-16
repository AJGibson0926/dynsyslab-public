// Tests of the validated stroboscopic map and the Krawczyk certificates (ValidatedOscillator.hpp, CertifiedFlips.hpp).
#include <dynsyslab/core/CertifiedFlips.hpp>
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>
#include <dynsyslab/core/System.hpp>
#include <dynsyslab/core/ValidatedOscillator.hpp>
#include <dynsyslab/numerics/DoubleDouble.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }

// Independent reference for the Taylor jets of ValidatedOscillator (the audit of 2026-12-15 recommends a coefficient-level
// check, because sampling the period map cannot see a wrong remainder coefficient). Double-double arithmetic, Picard iteration
// on truncated series with sin x by series composition sin(x0 + y) = sin x0 cos y + cos x0 sin y (not the sin/cos recurrences
// of the code under test), and exact first derivatives in (x0, v0, A) by forward-mode differentiation.
using DD = dynsyslab::numerics::DoubleDouble;
struct G { DD v; DD d[3]; };   // a value and its derivatives in x0, v0 and the amplitude A
G operator+(const G& a, const G& b) { return {a.v + b.v, {a.d[0] + b.d[0], a.d[1] + b.d[1], a.d[2] + b.d[2]}}; }
G operator-(const G& a, const G& b) { return {a.v - b.v, {a.d[0] - b.d[0], a.d[1] - b.d[1], a.d[2] - b.d[2]}}; }
G operator*(const G& a, const G& b) {
    return {a.v * b.v, {a.d[0] * b.v + a.v * b.d[0], a.d[1] * b.v + a.v * b.d[1], a.d[2] * b.v + a.v * b.d[2]}};
}
G operator*(DD c, const G& a) { return {c * a.v, {c * a.d[0], c * a.d[1], c * a.d[2]}}; }
using Series = std::vector<G>;
Series times(const Series& a, const Series& b) {
    Series r(a.size(), G{});
    for (std::size_t k = 0; k < a.size(); ++k) for (std::size_t i = 0; i <= k; ++i) r[k] = r[k] + a[i] * b[k - i];
    return r;
}
struct JetCase { double a, linear, cubic, bias, kappa, omega, phase, beta, A, x0, v0, t; };
// Coefficients 0..n of x and v at t + s through (x0, v0), with their derivatives in (x0, v0, A).
std::pair<Series, Series> referenceJet(const JetCase& c, std::size_t n) {
    DD s0, c0, st, ct;
    dynsyslab::numerics::sinCos(DD(c.x0), s0, c0);
    dynsyslab::numerics::sinCos(DD(c.omega) * DD(c.t) + DD(c.phase), st, ct);
    const G sx0{s0, {c0, 0, 0}}, cx0{c0, {-s0, 0, 0}};
    Series f(n + 1, G{});   // kappa A cos(theta + omega s) = kappa A (cos theta cos omega s - sin theta sin omega s)
    DD w(1);
    for (std::size_t k = 0; k <= n; ++k) {
        const DD trig = k % 4 == 0 ? ct : k % 4 == 1 ? -st : k % 4 == 2 ? -ct : st;
        const DD coef = DD(c.kappa) * w * trig;
        f[k] = G{coef * DD(c.A), {0, 0, coef}};
        w = w * DD(c.omega) / DD(double(k + 1));
    }
    Series X(n + 1, G{}), V(n + 1, G{});
    X[0] = G{c.x0, {1, 0, 0}};
    V[0] = G{c.v0, {0, 1, 0}};
    for (std::size_t it = 0; it < n + 2; ++it) {   // each iteration fixes one more coefficient
        Series Y = X; Y[0] = G{};
        Series sy(n + 1, G{}), cy(n + 1, G{}), P(n + 1, G{});
        P[0] = G{1, {0, 0, 0}};
        DD fact(1);
        for (std::size_t j = 0; j <= n; ++j) {
            const DD sign = (j / 2) % 2 == 0 ? DD(1) : DD(-1);
            for (std::size_t k = 0; k <= n; ++k) (j % 2 == 0 ? cy : sy)[k] = (j % 2 == 0 ? cy : sy)[k] + (sign / fact) * P[k];
            P = times(P, Y);
            fact = fact * DD(double(j + 1));
        }
        const Series X3 = times(times(X, X), X);
        Series acc(n + 1, G{});
        for (std::size_t k = 0; k <= n; ++k) {
            const G sinX = sx0 * cy[k] + cx0 * sy[k];
            G force = DD(c.a) * sinX + DD(c.linear) * X[k] + DD(c.cubic) * X3[k];
            if (k == 0) force.v = force.v - DD(c.bias);
            acc[k] = f[k] - DD(c.beta) * V[k] - force;
        }
        Series Xn(n + 1, G{}), Vn(n + 1, G{});
        Xn[0] = X[0]; Vn[0] = V[0];
        for (std::size_t k = 0; k < n; ++k) { Xn[k + 1] = DD(1) / DD(double(k + 1)) * V[k]; Vn[k + 1] = DD(1) / DD(double(k + 1)) * acc[k]; }
        X = Xn; V = Vn;
    }
    return {X, V};
}
bool encloses(dynsyslab::numerics::Interval e, DD x) {
    const double slack = 1e-28 * (1 + std::abs(x.toDouble()));
    return (x - DD(e.lo)).toDouble() >= -slack && (DD(e.hi) - x).toDouble() >= -slack;
}
// The jet over interval inputs must contain the reference at the corners and the midpoint of every input; at point inputs it
// must also be tight, so that a wrong coefficient cannot hide in a wide enclosure.
void checkJets(const char* name, JetCase lo, JetCase hi, const dynsyslab::numerics::IMat2& phi, const dynsyslab::numerics::IVec2& za,
               std::size_t n, bool verbose) {
    using dynsyslab::numerics::Interval;
    dynsyslab::core::DrivenSineOscillator o;
    o.a = lo.a; o.linear = lo.linear; o.cubic = lo.cubic; o.bias = lo.bias; o.kappa = lo.kappa; o.omega = lo.omega; o.phase = lo.phase;
    o.beta = Interval(lo.beta, hi.beta); o.amplitude = Interval(lo.A, hi.A);
    const auto j = dynsyslab::core::detail::oscillatorJet(o, Interval(lo.x0, hi.x0), Interval(lo.v0, hi.v0), &phi, Interval(lo.t, hi.t), n, &za);
    const bool point = lo.x0 == hi.x0;
    std::size_t checked = 0;
    for (int corner = 0; corner < 3; ++corner) {
        const auto pick = [&](double JetCase::*m) { return corner == 0 ? lo.*m : corner == 1 ? hi.*m : 0.5 * (lo.*m + hi.*m); };
        const auto at = [&](Interval x) { return corner == 0 ? x.lo : corner == 1 ? x.hi : 0.5 * (x.lo + x.hi); };
        JetCase c = lo;
        for (auto m : {&JetCase::beta, &JetCase::A, &JetCase::x0, &JetCase::v0, &JetCase::t}) c.*m = pick(m);
        const auto [X, V] = referenceJet(c, n);
        const DD p[4]{at(phi[0]), at(phi[1]), at(phi[2]), at(phi[3])}, z[2]{at(za[0]), at(za[1])};
        for (std::size_t k = 0; k <= n; ++k) {
            const auto column = [&](const G& g, int m) { return m < 2 ? g.d[0] * p[m] + g.d[1] * p[2 + m] : g.d[0] * z[0] + g.d[1] * z[1] + g.d[2]; };
            bool ok = encloses(j.x[k], X[k].v) && encloses(j.v[k], V[k].v);
            for (int m = 0; m < 3; ++m) ok = ok && encloses(j.dx[m][k], column(X[k], m)) && encloses(j.dv[m][k], column(V[k], m));
            if (!ok) { std::fprintf(stderr, "%s: coefficient %zu, sample %d\n", name, k, corner); require(false, "jet coefficient outside its enclosure"); }
            if (point) {
                const auto tight = [](Interval e) { return e.hi - e.lo <= 1e-12 * (1 + std::max(std::abs(e.lo), std::abs(e.hi))); };
                bool narrow = tight(j.x[k]) && tight(j.v[k]);
                for (int m = 0; m < 3; ++m) narrow = narrow && tight(j.dx[m][k]) && tight(j.dv[m][k]);
                require(narrow, "jet at a point is tight");
            }
            checked += 8;
        }
        if (point) break;
    }
    if (verbose) std::printf("%s: %zu jet coefficients (orders 0..%zu) inside their enclosures\n", name, checked, n);
}
}  // namespace

int main(int argc, char** argv) {
    try {
        using namespace dynsyslab;
        using numerics::Interval;
        const bool verbose = argc > 1;
        const double pi = std::acos(-1.0), T = 2 * pi;
        // Interval arithmetic encloses known values.
        const Interval s = numerics::sin(Interval(1.0, 2.0));
        require(s.hi == 1 && s.lo <= std::sin(1.0), "sin of [1, 2] contains its maximum 1");
        const Interval third = Interval(1) / Interval(3);
        require(third.lo < 1.0 / 3 && 1.0 / 3 < third.hi, "outward rounding of 1/3");

        {   // Jets, coefficient by coefficient, against the double-double reference: the pendulum and sine + linear + cubic + bias,
            // at points (identity variational start) and over boxes of every input (cases of the 2026-12-15 audit).
            const numerics::IMat2 one{Interval(1), Interval(0), Interval(0), Interval(1)};
            const numerics::IVec2 none{Interval(0), Interval(0)};
            const JetCase pendulum{2.25, 0, 0, 0, 2.25, 1, 0, 0.75, 1.03, -0.43, 2.98, 0.3};
            const JetCase mixed{0.7, -1, 1, 0.1, 1.3, 1.2, 0.4, 0.3, 0.28, -0.7, 0.58, 1.1};
            checkJets("pendulum point", pendulum, pendulum, one, none, 11, verbose);
            checkJets("mixed point", mixed, mixed, one, none, 11, verbose);
            const numerics::IMat2 phi{Interval(0.9, 1.1), Interval(-0.1, 0.05), Interval(0.2, 0.3), Interval(0.8, 1.0)};
            const numerics::IVec2 za{Interval(-0.01, 0.02), Interval(0.1, 0.2)};
            JetCase plo = pendulum, phi_ = pendulum;
            plo.A = 1.03; phi_.A = 1.0902; plo.x0 = -0.5; phi_.x0 = -0.4; plo.v0 = 2.9; phi_.v0 = 3.0; plo.t = 0.29; phi_.t = 0.39;
            checkJets("pendulum box", plo, phi_, phi, za, 11, verbose);
            JetCase mlo = mixed, mhi = mixed;
            mlo.beta = 0.3; mhi.beta = 0.35; mlo.A = 0.28; mhi.A = 0.3; mlo.x0 = -0.75; mhi.x0 = -0.65; mlo.v0 = 0.5; mhi.v0 = 0.6;
            mlo.t = 1.0; mhi.t = 1.08;
            checkJets("mixed box", mlo, mhi, phi, za, 11, verbose);
            // The check is sharp: moving x0 by 1e-13 moves the reference out of the enclosures.
            auto shifted = pendulum; shifted.x0 = pendulum.x0 + 1e-13;
            const auto [X, V] = referenceJet(shifted, 11);
            core::DrivenSineOscillator o; o.a = 2.25; o.kappa = 2.25; o.beta = Interval(0.75); o.amplitude = Interval(1.03);
            const auto j = core::detail::oscillatorJet(o, Interval(-0.43), Interval(2.98), &one, Interval(0.3), 11, &none);
            require(!encloses(j.v[1], V[1].v), "a one-ulp change of x0 is seen in the coefficients");
        }

        // The driven pendulum: enclosure of P at a point against the DOP853 map, and of DP.
        core::SystemConfiguration c;
        c.identifier = "nonlinear_pendulum";
        c.parameters = {{"length_m", 1.0}, {"mass_kg", 1.0}, {"gravity_m_s2", 2.25}, {"damping_n_m_s", 0.75}};
        const double amplitude = 2.25 * 1.06;
        c.driver = {amplitude, 1 / T, 0.0};
        const auto system = core::createSystem(c);
        core::StroboscopicSettings settings;
        settings.angles = {0};
        std::vector<double> x{-pi / 2, 0.0};
        for (int i = 0; i < 2000; ++i) x = core::stroboscopicMap(*system, c.driver, settings, x);
        const auto orbit = core::forcedPeriodicOrbit(*system, c.driver, settings, x, 1);
        std::vector<double> dp;
        const auto image = core::stroboscopicMap(*system, c.driver, settings, orbit.points[0], &dp);

        core::DrivenSineOscillator osc;
        osc.beta = 0.75; osc.a = 2.25; osc.kappa = 1; osc.omega = 1; osc.amplitude = Interval(amplitude);
        core::LohnerSet thin;
        thin.center = {orbit.points[0][0], orbit.points[0][1]};
        thin.radius = {Interval(0), Interval(0)};
        const auto enclosed = core::enclosePeriod(osc, thin, false).image.hull();
        if (verbose) std::printf("P(x): [%.17g, %.17g] [%.17g, %.17g] vs %.17g %.17g\n", enclosed[0].lo, enclosed[0].hi,
                                 enclosed[1].lo, enclosed[1].hi, image[0], image[1]);
        require(enclosed[0].contains(image[0]) && enclosed[1].contains(image[1]), "enclosure contains the DOP853 map");
        require(enclosed[0].width() < 1e-10 && enclosed[1].width() < 1e-10, "thin enclosure is tight");
        const numerics::IVec2 box{Interval(orbit.points[0][0] - 1e-8, orbit.points[0][0] + 1e-8),
                                  Interval(orbit.points[0][1] - 1e-8, orbit.points[0][1] + 1e-8)};
        const auto d = core::enclosePeriod(osc, box).derivative;
        for (int i = 0; i < 4; ++i) {
            if (verbose) std::printf("DP[%d]: [%.17g, %.17g] vs %.17g\n", i, d[i].lo, d[i].hi, dp[i]);
            require(d[i].lo <= dp[i] + 1e-9 && dp[i] - 1e-9 <= d[i].hi && d[i].width() < 1e-4, "derivative enclosure");
        }
        // Krawczyk certificate of the attracting period-1 orbit.
        const auto cert = core::certifyOrbit(osc, {{orbit.points[0][0], orbit.points[0][1]}}, {0}, 1e-9);
        if (verbose) std::printf("Krawczyk certified %d, contraction %.3g\n", int(cert.certified), cert.contraction);
        require(cert.certified, "period-1 orbit certified");

        // The first flip, near gamma = 1.0663729 (FORCED_PERIODIC_ORBITS.md), certified inside a small amplitude interval.
        const double flip = 2.25 * 1.0663728624552, e = 1e-6;
        auto seed = [&](double a) {
            auto d = c.driver; d.amplitude = a;
            const auto o = core::forcedPeriodicOrbit(*system, d, settings, orbit.points[0], 1);
            return std::vector<std::array<double, 2>>{{o.points[0][0], o.points[0][1]}};
        };
        for (const double r : {1e-9, 1e-6, 3e-5, 1e-4, 1e-3}) {
            core::DrivenSineOscillator range = osc;
            range.amplitude = Interval(flip - e, flip + e);
            const auto rc = core::certifyOrbit(range, seed(flip), {0}, r);
            if (verbose) std::printf("range r=%g certified %d contraction %.3g\n", r, int(rc.certified), rc.contraction);
        }
        const auto fc = core::certifyFlip(osc, flip - e, flip + e, seed(flip - e), seed(flip), seed(flip + e), {0});
        if (verbose) std::printf("flip: range %d sign %d attracting %d chi(-1) [%.3g, %.3g] -> [%.3g, %.3g]\n", int(fc.orbitOverRange),
                                 int(fc.signChange), int(fc.attractingBelow), fc.chiMinusOneLow.lo, fc.chiMinusOneLow.hi,
                                 fc.chiMinusOneHigh.lo, fc.chiMinusOneHigh.hi);
        require(fc.proved(), "first flip of the driven pendulum proved");

        const Interval oneTurn = Interval(2) * dynsyslab::numerics::piInterval();
        require(!core::detail::proveMinimalPeriod({{Interval(0), Interval(0)}, {oneTurn, Interval(0)}}),
                "angle lifts separated by one turn can be the same period-1 point");
        require(core::detail::proveMinimalPeriod({{Interval(0), Interval(0)}, {oneTurn, Interval(1)}}),
                "distinct velocities separate cylinder points");


        {   // The attracting period-4 orbit at the third flip, by multiple shooting (seed from the numerical cascade).
            const double a4 = 2.434689864662004;
            auto d4 = c.driver; d4.amplitude = a4;
            const auto o4 = core::forcedPeriodicOrbit(*system, d4, settings, {-0.11107076312920418, 2.857056735765573}, 4);
            std::vector<std::array<double, 2>> pts;
            for (const auto& q : o4.points) pts.push_back({q[0], q[1]});
            core::DrivenSineOscillator thin4 = osc;
            thin4.amplitude = Interval(a4);
            const auto rc = core::certifyOrbit(thin4, pts, {0, 0, 0, 0}, 1e-8);
            if (verbose) std::printf("period 4 certified %d contraction %.3g\n", int(rc.certified), rc.contraction);
            require(rc.certified && rc.contraction < 0.1, "period-4 orbit certified");
            // Validated Newton refinement lets the boxes shrink to 1e-11 (unrefined seeds need 1e-8).
            const auto refined = core::refineOrbit(thin4, pts, {0, 0, 0, 0});
            require(core::certifyOrbit(thin4, refined, {0, 0, 0, 0}, 1e-11).certified, "refined period-4 orbit certified in 1e-11 boxes");
            // A proved branch of period-4 orbits, continued 2e-4 down in amplitude in linked pieces.
            const auto branch = core::certifyBranch(osc, a4, a4 - 2e-4, refined, {0, 0, 0, 0}, 1e-12, 400);
            if (verbose) std::printf("branch: reached %.12g in %zu pieces, radius <= %g\n", branch.amplitudeReached, branch.pieces, branch.largestRadius);
            require(branch.certified && branch.pieces > 1, "period-4 branch continued");
        }
        std::cout << "validated oscillator tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
