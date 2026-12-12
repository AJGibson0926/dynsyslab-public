// Tests of double-double arithmetic, map cascades (core/MapCascade.hpp), renormalization modes
// (core/RenormalizationModes.hpp) and the half-period map (core/HalfPeriodMap.hpp).
#include <dynsyslab/core/HalfPeriodMap.hpp>
#include <dynsyslab/core/MapCascade.hpp>
#include <dynsyslab/core/RenormalizationModes.hpp>
#include <dynsyslab/core/System.hpp>

#include <cmath>
#include <complex>
#include <iostream>
#include <stdexcept>

namespace {
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
using DD = dynsyslab::numerics::DoubleDouble;
double ddAbs(DD v) { return std::abs(v.toDouble()); }
}  // namespace

int main() {
    try {
        using namespace dynsyslab::core;
        {   // Double-double: 1/3 * 3 = 1 and (sqrt 2)^2 = 2 to ~1e-31; sin(pi/6) = 1/2.
            const DD third = DD(1) / DD(3);
            require(ddAbs(third * DD(3) - DD(1)) < 1e-31, "dd division");
            const DD r = dynsyslab::numerics::sqrt(DD(2));
            require(ddAbs(r * r - DD(2)) < 1e-31, "dd square root");
            DD s, c;
            dynsyslab::numerics::sinCos(dynsyslab::numerics::kDoubleDoublePi / DD(6), s, c);
            require(ddAbs(s - DD(0.5)) < 1e-31 && ddAbs(c * c - DD(0.75)) < 1e-31, "dd sin and cos");
            require(ddAbs(parseDoubleDouble("0.1") * DD(10) - DD(1)) < 1e-31, "decimal parsing");
        }
        {   // Logistic map: flips at r = 3 and 1 + sqrt 6; delta_k -> delta; the 2 -> 1 merge solves r^3 - 2r^2 - 4r - 8 = 0.
            MapFamily f;
            f.kind = MapFamilyKind::Logistic;
            MapCascadeOptions o;
            o.parameterStart = 2.8;
            o.parameterStep = 0.01;
            o.levels = 10;
            o.merges = 3;
            const auto r = mapCascade(f, o);
            require(r.flips.size() == 10, "ten logistic flips");
            require(ddAbs(r.flips[0].parameter - DD(3)) < 1e-28, "first flip at 3");
            require(ddAbs(r.flips[1].parameter - (DD(1) + dynsyslab::numerics::sqrt(DD(6)))) < 1e-28, "second flip at 1 + sqrt 6");
            const auto& a = r.flips;
            const DD d8 = (a[7].parameter - a[6].parameter) / (a[8].parameter - a[7].parameter);
            require(ddAbs(d8 - feigenbaumDelta()) < 1e-5, "delta_k near delta");
            require(ddAbs(r.accumulation - parseDoubleDouble("3.5699456718709449018420051513864989")) < 1e-12, "r_inf");
            require(r.merges.size() == 3, "three merges");
            const DD m = r.merges[0].parameter;
            require(ddAbs(m * m * m - DD(2) * m * m - DD(4) * m - DD(8)) < 1e-26, "logistic 2 -> 1 merge");
            require(r.merges[0].orbitMultiplier < -1 && r.merges[1].orbitMultiplier < -1, "merges land on repelling orbits");
        }
        {   // Henon map, b = 0.3: the fixed point flips at a = 3 (1 - b)^2 / 4.
            MapFamily f;
            f.kind = MapFamilyKind::Henon;
            f.b = 0.3;
            MapCascadeOptions o;
            o.parameterStart = 0.2;
            o.parameterStep = 0.01;
            o.levels = 6;
            const auto r = mapCascade(f, o);
            require(r.flips.size() == 6, "six Henon flips");
            require(ddAbs(r.flips[0].parameter - DD(3 * 0.49) / DD(4)) < 1e-15, "Henon first flip");
            require(std::abs(r.flips[2].otherMultiplier + std::pow(0.3, 4)) < 1e-12, "other multiplier = -det = -b^p");
            f.b = -0.2;
            o.levels = 4;
            const auto reverse = mapCascade(f, o);
            require(reverse.flips.size() == 4, "Hénon continuation recovers when the reference start escapes");
            require(ddAbs(reverse.flips[1].parameter - parseDoubleDouble("1.6")) < 1e-15,
                    "the negative-b Hénon period-two orbit flips at a = 1.6");
        }
        {   // Renormalization fixed point and modes: alpha = -2.502907875..., delta = 4.669201609..., conjugacy eigenvalues
            // alpha^-2 and alpha^-4, all coordinates of g* itself zero.
            const auto m = renormalizationModes(kDefaultRenormalizationModeTerms, 6);
            require(std::abs(m.fixedPoint.alpha + 2.502907875095892822) < 1e-11, "alpha");
            require(m.modes.size() >= 4 && m.modes[0].kind == "unstable", "one unstable mode first");
            require(std::abs(m.modes[0].eigenvalue - 4.669201609102990672) < 1e-9, "delta from DR");
            bool c1 = false, c2 = false;
            const double a2 = 1 / (m.fixedPoint.alpha * m.fixedPoint.alpha);
            for (const auto& mode : m.modes) {
                if (mode.kind == "coordinate_change" && std::abs(mode.eigenvalue - a2) < 1e-8) c1 = true;
                if (mode.kind == "coordinate_change" && std::abs(mode.eigenvalue - a2 * a2) < 1e-8) c2 = true;
            }
            require(c1 && c2, "conjugacy eigenvalues alpha^-2 and alpha^-4");
            std::vector<double> g;
            for (const double x : m.nodes) g.push_back(m.fixedPoint.value(x));
            for (const double v : modeCoordinates(m, g)) require(std::abs(v) < 1e-14, "g* has zero coordinates");
        }
        {   // Half-period map of the driven pendulum theta'' + 0.75 theta' + 2.25 sin theta = 2.25 gamma cos t: Q(Q(x)) = P(x);
            // at gamma = 1.06 the attracting period-1 orbit is asymmetric and Q maps it to a different fixed point of P,
            // its mirror twin; the Q-orbit through it has period 2 and D Q^2 = D P there.
            const double pi = std::acos(-1.0), T = 2 * pi;
            SystemConfiguration c;
            c.identifier = "nonlinear_pendulum";
            c.parameters = {{"length_m", 1.0}, {"mass_kg", 1.0}, {"gravity_m_s2", 2.25}, {"damping_n_m_s", 0.75}};
            const SinusoidalDriver drive{2.25 * 1.06, 1 / T, 0.0};
            const auto system = createSystem(c);
            HalfPeriodSettings h;
            h.angles = {0};
            require(halfPeriodDefect(*system, drive, h, {0.3, 1.2}) < 1e-11, "Q o Q = P");
            StroboscopicSettings s;
            s.angles = {0};
            std::vector<double> x{-pi / 2, 0.0};
            for (int k = 0; k < 300; ++k) x = stroboscopicMap(*system, drive, s, x);
            const auto a = forcedPeriodicOrbit(*system, drive, s, x, 1);
            const auto q = halfPeriodMap(*system, drive, h, a.points[0]);
            const auto twin = forcedPeriodicOrbit(*system, drive, s, q, 1);
            require(std::abs(std::remainder(twin.points[0][0] - a.points[0][0], 2 * pi)) > 0.1, "the twin is a different orbit");
            require(std::abs(twin.points[0][0] - q[0]) < 1e-9 || std::abs(std::remainder(twin.points[0][0] - q[0], 2 * pi)) < 1e-9,
                    "Q maps a fixed point of P to a fixed point of P");
            const auto pair = halfPeriodOrbit(*system, drive, h, a.points[0], 2);
            require(!pair.multipliers.empty(), "Q-orbit of period 2");
            std::complex<double> pq = 1, pp = 1;
            for (const auto& v : pair.multipliers) pq *= v;
            for (const auto& v : a.multipliers) pp *= v;
            require(std::abs(pq - pp) < 1e-9 * std::abs(pp), "det DQ^2 = det DP");
            double tq = 0, tp = 0;
            for (const auto& v : pair.multipliers) tq += v.real();
            for (const auto& v : a.multipliers) tp += v.real();
            require(std::abs(tq - tp) < 1e-8, "DQ^2 at the orbit is DP");
        }
        std::cout << "map renormalization tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "map renormalization tests failed: " << e.what() << "\n";
        return 1;
    }
}
