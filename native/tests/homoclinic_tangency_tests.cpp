// Tests of band merges as homoclinic and heteroclinic tangencies and of their prediction from the flips
// (core/HomoclinicTangency.hpp).
#include <dynsyslab/core/HalfPeriodMap.hpp>
#include <dynsyslab/core/HomoclinicTangency.hpp>
#include <dynsyslab/core/MapCascade.hpp>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <utility>

using namespace dynsyslab::core;

static void require(bool ok, const std::string& what) { if (!ok) throw std::runtime_error(what); }

int main() {
    try {
        {   // Prediction: the logistic merges of mapCascade from eight flips alone.
            MapFamily f;
            MapCascadeOptions o;
            o.parameterStart = 2.8; o.parameterStep = 0.05; o.levels = 8; o.merges = 5;
            const auto r = mapCascade(f, o);
            require(r.flips.size() == 8 && r.merges.size() == 5, "logistic cascade");
            std::vector<double> flips;
            for (const auto& q : r.flips) flips.push_back(q.parameter.toDouble());
            const auto p = predictMerges(flips, 5);
            require(std::abs(p.accumulation - 3.5699456718709449) < 1e-11, "accumulation parameter");
            for (std::size_t k = 3; k <= 5; ++k) {
                const double gap = r.merges[k - 1].parameter.toDouble() - p.accumulation;
                require(std::abs(p.merges[k - 1] - r.merges[k - 1].parameter.toDouble()) < 2e-3 * gap, "predicted merge");
            }
        }
        // Henon with b -> 0: the tangency tends to the Misiurewicz parameter a = 1.54368901269... of 1 - a x^2, linearly in b.
        auto henon = [](double b) {
            PlanarFamily map = [b](double a, double* z, double* j) {
                if (j) { j[0] = -2 * a * z[0]; j[1] = 1; j[2] = b; j[3] = 0; }
                const double x = 1 - a * z[0] * z[0] + z[1];
                z[1] = b * z[0]; z[0] = x;
            };
            HomoclinicTangencyOptions o;
            o.saddleParameter = 1.5;
            o.saddleGuess = {0.54, 0.0};
            o.start = 1.5437; o.second = 1.5447;
            return homoclinicTangency(map, o);
        };
        const double limit = 1.5436890126920764;
        const auto small = henon(1e-6), larger = henon(1e-3);
        require(std::abs(small.parameter - limit) < 1e-5, "one-dimensional limit");
        const double slope = (larger.parameter - limit) / 1e-3;
        require(std::abs((small.parameter - limit) / 1e-6 - slope) < 0.02 * std::abs(slope), "linear in b");
        require(std::abs(larger.unstable * larger.stable + 1e-3) < 1e-12, "det = -b");
        require(std::abs(larger.refinement) < 1e-10, "converged in the number of images");
        {   // First merge as the heteroclinic tangency of W^u(P_1) (period 2) with W^s(Q_0): Takahasi's a** of the level map F^2,
            // the first contact of the two-band attractor with W^s(Q_0). The folds of W^u(P_1) meet W^s(Q_0) at a sequence of
            // parameters; the first (a**) and the next one, inside, differ by 0.7957 b_1, b_1 = b^2 the Jacobian of F^2. A long
            // orbit at b = 1e-3 switches bands at a** + 4e-7 and not at a** (research/theory-compendium/REFEREE-CLOSURE2.md, C).
            // The folds of W^u(Q_0) converge on those of W^u(P_1) by b_1 per image, so the homoclinic search finds the same values.
            auto both = [&](double b) {
                PlanarFamily map = [b](double a, double* z, double* j) {
                    if (j) { j[0] = -2 * a * z[0]; j[1] = 1; j[2] = b; j[3] = 0; }
                    const double x = 1 - a * z[0] * z[0] + z[1];
                    z[1] = b * z[0]; z[0] = x;
                };
                HeteroclinicTangencyOptions o;
                o.target.saddleParameter = 1.5;
                o.target.saddleGuess = {0.54, 0.0};
                o.target.start = 1.5437; o.target.second = 1.5447;
                o.target.contacts = 12;
                o.sourcePeriod = 2;
                o.sourceGuess = {0.9107, -0.244 * b};
                const auto het = heteroclinicTangency(map, o);
                const auto hom = homoclinicTangency(map, o.target);
                require(het.step == 2 && het.sourcePeriod == 2 && het.targetPoint == 0, "level map F^2");
                require(het.sourceUnstable < -1 && std::abs(het.sourceUnstable * het.sourceStable - b * b) < 1e-12, "P_1 a flipped saddle");
                const auto& c = het.tangency.contacts;
                require(c.size() >= 4, "several folds followed");
                require(het.tangency.parameter == *std::min_element(c.begin(), c.end()), "the first contact coming from the bands");
                const double inner = (*std::max_element(c.begin(), c.end()) - het.tangency.parameter) / (b * b);
                require(std::abs(hom.parameter - het.tangency.parameter) < 1e-12, "homoclinic folds converge on the heteroclinic ones");
                std::cout << "b " << b << ": a** " << het.tangency.parameter << ", next tangency + " << inner << " b^2\n";
                return std::pair{het.tangency.parameter, inner};
            };
            std::cout.precision(13);
            const auto [first3, inner3] = both(1e-3);
            const auto [first4, inner4] = both(1e-4);
            require(std::abs((first4 - limit) / 1e-4 - (first3 - limit) / 1e-3) < 0.01 * std::abs((first3 - limit) / 1e-3), "a** linear in b");
            require(std::abs(inner3 - 0.7957) < 0.01 && std::abs(inner4 - 0.7957) < 0.01, "the next tangency 0.7957 b_1 inside");
        }
        {   // Third merge (a period-4 saddle) at b = 1e-5: det DF^4 = b^4 = 1e-20 is far below rounding in the monodromy.
            MapFamily f;
            f.kind = MapFamilyKind::Quadratic;
            MapCascadeOptions c;
            c.parameterStart = 0.5; c.parameterStep = 0.05; c.levels = 5; c.merges = 3;
            const double third = mapCascade(f, c).merges.at(2).parameter.toDouble(), b = 1e-5;
            PlanarFamily map = [b](double a, double* z, double* j) {
                if (j) { j[0] = -2 * a * z[0]; j[1] = 1; j[2] = b; j[3] = 0; }
                const double x = 1 - a * z[0] * z[0] + z[1];
                z[1] = b * z[0]; z[0] = x;
            };
            double z[2]{0.1, 0};
            for (int i = 0; i < 4000; ++i) map(1.385, z, nullptr);
            HomoclinicTangencyOptions o;
            o.period = 4; o.saddleParameter = 1.385; o.saddleGuess = {z[0], z[1]};
            o.start = third; o.second = third + 1e-5; o.segment = 0.003;
            const auto t = homoclinicTangency(map, o);
            require(std::abs(t.parameter - third) < 5e-5, "third merge near the interval map's");
            require(std::abs(t.unstable * t.stable / 1e-20 - 1) < 1e-9, "the stable multiplier survives cancellation");
        }
        {   // First band merge of the driven pendulum and, for its half-period map, the crisis that fuses the mirror twins.
            SystemConfiguration c;
            c.identifier = "nonlinear_pendulum";
            c.parameters = {{"length_m", 1.0}, {"mass_kg", 1.0}, {"gravity_m_s2", 2.25}, {"damping_n_m_s", 0.75}};
            const auto system = createSystem(c);
            const SinusoidalDriver drive{0, 1 / (2 * std::acos(-1.0)), 0};
            HomoclinicTangencyOptions o;
            o.angles = {0};
            o.samples = 120;
            StroboscopicSettings s;
            s.angles = {0};
            s.stepsPerPeriod = 128;
            PlanarFamily full = [&](double a, double* z, double* j) {
                auto d = drive; d.amplitude = a;
                std::vector<double> m;
                const auto y = stroboscopicMap(*system, d, s, {z[0], z[1]}, &m);
                z[0] = y[0]; z[1] = y[1];
                if (j) for (int i = 0; i < 4; ++i) j[i] = m[std::size_t(i)];
            };
            auto d = drive; d.amplitude = 2.25 * 1.06;
            std::vector<double> x{-1.57, 0};
            for (int i = 0; i < 400; ++i) x = stroboscopicMap(*system, d, s, x);
            o.saddleParameter = d.amplitude; o.saddleGuess = x;
            o.start = 2.25 * 1.0859; o.second = 2.25 * 1.08595;
            const auto merge = homoclinicTangency(full, o);
            require(std::abs(merge.parameter / 2.25 - 1.0859472190) < 1e-9, "first band merge of the pendulum");
            require(std::abs(merge.homoclinicExponent - 0.55694) < 1e-4, "its homoclinic crisis exponent");

            HalfPeriodSettings h;
            h.angles = {0};
            h.stepsPerPeriod = 128;
            PlanarFamily half = [&](double a, double* z, double* j) {
                auto e = drive; e.amplitude = a;
                std::vector<double> m;
                const auto y = halfPeriodMap(*system, e, h, {z[0], z[1]}, &m);
                z[0] = y[0]; z[1] = y[1];
                if (j) for (int i = 0; i < 4; ++i) j[i] = m[std::size_t(i)];
            };
            d.amplitude = 2.25 * 0.9;
            x = {0, 0};
            for (int i = 0; i < 400; ++i) x = halfPeriodMap(*system, d, h, x);
            o.saddleParameter = d.amplitude; o.saddleGuess = x;
            o.start = 2.25 * 1.0968; o.second = 2.25 * 1.0969;
            o.continuationSteps = 100;
            const auto crisis = homoclinicTangency(half, o);
            require(std::abs(crisis.parameter / 2.25 - 1.0968535226) < 1e-8, "crisis of the mirror twins");
        }
        std::cout << "homoclinic tangency tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "homoclinic tangency tests failed: " << e.what() << "\n";
        return 1;
    }
}
