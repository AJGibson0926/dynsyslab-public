// Tests of band merges as homoclinic tangencies and of their prediction from the flips (core/HomoclinicTangency.hpp).
#include <dynsyslab/core/HalfPeriodMap.hpp>
#include <dynsyslab/core/HomoclinicTangency.hpp>
#include <dynsyslab/core/MapCascade.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>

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
