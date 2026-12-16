// core/CurveDistribution.hpp: every law integrates to one along every shape, and samples follow it.
#include <dynsyslab/core/CurveDistribution.hpp>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace core = dynsyslab::core;

int main() {
    const auto check = [](bool ok, const std::string& what) { if (!ok) throw std::runtime_error(what); };
    try {
        for (const auto shape : {core::CurveShape::line, core::CurveShape::circle, core::CurveShape::ellipse, core::CurveShape::star})
            for (const auto law : {core::CurveLaw::uniform, core::CurveLaw::gaussian, core::CurveLaw::exponential, core::CurveLaw::triangular})
                for (const double mean : {0.0, 0.3, 1.0})
                    for (const double spread : {0.2, 1.0, -1.0, 6.0}) {
                        core::CurveSpecification s;
                        s.shape = shape; s.law = law; s.mean = mean; s.spread = spread;
                        s.center = {1, -2}; s.unit = {2, 0.5}; s.size = 0.7; s.angle = 0.4;
                        const core::CurveDistribution curve(s);
                        const std::string name = std::string(core::curveShapeName(shape)) + " " + core::curveLawName(law) + " " + std::to_string(mean) + " " + std::to_string(spread);
                        constexpr int n = 4000, bins = 8;
                        double total = 0, most = 0;
                        std::vector<double> expected(bins), counted(bins);
                        for (int k = 0; k < n; ++k) {
                            const double value = curve.density((k + 0.5) / n * curve.length());
                            total += value * curve.length() / n;
                            expected[k * bins / n] += value * curve.length() / n;
                            most = std::max(most, value);
                        }
                        check(std::abs(total - 1) < 2e-2 && most <= curve.peak() * (1 + 1e-9), name + ": total " + std::to_string(total));
                        const auto points = curve.sample(4000, 11);
                        for (const auto& p : points) {
                            const double arc = curve.nearest(p);
                            const auto q = curve.point(arc);
                            check(std::hypot((p[0] - q[0]) / 2, (p[1] - q[1]) / 0.5) < 1e-5, name + ": a sample is off the curve");
                            counted[std::min<int>(bins - 1, int(arc / curve.length() * bins))] += 1.0 / points.size();
                        }
                        // Kolmogorov's distance between the binned laws; 4000 samples give 0.026 at the 1% level.
                        double a = 0, b = 0, gap = 0;
                        for (int k = 0; k < bins; ++k) { a += expected[k]; b += counted[k]; gap = std::max(gap, std::abs(a - b)); }
                        check(gap < 0.04, name + ": samples do not follow the density, " + std::to_string(gap));
                    }
        core::CurveSpecification s;
        s.size = 2;
        check(std::abs(core::CurveDistribution(s).length() - 12.566370614359172) < 1e-12, "a circle's length");
        s.shape = core::CurveShape::ellipse; s.aspect = 0.5;
        check(std::abs(core::CurveDistribution(s).length() - 9.688448220547675) < 1e-4, "an ellipse's length");
        s.shape = core::CurveShape::line;
        check(core::CurveDistribution(s).length() == 4, "a line reaches its size to both sides");
        s.law = core::CurveLaw::gaussian; s.spread = 0;
        bool refused = false;
        try { (void)core::CurveDistribution(s); } catch (const std::invalid_argument&) { refused = true; }
        check(refused, "a spread of zero is refused");
        std::cout << "curve distribution tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "curve distribution tests failed: " << error.what() << "\n";
        return 1;
    }
}
