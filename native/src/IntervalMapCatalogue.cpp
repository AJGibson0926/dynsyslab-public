// The catalogue of one-dimensional maps and their exact facts (core/IntervalMaps.hpp).
// Default parameter values, start states and presets are data: resources/settings/systems/<id>.json (core/SystemSettings.hpp).
#include <dynsyslab/core/IntervalMaps.hpp>
#include <dynsyslab/core/SystemSettings.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
constexpr double kPi = 3.141592653589793238462643383279502884;
constexpr double kLn2 = 0.693147180559945309417232121458176568;
// The accumulation of the logistic map's period doublings (Feigenbaum 1978, J. Stat. Phys. 19:25): entropy 0 up to it.
constexpr double kLogisticFeigenbaum = 3.5699456718695445;

double arcsine01(double x) { return (x <= 0 || x >= 1) ? 0.0 : 1 / (kPi * std::sqrt(x * (1 - x))); }
double arcsineSymmetric(double x) { return std::abs(x) >= 1 ? 0.0 : 1 / (kPi * std::sqrt(1 - x * x)); }

// Parry's density of the beta-transformation: sum over n of beta^-n [x < T^n(1)], normalized (Parry 1960).
std::function<double(double)> parryDensity(double beta) {
    std::vector<double> orbit{1.0};
    double t = 1.0, weight = 1.0, total = 1.0;
    for (int n = 1; n < 200 && weight > 1e-18; ++n) {
        t = beta * t; t -= std::floor(t);
        if (t < 1e-12 || 1 - t < 1e-12) break;   // the expansion of 1 ends (T^n(1) = 0 up to rounding)
        weight /= beta;
        orbit.push_back(t);
        total += weight * t;
    }
    return [orbit, beta, total](double x) {
        if (x < 0 || x >= 1) return 0.0;
        double sum = 0, w = 1;
        for (const double t : orbit) { if (x < t) sum += w; w /= beta; }
        return sum / total;
    };
}

std::vector<IntervalMapDescriptor> build() {
    std::vector<IntervalMapDescriptor> out{
        {"logistic_map", "Logistic map", R"(x_{n+1} = r\,x_n(1 - x_n))",
         {{"r", {}, 0.0, 4.0, "growth rate"}}, {}, "May 1976, Nature 261:459"},
        {"tent_map", "Tent map", R"(x_{n+1} = s\,\min(x_n,\,1 - x_n))",
         {{"s", {}, 0.0, 2.0, "slope"}}, {}, "Collet & Eckmann 1980, Iterated Maps on the Interval"},
        {"doubling_map", "Doubling (Bernoulli) map", R"(x_{n+1} = b\,x_n \bmod 1)",
         {{"b", {}, 2.0, 16.0, "integer multiplier"}}, {}, "Lasota & Mackey 1994, Chaos, Fractals and Noise, sec. 4.1"},
        {"beta_transformation", "Beta-transformation", R"(x_{n+1} = \beta\,x_n \bmod 1)",
         {{"beta", {}, 1.0001, 16.0, "base"}}, {}, "Renyi 1957, Acta Math. Acad. Sci. Hungar. 8:477; Parry 1960, ibid. 11:401"},
        {"gauss_map", "Gauss map", R"(x_{n+1} = 1/x_n \bmod 1)", {}, {},
         "Khinchin 1964, Continued Fractions; Lasota & Mackey 1994, sec. 6.5"},
        {"sine_map", "Sine map", R"(x_{n+1} = a\,\sin(\pi x_n))",
         {{"a", {}, 0.0, 1.0, "amplitude"}}, {}, "Collet & Eckmann 1980, sec. II"},
        {"cubic_map", "Cubic map", R"(x_{n+1} = a\,x_n^3 + (1 - a)\,x_n)",
         {{"a", {}, 0.0, 4.0, "cubic coefficient"}}, {}, "Skjolding, Branner-Jorgensen, Christiansen & Jensen 1983, SIAM J. Appl. Math. 43:520"},
        {"circle_map", "Circle map (Arnold)", R"(\theta_{n+1} = \theta_n + \Omega - \tfrac{K}{2\pi}\sin(2\pi\theta_n) \bmod 1)",
         {{"omega", {}, 0.0, 1.0, "bare winding number"}, {"k", {}, 0.0, 4.0, "nonlinearity"}}, {},
         "Arnold 1961, Izv. Akad. Nauk SSSR Ser. Mat. 25:21; Shenker 1982, Physica D 5:405"},
        {"manneville_pomeau", "Manneville-Pomeau map", R"(x_{n+1} = x_n + x_n^{1+\alpha} \bmod 1)",
         {{"alpha", {}, 0.01, 4.0, "order of tangency at 0"}}, {},
         "Pomeau & Manneville 1980, Commun. Math. Phys. 74:189; Liverani, Saussol & Vaienti 1999, Ergod. Th. Dynam. Sys. 19:671"},
        {"chebyshev_map", "Chebyshev map", R"(x_{n+1} = T_n(x_n) = \cos(n \arccos x_n))",
         {{"n", {}, 2.0, 12.0, "degree"}}, {}, "Adler & Rivlin 1964, Proc. Amer. Math. Soc. 15:794"},
        {"unimodal_map", "Unimodal map of degree z", R"(x_{n+1} = 1 - a\,\lvert x_n\rvert^{z})",
         {{"a", {}, 0.0, 2.0, "height"}, {"z", {}, 1.01, 12.0, "degree of the critical point"}}, {},
         "Collet & Eckmann 1980; van der Weele, Capel & Kluiving 1987, Physica A 145:425"},
        {"lorenz_map", "Lorenz-like map", R"(x_{n+1} = \operatorname{sign}(x_n)\,(a\,\lvert x_n\rvert^{\nu} - 1))",
         {{"a", {}, 0.0, 2.0, "height"}, {"nu", {}, 0.05, 3.0, "exponent at the discontinuity"}}, {},
         "Guckenheimer & Williams 1979, Publ. Math. IHES 50:59; Rovella 1993, Bol. Soc. Bras. Mat. 24:233"},
    };
    for (auto& d : out) {
        SystemConfiguration standard;
        standard.identifier = d.identifier;
        for (auto& p : d.parameters) standard.parameters[p.name] = p.value = defaultParameter(standard, p.name);
        const auto start = defaultInitialState(standard);
        if (start.size() != 1) throw std::runtime_error("the settings file systems/" + d.identifier + ".json needs one initial value");
        d.defaultStart = start[0];
    }
    return out;
}
}  // namespace

const std::vector<IntervalMapDescriptor>& intervalMapCatalogue() {
    static const auto catalogue = build();
    return catalogue;
}

const IntervalMapDescriptor& intervalMapDescriptor(const std::string& identifier) {
    for (const auto& d : intervalMapCatalogue()) if (d.identifier == identifier) return d;
    throw std::invalid_argument("unknown interval map: " + identifier);
}

bool isIntervalMap(const std::string& identifier) {
    const auto& c = intervalMapCatalogue();
    return std::any_of(c.begin(), c.end(), [&](const auto& d) { return d.identifier == identifier; });
}

IntervalMapFacts IntervalMap::facts() const {
    IntervalMapFacts f;
    const auto& id = identifier_;
    if (id == "logistic_map") {
        const double r = parameter("r");
        if (r == 4) {   // conjugate to the tent map by x = sin^2(pi y / 2) (Ulam & von Neumann 1947, Bull. AMS 53:1120)
            f.density = arcsine01; f.densityFormula = R"(\frac{1}{\pi\sqrt{x(1-x)}})";
            f.lyapunov = kLn2; f.topologicalEntropy = kLn2;
            f.source = "Ulam & von Neumann 1947, Bull. Amer. Math. Soc. 53:1120";
        } else if (r < 1) { f.lyapunov = std::log(r); f.topologicalEntropy = 0; f.source = "attracting fixed point 0"; }
        else if (r < 3) { f.lyapunov = std::log(std::abs(2 - r)); f.topologicalEntropy = 0; f.source = "attracting fixed point 1 - 1/r"; }
        else if (r <= kLogisticFeigenbaum) { f.topologicalEntropy = 0; f.source = "period-doubling regime (Milnor & Thurston 1988)"; }
    } else if (id == "tent_map") {
        const double s = parameter("s");
        f.topologicalEntropy = s > 1 ? std::log(s) : 0.0;
        f.lyapunov = std::log(s);
        if (s == 2) { f.density = [](double x) { return x >= 0 && x <= 1 ? 1.0 : 0.0; }; f.densityFormula = "1"; }
        f.source = "|f'| = s everywhere; Misiurewicz & Szlenk 1980, Studia Math. 67:45";
    } else if (id == "doubling_map") {
        const double b = parameter("b");
        f.density = [](double x) { return x >= 0 && x < 1 ? 1.0 : 0.0; }; f.densityFormula = "1";
        f.lyapunov = std::log(b); f.topologicalEntropy = std::log(b);
        f.source = "Lebesgue measure is invariant; |f'| = b";
    } else if (id == "beta_transformation") {
        const double beta = parameter("beta");
        f.density = parryDensity(beta);
        f.densityFormula = R"(\frac{1}{C}\sum_{n\ge0}\beta^{-n}\,[x < T^n(1)])";
        f.lyapunov = std::log(beta); f.topologicalEntropy = std::log(beta);
        f.source = "Parry 1960, Acta Math. Acad. Sci. Hungar. 11:401; Hofbauer 1978, Israel J. Math. 31:16";
    } else if (id == "gauss_map") {
        f.density = [](double x) { return x > 0 && x <= 1 ? 1 / (kLn2 * (1 + x)) : 0.0; };
        f.densityFormula = R"(\frac{1}{\ln 2\,(1+x)})";
        f.lyapunov = kPi * kPi / (6 * kLn2);
        f.topologicalEntropy = std::numeric_limits<double>::infinity();
        f.source = "Gauss's measure; Levy 1929, Bull. Soc. Math. France 57:178 (the exponent pi^2 / (6 ln 2))";
    } else if (id == "cubic_map") {
        const double a = parameter("a");
        if (a == 4) {   // T_3
            f.density = arcsineSymmetric; f.densityFormula = R"(\frac{1}{\pi\sqrt{1-x^2}})";
            f.lyapunov = std::log(3.0); f.topologicalEntropy = std::log(3.0);
            f.source = "at a = 4 the map is the Chebyshev polynomial T_3 (Adler & Rivlin 1964)";
        } else if (a <= 1) { f.topologicalEntropy = 0; f.source = "monotone for a <= 1"; }
    } else if (id == "chebyshev_map") {
        const double n = parameter("n");
        f.density = arcsineSymmetric; f.densityFormula = R"(\frac{1}{\pi\sqrt{1-x^2}})";
        f.lyapunov = std::log(n); f.topologicalEntropy = std::log(n);
        f.source = "Adler & Rivlin 1964, Proc. Amer. Math. Soc. 15:794";
    } else if (id == "unimodal_map") {
        const double a = parameter("a"), z = parameter("z");
        if (a == 2) {
            f.topologicalEntropy = kLn2;
            if (z == 2) {
                f.density = arcsineSymmetric; f.densityFormula = R"(\frac{1}{\pi\sqrt{1-x^2}})";
                f.lyapunov = kLn2;
            }
            f.source = "full unimodal map: two full laps; for z = 2 it is T_2";
        }
    } else if (id == "lorenz_map") {
        if (parameter("a") == 2) { f.topologicalEntropy = kLn2; f.source = "two full increasing branches"; }
    } else if (id == "manneville_pomeau") {
        f.topologicalEntropy = kLn2;
        if (parameter("alpha") >= 1) { f.lyapunov = 0.0; f.source = "infinite invariant measure for alpha >= 1 (Thaler 1980)"; }
        else f.source = "two full branches";
    } else if (id == "circle_map") {
        const double k = parameter("k");
        if (k <= 1) { f.topologicalEntropy = 0; f.source = "a homeomorphism of the circle for K <= 1"; }
        if (k == 0) { f.lyapunov = 0.0; f.density = [](double x) { return x >= 0 && x < 1 ? 1.0 : 0.0; }; f.densityFormula = "1"; }
    } else if (id == "sine_map") {
        if (parameter("a") < 0.25) { f.lyapunov = std::log(parameter("a") * kPi); f.topologicalEntropy = 0; f.source = "attracting fixed point 0"; }
    }
    return f;
}

}  // namespace dynsyslab::core
