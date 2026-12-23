#include "SystemSupport.hpp"
#include "HodgkinHuxleyRates.hpp"

#include <cmath>
#include <stdexcept>
#include <utility>

namespace dynsyslab::core::detail {
namespace {

std::unique_ptr<ODESystem> hindmarshRose(SystemConfiguration configuration) {
    const double a = resolvedParameter(configuration, "a"), b = resolvedParameter(configuration, "b");
    const double c = resolvedParameter(configuration, "c"), d = resolvedParameter(configuration, "d");
    const double r = resolvedParameter(configuration, "r"), s = resolvedParameter(configuration, "s");
    const double xRest = resolvedParameter(configuration, "x_r"), current = resolvedParameter(configuration, "current");
    auto rhs = [a, b, c, d, r, s, xRest, current]
        (double, const double* x, double input, double* out) {
        out[0] = x[1] - a*x[0]*x[0]*x[0] + b*x[0]*x[0] - x[2] + current + input;
        out[1] = c - d*x[0]*x[0] - x[1];
        out[2] = r * (s * (x[0] - xRest) - x[2]);
    };
    auto jacobian = [a, b, d, r, s](double, const double* x) {
        return std::vector<double>{
            -3.0*a*x[0]*x[0] + 2.0*b*x[0], 1.0, -1.0,
            -2.0*d*x[0], -1.0, 0.0,
            r*s, 0.0, -r};
    };
    return std::make_unique<FunctionalSystem>(descriptorFor("hindmarsh_rose"), configuration,
        selectedInitial(configuration), rhs, jacobian,
        [](const double*) { return std::vector<double>{1.0, 0.0, 0.0}; },
        [](double, const double* x) { return genericInvalid(x, 3); });
}

HodgkinHuxleyRates rateDerivatives(double voltage) {
    constexpr double step = 1.0e-4;
    const auto plus = hodgkinHuxleyRates(voltage + step), minus = hodgkinHuxleyRates(voltage - step);
    return {
        (plus.am - minus.am) / (2.0 * step), (plus.bm - minus.bm) / (2.0 * step),
        (plus.ah - minus.ah) / (2.0 * step), (plus.bh - minus.bh) / (2.0 * step),
        (plus.an - minus.an) / (2.0 * step), (plus.bn - minus.bn) / (2.0 * step)};
}

std::unique_ptr<ODESystem> hodgkinHuxley(SystemConfiguration configuration) {
    const double capacitance = resolvedParameter(configuration, "capacitance");
    const double gNa = resolvedParameter(configuration, "g_na"), gK = resolvedParameter(configuration, "g_k");
    const double gL = resolvedParameter(configuration, "g_l"), eNa = resolvedParameter(configuration, "e_na");
    const double eK = resolvedParameter(configuration, "e_k"), eL = resolvedParameter(configuration, "e_l");
    const double bias = resolvedParameter(configuration, "bias_current");
    auto rhs = [capacitance, gNa, gK, gL, eNa, eK, eL, bias]
        (double, const double* x, double input, double* out) {
        const auto rate = hodgkinHuxleyRates(x[0]);
        const double ionic = gNa*x[1]*x[1]*x[1]*x[2]*(x[0] - eNa)
            + gK*x[3]*x[3]*x[3]*x[3]*(x[0] - eK) + gL*(x[0] - eL);
        out[0] = 1000.0 * (bias + input - ionic) / capacitance;
        out[1] = 1000.0 * (rate.am * (1.0 - x[1]) - rate.bm * x[1]);
        out[2] = 1000.0 * (rate.ah * (1.0 - x[2]) - rate.bh * x[2]);
        out[3] = 1000.0 * (rate.an * (1.0 - x[3]) - rate.bn * x[3]);
    };
    auto jacobian = [capacitance, gNa, gK, gL, eNa, eK]
        (double, const double* x) {
        const auto rate = hodgkinHuxleyRates(x[0]), derivative = rateDerivatives(x[0]);
        const double scale = 1000.0 / capacitance;
        std::vector<double> matrix(16, 0.0);
        matrix[0] = -scale * (gNa*x[1]*x[1]*x[1]*x[2]
            + gK*x[3]*x[3]*x[3]*x[3] + gL);
        matrix[1] = -scale * 3.0*gNa*x[1]*x[1]*x[2]*(x[0] - eNa);
        matrix[2] = -scale * gNa*x[1]*x[1]*x[1]*(x[0] - eNa);
        matrix[3] = -scale * 4.0*gK*x[3]*x[3]*x[3]*(x[0] - eK);
        matrix[4] = 1000.0 * (derivative.am*(1.0 - x[1]) - derivative.bm*x[1]);
        matrix[5] = 1000.0 * (-rate.am - rate.bm);
        matrix[8] = 1000.0 * (derivative.ah*(1.0 - x[2]) - derivative.bh*x[2]);
        matrix[10] = 1000.0 * (-rate.ah - rate.bh);
        matrix[12] = 1000.0 * (derivative.an*(1.0 - x[3]) - derivative.bn*x[3]);
        matrix[15] = 1000.0 * (-rate.an - rate.bn);
        return matrix;
    };
    auto input = [capacitance](const double*) {
        return std::vector<double>{1000.0 / capacitance, 0.0, 0.0, 0.0};
    };
    auto invalid = [](double, const double* x) {
        return genericInvalid(x, 4) || std::abs(x[0]) > 1.0e5
            || x[1] < -1.0 || x[1] > 2.0 || x[2] < -1.0 || x[2] > 2.0
            || x[3] < -1.0 || x[3] > 2.0;
    };
    return std::make_unique<FunctionalSystem>(descriptorFor("hodgkin_huxley"), configuration,
        selectedInitial(configuration),
        rhs, jacobian, input, invalid);
}

// FitzHugh-Nagumo (Bonhoeffer-van der Pol) oscillator, optionally with a third linear variable, driven through the system's
// standard input (the driver or a controller enters the first equation, B = e_x):
//   x' = x - x^3/3 - y - g w + bias + u,   y' = c (x + a - b y),   [w' = gam (x - w)  when variables = 3]
// FitzHugh 1961, Biophys. J. 1:445; Nagumo, Arimoto & Yoshizawa 1962, Proc. IRE 50:2061; the periodically forced form as in
// Rajasekar & Lakshmanan 1988, Physica D 32:146; the third variable is a linear recovery/synaptic current of the
// FitzHugh-Rinzel class (Rinzel 1987, Lect. Notes Biomath. 71:134). div = 1 - x^2 - c b [- gam].
std::unique_ptr<ODESystem> fitzhughNagumo(SystemConfiguration configuration) {
    const std::size_t variables = resolvedIntegerParameter(configuration, "variables");
    if (variables != 2 && variables != 3) throw std::invalid_argument("fitzhugh_nagumo: variables must be 2 or 3");
    const double a = resolvedParameter(configuration, "a"), b = resolvedParameter(configuration, "b");
    const double c = resolvedParameter(configuration, "c"), bias = resolvedParameter(configuration, "bias_current");
    // The third variable's coefficients are part of the configuration only when it is there.
    const double g = variables == 3 ? resolvedParameter(configuration, "g") : 0.0;
    const double gam = variables == 3 ? resolvedParameter(configuration, "gam") : 0.0;
    const std::size_t n = variables;
    auto initial = selectedInitial(configuration);
    if (configuration.initialState.empty()) initial.resize(n);
    auto rhs = [a, b, c, bias, g, gam, n](double, const double* x, double input, double* out) {
        out[0] = x[0] - x[0]*x[0]*x[0]/3.0 - x[1] + bias + input - (n == 3 ? g*x[2] : 0.0);
        out[1] = c * (x[0] + a - b*x[1]);
        if (n == 3) out[2] = gam * (x[0] - x[2]);
    };
    auto jacobian = [b, c, g, gam, n](double, const double* x) {
        if (n == 2) return std::vector<double>{1.0 - x[0]*x[0], -1.0, c, -c*b};
        return std::vector<double>{1.0 - x[0]*x[0], -1.0, -g, c, -c*b, 0.0, gam, 0.0, -gam};
    };
    auto input = [n](const double*) { return n == 2 ? std::vector<double>{1.0, 0.0} : std::vector<double>{1.0, 0.0, 0.0}; };
    auto descriptor = descriptorFor("fitzhugh_nagumo", n);
    if (n == 3) { descriptor.stateNames = {"x", "y", "w"}; descriptor.stateLabels = {"x", "y", "w"}; }
    return std::make_unique<FunctionalSystem>(descriptor, configuration, std::move(initial),
        rhs, jacobian, input, [n](double, const double* x) { return genericInvalid(x, n); });
}

}  // namespace

std::unique_ptr<ODESystem> makeBiologicalSystem(const SystemConfiguration& configuration) {
    if (configuration.identifier == "hindmarsh_rose") return hindmarshRose(configuration);
    if (configuration.identifier == "hodgkin_huxley") return hodgkinHuxley(configuration);
    if (configuration.identifier == "fitzhugh_nagumo") return fitzhughNagumo(configuration);
    return {};
}

}  // namespace dynsyslab::core::detail
