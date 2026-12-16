#include <dynsyslab/core/EigenfunctionMeasures.hpp>

#include <dynsyslab/core/System.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using Complex = std::complex<double>;
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

double norm(const std::vector<Complex>& v) {
    double sum = 0;
    for (const auto z : v) sum += std::norm(z);
    return std::sqrt(sum);
}
}  // namespace

struct EigenfunctionMeasures::Plant {
    std::unique_ptr<ODESystem> system;      // the drift; empty when the equations are unknown
    std::vector<double> additive;           // an additive input matrix replaces the system's
    std::size_t states{}, inputs{};
    std::vector<double> input(const double* x) const { return additive.empty() ? system->inputMatrix(x) : additive; }
    std::vector<double> drift(const double* x) const {
        std::vector<double> f(states);
        system->rhsWithInput(0, x, 0, f.data());
        return f;
    }
};

EigenfunctionMeasures::~EigenfunctionMeasures() = default;
EigenfunctionMeasures::EigenfunctionMeasures(EigenfunctionMeasures&&) noexcept = default;

EigenfunctionMeasures::EigenfunctionMeasures(const KoopmanModel& model, const std::vector<double>& probe)
    : model_(model), plant_(std::make_unique<Plant>()) {
    auto& plant = *plant_;
    const bool state = !model.requiresExternalCoordinates();
    plant.states = state ? model.stateDimension() : 0;
    std::string derivative = state ? "" : "psi is a function of history coordinates, not of the state", drift, input;
    if (state && probe.size() != plant.states) throw std::invalid_argument("The probe is not a state of this K-ROM");
    if (derivative.empty()) {
        try {
            for (const auto z : model.stateJacobian(probe.data()))
                if (!std::isfinite(std::abs(z))) derivative = "the derivative of psi is not finite";
        } catch (const std::exception& error) { derivative = error.what(); }
    }
    try {
        if (model.systemConfiguration().identifier.empty()) throw std::invalid_argument("");
        plant.system = createSystem(model.systemConfiguration());
    } catch (const std::exception&) { drift = "the system's equations are not known"; }
    plant.additive = model.additiveInputMatrix();
    if (plant.additive.empty() && !plant.system) input = "the input matrix B is not known";
    else if (state) {
        try {
            const auto B = plant.input(probe.data());
            plant.inputs = plant.states ? B.size() / plant.states : 0;
            if (std::all_of(B.begin(), B.end(), [](double b) { return b == 0; })) input = "the system has no input";
        } catch (const std::exception& error) { input = error.what(); }
    }
    const auto first = [](std::initializer_list<std::string> reasons) {
        for (const auto& r : reasons) if (!r.empty()) return r;
        return std::string{};
    };
    const std::string single = plant.inputs == 1 || !input.empty() ? "" : "needs a single input";
    // xdot_1 = x_2 with the input in the second equation, tried at the probe and beside it.
    std::string second = plant.states == 2 ? "" : "needs a two-state system";
    if (const auto missing = first({derivative, drift, input, single, second}); missing.empty()) {
        for (const double shift : {0.0, 0.13, -0.21}) {
            const std::vector<double> x{probe[0] * (1 + 0.1 * shift), probe[1] + shift};
            if (std::abs(plant.drift(x.data())[0] - x[1]) > 1e-9 * (1 + std::abs(x[1])) || plant.input(x.data())[0] != 0)
                second = "needs a second-order system (dx_1/dt = x_2 with the input in the second equation)";
        }
    }
    const auto add = [&](const char* id, const char* name, const char* formula, bool isSigned, std::string reason) {
        measures_.push_back({id, name, formula, isSigned, reason.empty(), std::move(reason)});
    };
    add("value", "\xCF\x88", "\\psi", false, "");
    add("gradient", "|\xE2\x88\x87\xCF\x88|", "|\\nabla\\psi|", false, derivative);
    add("input", "|\xE2\x88\x87\xCF\x88\xC2\xB7" "B|", "|\\nabla\\psi\\cdot B|", false, first({derivative, input}));
    add("alignment", "Alignment with B", "|\\nabla\\psi\\cdot B| / (|\\nabla\\psi| |B|)", false, first({derivative, input}));
    add("slow_rate", "Slow rate", "slow rate", true, first({derivative, drift, input, single, second}));
    add("fold", "Folding", "folding", true, first({derivative, plant.states == 2 ? "" : "needs a two-state system"}));
    add("feedforward", "Feedforward error", "|(\\nabla\\psi\\cdot f - \\lambda\\psi) / (\\nabla\\psi\\cdot B)|", false,
        first({derivative, drift, input, single}));
}

const EigenfunctionMeasure& EigenfunctionMeasures::measure(const std::string& id) const {
    for (const auto& m : measures_) if (m.id == id) return m;
    throw std::invalid_argument("Unknown eigenfunction measure " + id
                                + " (value, gradient, input, alignment, slow_rate, fold, feedforward)");
}

std::vector<double> EigenfunctionMeasures::evaluate(const std::string& id, const std::vector<EigenfunctionFactors>& members,
                                                    const double* x) const {
    if (!measure(id).available) throw std::invalid_argument(measure(id).name + " is not available: " + measure(id).reason);
    const auto psi = model_.evaluate(x), jacobian = model_.stateJacobian(x);
    return evaluate(id, members, x, psi.data(), jacobian.data());
}

std::vector<double> EigenfunctionMeasures::evaluate(const std::string& id, const std::vector<EigenfunctionFactors>& members,
                                                    const double* x, const Complex* psi, const Complex* jacobian) const {
    const auto& wanted = measure(id);
    if (!wanted.available) throw std::invalid_argument(wanted.name + " is not available: " + wanted.reason);
    if (id == "value") throw std::invalid_argument("psi itself is complex; evaluate the K-ROM");
    const auto n = plant_->states;
    const bool usesInput = id == "input" || id == "alignment" || id == "feedforward", usesDrift = id == "feedforward";
    const auto B = usesInput ? plant_->input(x) : std::vector<double>{};
    const auto f = usesDrift ? plant_->drift(x) : std::vector<double>{};
    std::vector<double> out;
    for (const auto& factors : members) {
        Complex value = 1, rate = 0;
        for (const auto& [mode, power] : factors) {
            if (mode >= model_.liftedDimension()) throw std::out_of_range("A mode index is outside the spectrum");
            value *= std::pow(psi[mode], double(power));
            if (usesDrift || id == "slow_rate") rate += double(power) * model_.continuousEigenvalues().at(mode);
        }
        std::vector<Complex> gradient(n);
        for (std::size_t k = 0; k < factors.size(); ++k) {
            const auto& [mode, power] = factors[k];
            if (!power) continue;
            Complex rest = double(power) * std::pow(psi[mode], double(power - 1));
            for (std::size_t other = 0; other < factors.size(); ++other)
                if (other != k) rest *= std::pow(psi[factors[other].first], double(factors[other].second));
            for (std::size_t a = 0; a < n; ++a) gradient[a] += rest * jacobian[mode * n + a];
        }
        std::vector<Complex> b(usesInput ? plant_->inputs : 0);
        for (std::size_t i = 0; i < b.size(); ++i)
            for (std::size_t a = 0; a < n; ++a) b[i] += gradient[a] * B[a * b.size() + i];
        double result = kNaN;
        if (id == "gradient") result = norm(gradient);
        else if (id == "input") result = norm(b);
        else if (id == "alignment") {
            result = 0;
            for (std::size_t i = 0; i < b.size(); ++i) {
                double column = 0;
                for (std::size_t a = 0; a < n; ++a) column += B[a * b.size() + i] * B[a * b.size() + i];
                if (column > 0) result = std::max(result, std::abs(b[i]) / (norm(gradient) * std::sqrt(column)));
            }
        } else if (id == "fold") {
            // A real pair gives one coordinate, which cannot fold over two states.
            const double det = std::imag(std::conj(gradient[0]) * gradient[1]), size = std::norm(gradient[0]) + std::norm(gradient[1]);
            if (std::any_of(factors.begin(), factors.end(), [&](const auto& p) { return model_.continuousEigenvalues().at(p.first).imag() != 0; }))
                result = 2 * det / size;
        } else if (id == "slow_rate") {
            const auto chi = gradient[0] / gradient[1];
            if (rate.imag() != 0) result = chi.real() + (std::abs(rate) - rate.real()) / rate.imag() * chi.imag();
        } else if (id == "feedforward") {
            Complex defect = -rate * value;
            for (std::size_t a = 0; a < n; ++a) defect += gradient[a] * f[a];
            result = std::abs(defect / b[0]);
        }
        out.push_back(std::isfinite(result) ? result : kNaN);
    }
    return out;
}

}  // namespace dynsyslab::core
