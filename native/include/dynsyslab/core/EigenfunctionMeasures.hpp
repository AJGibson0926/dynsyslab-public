#pragma once
// What the gradient of an eigenfunction says about control, point by point. For xdot = f(x) + B(x) u and a pair
// grad psi . f = lambda psi, z = psi(x) obeys zdot = lambda z + b(x) u with b = grad psi . B (Kaiser, Kutz & Brunton 2021,
// Mach. Learn.: Sci. Technol. 2:035023), so everything the input can do to z is in b:
//   value        psi itself
//   gradient     |grad psi|: how fast psi varies with the state
//   input        |b|: the input's authority over the pair
//   alignment    |b| / (|grad psi| |B|), in [0, 1]: the share of the gradient the input reaches (largest input column)
//   slow_rate    Re chi + (|lambda| + sigma) Im chi / omega, chi = psi_1 / psi_2, lambda = -sigma + i omega: the rate at which the
//                tracking error of xdot_1 = x_2, xdot_2 = a(x) + g(x) u decays under the LQR feedback of the pair at high gain;
//                where it is negative no gain stabilizes the frozen loop (docs/architecture/TRACKING_PREDICTION.md, statement 4)
//   fold         2 det / (|psi_1|^2 + |psi_2|^2), det = Im(conj(psi_1) psi_2), in [-1, 1]: the orientation and distortion of
//                x -> (Re psi, Im psi); zero where the map folds and psi no longer determines the state
//   feedforward  |(grad psi . f - lambda psi) / b|: the input error that the pair's own defect makes in an exact
//                feedforward (statement 3); zero for an exact eigenfunction
// A product prod_j psi_j^{n_j} is measured by the product rule, at the rate sum_j n_j lambda_j (Budisic, Mohr & Mezic 2012,
// Chaos 22:047510).
#include <dynsyslab/core/KoopmanModel.hpp>

#include <complex>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace dynsyslab::core {

struct EigenfunctionMeasure {
    std::string id, name, formula;  // "input", "Input authority", "|\\nabla\\psi\\cdot B|"
    bool isSigned = false;          // its sign matters; zero is a boundary
    bool available = false;
    std::string reason;             // what is missing when it is not
};

using EigenfunctionFactors = std::vector<std::pair<std::size_t, std::size_t>>;  // (mode, power)

class EigenfunctionMeasures {
public:
    // `probe`: a state of the model's domain, where the derivative and the input matrix are tried.
    EigenfunctionMeasures(const KoopmanModel& model, const std::vector<double>& probe);
    ~EigenfunctionMeasures();
    EigenfunctionMeasures(EigenfunctionMeasures&&) noexcept;

    [[nodiscard]] const std::vector<EigenfunctionMeasure>& measures() const noexcept { return measures_; }
    [[nodiscard]] const EigenfunctionMeasure& measure(const std::string& id) const;  // throws on an unknown name
    // One value per member at a state; NaN where it is undefined (a real pair's slow rate or fold). Not for "value".
    [[nodiscard]] std::vector<double> evaluate(const std::string& id, const std::vector<EigenfunctionFactors>& members,
                                               const double* state) const;
    // The same from psi and its derivative (modes x states, row by row) at that state, already evaluated: every measure of a
    // field comes from one pass over its grid. "value" is not one of them.
    [[nodiscard]] std::vector<double> evaluate(const std::string& id, const std::vector<EigenfunctionFactors>& members,
                                               const double* state, const std::complex<double>* psi, const std::complex<double>* jacobian) const;

private:
    struct Plant;
    const KoopmanModel& model_;
    std::unique_ptr<Plant> plant_;
    std::vector<EigenfunctionMeasure> measures_;
};

}  // namespace dynsyslab::core
