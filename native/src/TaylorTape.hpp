#pragma once
// Internal: a tape of elementary operations evaluated in Taylor arithmetic (TaylorPeriodMap.hpp). Each node holds the
// time-Taylor coefficients 0..order of its value; coefficient k of every node is computed from coefficients 0..k of its
// arguments, so a tape pass at order k needs only the state's coefficients 0..k (Moore 1966; Jorba & Zou 2005, sec. 2).
#include <dynsyslab/core/AnalyticExpression.hpp>

#include <cstddef>
#include <cstdint>
#include <vector>

namespace dynsyslab::core::detail {

class TaylorTape {
public:
    enum class Op : std::uint8_t { constant, state, negative, add, subtract, multiply, divide, power, exp, log, sin, cos, tanh, companion };
    // companion: the other member of a sin/cos pair already on the tape (its aux coefficients)
    struct Step {
        Op op{};
        std::uint32_t a{}, b{};
        double scalar{};
        bool constant{};   // depends on no state: only coefficient 0 is non-zero
    };
    // Throws std::invalid_argument for an operation outside the list (a sum, a special function, ...).
    TaylorTape(const std::vector<AnalyticExpression>& expressions, std::size_t dimension);

    [[nodiscard]] std::size_t size() const noexcept { return steps_.size(); }
    [[nodiscard]] const std::vector<std::uint32_t>& roots() const noexcept { return roots_; }
    [[nodiscard]] bool rootConstant(std::size_t i) const { return steps_[roots_[i]].constant; }
    [[nodiscard]] double rootValueIfConstant(std::size_t i) const { return steps_[roots_[i]].scalar; }

    // The tape bound to storage: v and aux hold `stride` coefficients per node (node j at j * stride), x the state components'
    // coefficients the same way. State and companion nodes alias x and aux; constants are written once at bind time; products
    // and quotients with a constant become scalings, sums with a constant shifts. root(i) points at root i's coefficients.
    struct Instruction {
        Op op{};
        double* out{};
        double* aux{};
        const double* a{};
        const double* b{};
        double c{};
    };
    struct Program {
        std::vector<Instruction> code;
        std::vector<const double*> roots;
    };
    void bind(Program& program, std::size_t stride, double* x, double* v, double* aux) const;
    // Coefficient k of every node (after coefficients 0..k of the state are set). Throws std::domain_error on log/power of 0.
    static void run(const Program& program, std::size_t k);

private:
    std::uint32_t push(Step step);
    std::vector<Step> steps_;
    std::vector<std::uint32_t> roots_;
};

}  // namespace dynsyslab::core::detail
