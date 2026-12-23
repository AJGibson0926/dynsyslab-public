// Taylor-arithmetic tape of elementary expressions (TaylorTape.hpp). Recurrences of automatic differentiation: Moore, Interval
// Analysis (1966), ch. 11; Griewank & Walther, Evaluating Derivatives, 2nd ed. (2008), sec. 13.2 (Table 13.2); Jorba & Zou 2005,
// Exp. Math. 14:99, sec. 2. Constant subexpressions are folded when the tape is built; equal steps are numbered once (Cocke &
// Schwartz 1970), so the derivative expressions of the variational equation share the drift's sin/cos and products.
#include "TaylorTape.hpp"

#include <cmath>
#include <cstring>
#include <functional>
#include <map>
#include <stdexcept>
#include <string>
#include <tuple>

namespace dynsyslab::core::detail {
namespace {
using Op = TaylorTape::Op;

double fold(Op op, double a, double b, double scalar) {
    switch (op) {
    case Op::negative: return -a;
    case Op::add: return a + b;
    case Op::subtract: return a - b;
    case Op::multiply: return a * b;
    case Op::divide: return a / b;
    case Op::power: return std::pow(a, scalar);
    case Op::exp: return std::exp(a);
    case Op::log: return std::log(a);
    case Op::sin: return std::sin(a);
    case Op::cos: return std::cos(a);
    case Op::tanh: return std::tanh(a);
    default: return 0;
    }
}
}  // namespace

std::uint32_t TaylorTape::push(Step step) {
    // Fold constants; number equal steps once.
    const auto isConst = [&](std::uint32_t i) { return steps_[i].op == Op::constant; };
    const bool unary = step.op == Op::negative || step.op == Op::power || step.op == Op::exp || step.op == Op::log ||
                       step.op == Op::sin || step.op == Op::cos || step.op == Op::tanh;
    if (step.op != Op::constant && step.op != Op::state && isConst(step.a) && (unary || isConst(step.b))) {
        const double v = fold(step.op, steps_[step.a].scalar, unary ? 0.0 : steps_[step.b].scalar, step.scalar);
        if (!std::isfinite(v)) throw std::invalid_argument("taylor tape: a constant subexpression is not finite");
        step = Step{Op::constant, 0, 0, v, true};
    }
    // Algebraic identities with 0 and 1 (the derivative expressions are full of them), and sin/cos pairs computed once.
    const auto is = [&](std::uint32_t i, double v) { return steps_[i].op == Op::constant && steps_[i].scalar == v; };
    switch (step.op) {
    case Op::multiply:
        if (is(step.a, 0) || is(step.b, 0)) return push({Op::constant, 0, 0, 0.0, true});
        if (is(step.a, 1)) return step.b;
        if (is(step.b, 1)) return step.a;
        break;
    case Op::add:
        if (is(step.a, 0)) return step.b;
        if (is(step.b, 0)) return step.a;
        break;
    case Op::subtract:
        if (is(step.b, 0)) return step.a;
        if (is(step.a, 0)) return push({Op::negative, step.b});
        break;
    case Op::divide:
        if (is(step.b, 1)) return step.a;
        if (is(step.a, 0)) return push({Op::constant, 0, 0, 0.0, true});
        break;
    case Op::negative:
        if (steps_[step.a].op == Op::negative) return steps_[step.a].a;
        break;
    case Op::sin:
    case Op::cos: {
        const Op other = step.op == Op::sin ? Op::cos : Op::sin;
        for (std::uint32_t i = 0; i < steps_.size(); ++i)
            if (steps_[i].op == other && steps_[i].a == step.a) { step = Step{Op::companion, i, 0, 0.0, false}; break; }
        break;
    }
    default: break;
    }
    step.constant = step.op == Op::constant;
    for (std::uint32_t i = 0; i < steps_.size(); ++i) {
        const auto& s = steps_[i];
        if (s.op == step.op && s.a == step.a && s.b == step.b && std::memcmp(&s.scalar, &step.scalar, sizeof(double)) == 0)
            return i;
    }
    steps_.push_back(step);
    return std::uint32_t(steps_.size() - 1);
}

TaylorTape::TaylorTape(const std::vector<AnalyticExpression>& expressions, std::size_t dimension) {
    static const std::map<std::string, Op> ops{{"negative", Op::negative}, {"add", Op::add}, {"subtract", Op::subtract},
        {"multiply", Op::multiply}, {"divide", Op::divide}, {"power", Op::power}, {"exp", Op::exp}, {"log", Op::log},
        {"sin", Op::sin}, {"cos", Op::cos}, {"tanh", Op::tanh}};
    // Build from the expression's public JSON form (a tree, or a node table when nodes are shared).
    const auto build = [&](const std::string& operation, const json::Value& node, const std::vector<std::uint32_t>& args) {
        if (operation == "constant") return push({Op::constant, 0, 0, node.at("scalar").number(), true});
        if (operation == "state") {
            const auto i = std::size_t(node.at("state_index").number());
            if (i >= dimension) throw std::invalid_argument("taylor tape: state index out of range");
            return push({Op::state, std::uint32_t(i), 0, 0, false});
        }
        const auto found = ops.find(operation);
        if (found == ops.end()) throw std::invalid_argument("taylor tape: operation '" + operation + "' has no Taylor recurrence here");
        const auto need = found->second == Op::add || found->second == Op::subtract || found->second == Op::multiply ||
                          found->second == Op::divide ? 2u : 1u;
        if (args.size() != need) throw std::invalid_argument("taylor tape: wrong argument count for " + operation);
        if (found->second == Op::power) {
            const double p = node.at("scalar").number();
            if (p == std::floor(p) && std::abs(p) <= 32) {   // integer powers become products (exact at a zero base)
                const auto n = int(std::abs(p));
                std::uint32_t result = push({Op::constant, 0, 0, 1.0, true}), base = args[0];
                for (int m = n; m; m >>= 1) {
                    if (m & 1) result = push({Op::multiply, result, base});
                    if (m > 1) base = push({Op::multiply, base, base});
                }
                if (p < 0) result = push({Op::divide, push({Op::constant, 0, 0, 1.0, true}), result});
                return result;
            }
            return push({Op::power, args[0], 0, p});
        }
        return push({found->second, args[0], need == 2 ? args[1] : 0u});
    };
    std::function<std::uint32_t(const json::Value&)> tree = [&](const json::Value& node) {
        std::vector<std::uint32_t> args;
        if (!node.at("arguments").isNull()) for (const auto& a : node.at("arguments").array()) args.push_back(tree(a));
        return build(node.at("operation").string(), node, args);
    };
    for (const auto& e : expressions) {
        const auto j = e.toJson();
        if (j.at("encoding").string() == "analytic-state-expression/v2") {
            std::vector<std::uint32_t> placed;
            for (const auto& node : j.at("nodes").array()) {
                std::vector<std::uint32_t> args;
                if (!node.at("arguments").isNull())
                    for (const auto& a : node.at("arguments").array()) args.push_back(placed.at(std::size_t(a.number())));
                placed.push_back(build(node.at("operation").string(), node, args));
            }
            roots_.push_back(placed.at(std::size_t(j.at("root").number())));
        } else {
            roots_.push_back(tree(j));
        }
    }
}

// Instruction kinds beyond Op, used only in bound programs.
namespace {
constexpr auto kScale = static_cast<TaylorTape::Op>(100);   // out = c a
constexpr auto kShift = static_cast<TaylorTape::Op>(101);   // out = a + c (coefficient 0 only)
}  // namespace

void TaylorTape::bind(Program& program, std::size_t stride, double* x, double* v, double* aux) const {
    program.code.clear();
    program.roots.clear();
    std::vector<double*> at(steps_.size());
    for (std::size_t i = 0; i < steps_.size(); ++i) {
        const auto& s = steps_[i];
        if (s.op == Op::state) { at[i] = x + std::size_t(s.a) * stride; continue; }
        if (s.op == Op::companion) { at[i] = aux + std::size_t(s.a) * stride; continue; }
        at[i] = v + i * stride;
        if (s.op == Op::constant) {
            at[i][0] = s.scalar;
            for (std::size_t k = 1; k < stride; ++k) at[i][k] = 0.0;
            continue;
        }
        Instruction in{s.op, at[i], aux + i * stride, at[s.a], at[s.b], s.scalar};
        const bool ca = steps_[s.a].constant, cb = steps_[s.b].constant;
        const bool binary = s.op == Op::add || s.op == Op::subtract || s.op == Op::multiply || s.op == Op::divide;
        if (binary && (ca || cb)) {
            const double c = ca ? steps_[s.a].scalar : steps_[s.b].scalar;
            const double* other = ca ? at[s.b] : at[s.a];
            switch (s.op) {
            case Op::multiply: in = {kScale, at[i], nullptr, other, nullptr, c}; break;
            case Op::divide: if (cb) in = {kScale, at[i], nullptr, at[s.a], nullptr, 1.0 / c}; break;
            case Op::add: in = {kShift, at[i], nullptr, other, nullptr, c}; break;
            case Op::subtract:
                if (cb) in = {kShift, at[i], nullptr, at[s.a], nullptr, -c};
                break;
            default: break;
            }
        }
        program.code.push_back(in);
    }
    for (const auto r : roots_) program.roots.push_back(at[r]);
}

void TaylorTape::run(const Program& program, std::size_t k) {
    const double inv = k ? 1.0 / double(k) : 0.0;
    for (const auto& in : program.code) {
        double* out = in.out;
        const double* a = in.a;
        const double* b = in.b;
        switch (in.op) {
        case kScale: out[k] = in.c * a[k]; break;
        case kShift: out[k] = k == 0 ? a[0] + in.c : a[k]; break;
        case Op::negative: out[k] = -a[k]; break;
        case Op::add: out[k] = a[k] + b[k]; break;
        case Op::subtract: out[k] = a[k] - b[k]; break;
        case Op::multiply: { double acc = 0; for (std::size_t j = 0; j <= k; ++j) acc += a[j] * b[k - j]; out[k] = acc; break; }
        case Op::divide: { double acc = a[k]; for (std::size_t j = 0; j < k; ++j) acc -= out[j] * b[k - j]; out[k] = acc / b[0]; break; }
        case Op::power:   // p = a^r: k a_0 p_k = sum_{j=1}^k ((r + 1) j - k) a_j p_{k-j}
            if (k == 0) {
                if (a[0] == 0) throw std::domain_error("taylor tape: non-integer power of zero");
                out[0] = std::pow(a[0], in.c);
            } else {
                double acc = 0;
                for (std::size_t j = 1; j <= k; ++j) acc += ((in.c + 1) * double(j) - double(k)) * a[j] * out[k - j];
                out[k] = acc * inv / a[0];
            }
            break;
        case Op::exp:     // e' = e a'
            if (k == 0) out[0] = std::exp(a[0]);
            else { double acc = 0; for (std::size_t j = 1; j <= k; ++j) acc += double(j) * a[j] * out[k - j]; out[k] = acc * inv; }
            break;
        case Op::log:     // a l' = a'
            if (k == 0) {
                if (!(a[0] > 0)) throw std::domain_error("taylor tape: logarithm of a non-positive value");
                out[0] = std::log(a[0]);
            } else {
                double acc = 0;
                for (std::size_t j = 1; j < k; ++j) acc += double(j) * out[j] * a[k - j];
                out[k] = (a[k] - acc * inv) / a[0];
            }
            break;
        case Op::sin:
        case Op::cos: {   // the pair (s, c): s' = c a', c' = -s a'; the other member is kept in aux
            double* sn = in.op == Op::sin ? out : in.aux;
            double* cs = in.op == Op::sin ? in.aux : out;
            if (k == 0) { sn[0] = std::sin(a[0]); cs[0] = std::cos(a[0]); }
            else {
                double ss = 0, cc = 0;
                for (std::size_t j = 1; j <= k; ++j) { const double ja = double(j) * a[j]; ss += ja * cs[k - j]; cc += ja * sn[k - j]; }
                sn[k] = ss * inv;
                cs[k] = -cc * inv;
            }
            break;
        }
        case Op::tanh: {  // t' = (1 - t^2) a'; aux holds 1 - t^2
            double* w = in.aux;
            if (k == 0) out[0] = std::tanh(a[0]);
            else { double acc = 0; for (std::size_t j = 1; j <= k; ++j) acc += double(j) * a[j] * w[k - j]; out[k] = acc * inv; }
            double sq = 0;
            for (std::size_t j = 0; j <= k; ++j) sq += out[j] * out[k - j];
            w[k] = (k == 0 ? 1.0 : 0.0) - sq;
            break;
        }
        default: break;
        }
    }
}

}  // namespace dynsyslab::core::detail
