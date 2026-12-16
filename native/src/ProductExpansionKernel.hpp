#pragma once
// Fast evaluation of an expansion whose terms are products of one kind, prod_i P_{n_i}(q'_i), on one normalization: all
// outputs and their gradients in one pass.
//
// The sum is factored over its two axes of highest order (sum factorization; Orszag, J. Comput. Phys. 37, 1980, 70-92):
// psi = sum_g w_g(rest) sum_i P_i(x) [ sum_j c_gij P_j(y) ], with one basis recurrence per axis. The brackets and their
// y-derivatives are vector operations along i. The real and imaginary parts of all outputs and all the factors w_g of the
// remaining axes are columns of coefficients; a column that repeats another up to its sign is computed once. A conjugate
// pair, or a twist exp(h) entered as its real and imaginary parts, repeats most of them.
#include <dynsyslab/core/ExpansionDictionary.hpp>

#include <complex>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

namespace dynsyslab::core::detail {

class ProductExpansionKernel {
public:
    // Null when the dictionary is not of this form, or too sparse on its two main axes to gain from it.
    [[nodiscard]] static std::shared_ptr<const ProductExpansionKernel> build(
        const ExpansionDictionary& dictionary, const std::vector<std::complex<double>>& coefficients);
    // values: outputs; gradients: outputs x dimension, or null.
    void evaluate(const double* q, std::complex<double>* values, std::complex<double>* gradients) const;

private:
    struct Part { std::size_t column{}; double sign{}; };   // sign 0: the column vanishes
    struct Group { std::vector<std::size_t> orders; };      // of the remaining axes
    std::string kind_;
    std::size_t dimension_{}, outputs_{}, rows_{}, columns_{}, stride_{};
    std::size_t main_{}, second_{};                         // the axes of i and of j (second_ == dimension_: none)
    std::vector<std::size_t> rest_, restCount_;             // the remaining axes and their number of orders
    std::vector<double> center_, scale_;
    std::vector<std::size_t> width_, offset_;               // per j: how many i, and where they start in a column
    std::vector<double> coefficients_;                      // columns_ x stride_
    std::vector<Group> groups_;
    std::vector<Part> parts_;                               // group x output x (real, imaginary)
};

}  // namespace dynsyslab::core::detail
