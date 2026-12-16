#pragma once
// Products of eigenfunctions, written out in their own dictionary. If K psi_j = exp(lambda_j t) psi_j then
// prod_j psi_j^{n_j} is an eigenfunction with rate sum_j n_j lambda_j (Budisic, Mohr & Mezic 2012, Chaos 22:047510);
// these are the members of a SpectralLattice (SpectralRegions.hpp).
#include <dynsyslab/core/FunctionExpansion.hpp>
#include <dynsyslab/core/KoopmanModel.hpp>

#include <cstddef>
#include <vector>

namespace dynsyslab::core {

// One output per row of `powers` (one exponent per output of `functions`): prod_j f_j^{n_j}. Monomial expansions only;
// the product is exact, so its degree is sum_j n_j deg f_j.
[[nodiscard]] FunctionExpansion expansionProducts(const FunctionExpansion& functions,
                                                  const std::vector<std::vector<std::size_t>>& powers);

// A K-ROM of the pairs `modes` of `model` followed by the lattice members `members` (exponents of every pair of `model`).
// Readouts keep the chosen pairs' Koopman modes and give the members none; the exact input map follows from the product
// rule, and stored approximate maps, which describe other functions, are left behind. New pairs get new mode ids.
[[nodiscard]] KoopmanModel extractWithProducts(const KoopmanModel& model, const std::vector<std::size_t>& modes,
                                               const std::vector<std::vector<std::size_t>>& members);

}  // namespace dynsyslab::core
