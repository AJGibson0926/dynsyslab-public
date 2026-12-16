#pragma once
// Reduced coordinates of the ergodic quotient by a diffusion map (docs/architecture/ERGODIC_PARTITION.md).
//
// Following Budisic & Mezic (Physica D 241:1255, 2012, sec. 3), after Coifman & Lafon (Appl. Comput. Harmon. Anal.
// 21:5, 2006): from the pairwise quotient distances d_ij (ErgodicPartition.hpp),
//     A_ij = exp(-d_ij^2 / (4 h)),  p_i = sum_j A_ij,  B_ij = A_ij / (p_i p_j)      (density normalisation)
//     S = D^{-1/2} B D^{-1/2},  D = diag(sum_j B_ij)                                  (symmetric Markov conjugate)
// The eigenvectors v_k of S give the right eigenvectors chi_k = v_k / v_0 of the Markov matrix D^{-1} B; the diffusion
// coordinates are lambda_k chi_k, k = 1, 2, ... (chi_0 = 1, lambda_0 = 1).
//
// Bandwidth: when not given, the smallest h for which every point has at least `neighbours` other points with
// A_ij >= exp(-1), i.e. h = max_i d_(i, neighbours)^2 / 4 (a version of the neighbourhood rule of Budisic & Mezic 2012).
#include <cstddef>
#include <vector>

namespace dynsyslab::core {

struct DiffusionMapSettings {
    double bandwidth{0};          // h; 0: automatic
    std::size_t neighbours{8};    // for the automatic bandwidth
    std::size_t coordinates{4};   // non-trivial coordinates returned
};

struct DiffusionMap {
    double bandwidth{};
    std::vector<double> eigenvalues;                 // lambda_1, lambda_2, ...
    std::vector<std::vector<double>> coordinates;    // [point][k] = lambda_k chi_k(point)
};

// `distances` is the symmetric n x n matrix, row-major. Throws for n < 2 or a non-finite distance.
[[nodiscard]] DiffusionMap diffusionMap(const std::vector<double>& distances, std::size_t n,
                                        const DiffusionMapSettings& settings);

}  // namespace dynsyslab::core
