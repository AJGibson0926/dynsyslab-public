#pragma once
// The quantities of the hypotheses (B), (Z), (S) of the asymptotic planarity theorem (NDIM section 6 item 3 and "Explicit form
// of (S)") for an enclosed map R^k F = (f1, x, f3), as interval enclosures over a real region: T = d(f1, f3)/d(y, z) (the
// transverse block), (Z) |T11| bounded away from zero, (S) beta = T12/T11, gamma = T21/T11, kappa = det T / T11^2, the
// propagation factors nu = inf |d_x f1| at p2 and mu_- = inf 1/|d_x f1| at p0, and the transverse size e. Evaluation is by
// interval Horner on the derivative balls of core/ndim/PolyBall.hpp over a grid of boxes; kappa is bounded by
// |T22/T11| + |beta gamma| because the determinant cancels to relative order kappa (NDIM 3, "Why a determinant field").
#include <dynsyslab/core/ndim/RkStep.hpp>

namespace dynsyslab::core::ndim {

struct DiagnosticRegion {
    double xlo{-0.8}, xhi{0.8}, ylo{-0.8}, yhi{0.8}, zb{0.05};   // real box; z in [-zb, zb]
    int boxes{12};                                                // boxes per side in x and y
    double nuLo{0.7}, nuHi{1.0};                                  // p2 lies at x in [nuLo, nuHi]
    double muLo{0.6}, muHi{1.0};                                  // p0 lies at x in [muLo, muHi]
    double shrink{0.9};                                           // derivative balls on radii shrink * r
};

struct LevelDiagnostics {
    double minAbsT11{}, maxAbsT11{};                  // (Z): enclosure of the range of |T11|; minAbsT11 = 0 when T11 may vanish
    bool t11NonZero{false};
    double supBeta{}, supGamma{}, supKappaBound{};    // (S)
    double nu{}, muMinus{};                           // inf |d_x f1(p2)|, inf 1/|d_x f1(p0)| (lower bounds)
    double eReal{};                                   // sup over the region of max(|T11|+|T12|, |T21|+|T22|)
    double ePolydisc{};                               // the same by the l1 norms of the derivative balls (all complex points)
    double derivativeBallErr{};                       // the err of the largest derivative ball (resolution of the enclosure)
};

LevelDiagnostics diagnose(const TriMap& F, const DiagnosticRegion& region);

}  // namespace dynsyslab::core::ndim
