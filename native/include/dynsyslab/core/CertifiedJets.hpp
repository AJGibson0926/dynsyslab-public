#pragma once
// Computer-assisted proof of the universal jets of the period-doubling cascade (UniversalJets.hpp gives the same numbers
// in double-double without proof). Every number returned is an interval that provably contains the true value.
//
// The proof, in the weighted l1 space of analytic functions of z = x^2 on |z - 0.7| <= 1.5:
//  1. The Feigenbaum fixed point g exists, is unique in a ball, and is enclosed (Newton-Kantorovich; Lanford 1982).
//  2. delta and the scaling fields lambda_j are simple eigenvalues of DR(g) with enclosed eigenvectors.
//  3. For every monomial u^p v^n of the jets (p + |n| >= 2) the operator DR(g) - delta^p lambda^n is invertible
//     (nonresonance, hypothesis of the parametrization method: Cabre, Fontich & de la Llave 2003), and each coefficient
//     of the slow-unstable manifold K(u, v) is enclosed. The rest of the series in u is bounded by a contraction
//     (the invariance K(u, v) = R K(u / delta, v / lambda) gains delta^-(P+1) on terms of order above P).
//  4. On W^u (v = 0) each event surface is crossed exactly once in its search interval, transversally (an interval
//     Newton / Krawczyk test: hypothesis H3), and the jets H_E,n of u = H_E(v) and the invariants I_E,n are enclosed.
// Outward-rounded interval arithmetic throughout (numerics/Interval.hpp); see
// docs/reports/koopman-renormalization-2026-12/KOOPMAN_UNIVERSALITY.md section 2e.
#include <dynsyslab/core/ClassMLanding.hpp>

#include <string>
#include <vector>

namespace dynsyslab::core {

struct Enclosure { double lo{}, hi{}; std::string text; };   // text: midpoint +- radius to about 30 digits

struct CertifiedEvent {
    std::string name;
    Enclosure position;                   // H_E,0
    Enclosure slope;                      // d(event function)/du at the crossing: excludes 0 (transversality)
    std::vector<Enclosure> coefficient;   // H_E,n for CertifiedJets::indices
    std::vector<Enclosure> invariant;     // I_E,n, gauge fixed on the flips
    std::vector<Enclosure> selfSecond;    // H_E,2e_j H_E,0 / H_E,e_j^2
};

// The Misiurewicz data of an event map on W^u whose critical orbit lands on a fixed point (merge: c_3 = p, the
// orientation-reversing fixed point; full chaos: c_3 = c_2): Hypothesis M of the Huberman-Rudnick lower bound
// (Misiurewicz 1981; Wang & Young 2001, Comm. Math. Phys. 218:1). Enclosures hold for every u of the event's Krawczyk box.
struct MisiurewiczCheck {
    std::string name;
    Enclosure scaleF;             // s = F(1) for F = K(u / delta), f = R F: |s| < 1 puts s x in [-1, 1]
    Enclosure innerMin;           // F(s) = min of F on [s, -s]: > 0 puts F(s x) in (0, 1], so f' = 0 only at 0
    Enclosure secondIterate;      // c_2 = f(1)
    Enclosure landing;            // the fixed point the critical orbit lands on (p for the merge, c_2 for full chaos)
    Enclosure multiplier;         // f' at the landing point: |.| > 1 proves it repelling
    double schwarzianNumerator{}; // upper bound of F' F''' - 1.5 F''^2 on [0, 1] for F = K(u / delta): < 0 gives S f < 0
    double psiPrimeMax{};         // upper bound of psi_F' on z in [0, 1]: < 0 gives F' != 0 on (0, 1]
};

struct CertifiedJets {
    Enclosure alpha, delta;
    std::vector<Enclosure> eigenvalues;            // lambda_1..lambda_modes
    double fixedPointRadius{}, fixedPointZ{};      // ||phi - phi^|| <= radius; contraction constant
    std::vector<double> eigenvectorRadius;
    double largestSolveZ{};                        // max over solved monomials of ||I - A (DPhi - rate)||: < 1 proves invertibility
    double manifoldTail{};                         // bound on the u-series beyond order P (joint norm, v-part 0)
    std::vector<std::vector<int>> indices;
    std::vector<CertifiedEvent> events;
    std::vector<MisiurewiczCheck> misiurewicz;      // merge and full chaos (stage 3)
    // The fold of the period-3 window (stage 3, certify/WindowFold.hpp): boxes U and X holding the saddle-node of f^3, the
    // enclosure of (f^3)'' on U x X (excludes 0 when windowFoldHolds), g = (f^3)' - 1 at the ends of X, e at the far end.
    std::vector<Enclosure> windowFold;
    bool windowFoldHolds{false};
    std::vector<ClassMResult> classM;              // the landing constants of the merge or full-chaos map, one per (delta1, lambda*) pair, when ClassMOptions::enabled
    std::vector<std::string> log;                  // one line per stage
};

// modes: scaling fields (1..2); order: largest |n| (1..2); termsW: coefficients in w; termsU: order P of the u-series.
// stage: 1 = fixed point and eigenpairs only, 2 = and the manifold, 3 = everything. classM (ClassMLanding.hpp), when enabled, computes the
// landing constants of the event's map at stage 3 and stops there (the other events and the invariants are then not computed).
[[nodiscard]] CertifiedJets certifiedJets(int modes = 2, int order = 2, int termsW = 24, int termsU = 30, int stage = 3,
                                          const ClassMOptions& classM = {});

}  // namespace dynsyslab::core
