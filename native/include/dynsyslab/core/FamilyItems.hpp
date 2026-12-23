#pragma once
// The verdict of the family certificate (Hypothesis F, items 1 to 3; docs/architecture/FAMILY_CERTIFICATE.md, "The three
// items"): the certified defects of the line cover, the Jacobian bound of the transverse cover and the exact coordinates of
// P on J, combined in outward-rounded interval arithmetic (Moore, Kearfott & Cloud 2009). Item 3 uses Cauchy's estimate in
// the amplitude parameter on the disc of radius 1 - a about each real p of J (Ahlfors 1979).
#include <dynsyslab/core/FamilyCertificate.hpp>

namespace dynsyslab::core {

struct FamilyItemsInput {
    double a{0.26};          // J = [-a, a] in the amplitude parameter p (gamma = gamma_c + R p)
    double R{2e-8};
    double delta1{0};        // sup |f - g - P| on D_out for every |p| <= 1
    double deltaJ{0};        // the same on a band of p containing J (deltaJ = delta1 if no band)
    double eF{0};            // e(F) for every |p| <= 1 (transverse cover)
    double b0{1.27e-9};      // the box's Jacobian threshold at r1 = 0.0038 (Theorem Q4', Chapter Q section Q.11)
    double lambda{1};        // the weight of the Jacobian in ||s|| = max(N(w), lambda e(F))
    int pieces{52};          // J is cut into this many intervals for the exact coordinates of P
};
struct FamilyItems {
    double etaJ{}, eta1{};                            // c2sharp deltaJ, c2sharp delta1
    double etaJU{}, etaJW{};                          // c2sharpU deltaJ, c2sharpW deltaJ (= etaJ without the split)
    double uPSup{}, wPSup{}, duLow{}, duHigh{}, dwSup{};
    numerics::Interval uMinus, uPlus;                 // u_P(-a), u_P(a)
    double supU{}, supW{}, sNorm{}, margin{};         // item 1: sup |u|, sup N(w), sup ||s||, m = r1 - sup ||s||
    double item2Minus{}, item2Plus{};                 // u - h(s) at -a (lower bound) and at a (upper bound), signed
    double cauchy{};                                  // |d_p u_r| + N(d_p w_r) <= c2sharp delta1 / (1 - a)
    double lPrime{}, l{};                             // per unit gamma
    bool item1{false}, item2{false}, item3{false}, holds{false};
};
[[nodiscard]] FamilyItems familyItems(const AdaptedNorm& n, const HeadPolynomial& P, const FamilyItemsInput& in);

}  // namespace dynsyslab::core
