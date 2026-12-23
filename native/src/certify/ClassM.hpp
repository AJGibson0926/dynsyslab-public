#pragma once
// Internal stages of the class-M landing computation (core/ClassMLanding.hpp has the statement and the definitions).
#include <dynsyslab/core/ClassMLanding.hpp>

#include "UnimodalMap.hpp"

namespace dynsyslab::core::certify {

// Stage 1 (ClassMLanding.cpp): a_1 by the Lyapunov weight. Fills a1, a1At, cells, sweeps, weightsConverged, imageInDomain, budgetExhausted.
void classMLandingConstant(const MapEval& f, const ClassMOptions& o, ClassMResult& r);

// Stage 2 (ClassMBoundPeriod.cpp): c_1, B and the exponent of Lemma 3 at the critical-orbit landing point. Fills boundPeriodHolds and the
// constants; boundPeriodNote names the first condition that fails.
void classMBoundPeriod(const MapEval& f, const ClassMOptions& o, ClassMResult& r);

// Stage 3 (here): both stages, then the verdict on (S).
ClassMResult classMLanding(const MapEval& f, const ClassMOptions& o);

// The landing computation for the map whose series ball is phi (psi = 1 + z phi(z - c)); also the optional fields of HR-O2-O3 section 1.4.
ClassMResult classMForMap(const Algebra& A, const Ball& phi, double c, const ClassMOptions& o);

inline double lowerAbs(const Interval& x) { const double lo = x.lower(), hi = x.upper(); return lo > 0 ? lo : hi < 0 ? -hi : 0; }
inline double upperAbs(const Interval& x) { return std::max(std::abs(x.lower()), std::abs(x.upper())); }

}  // namespace dynsyslab::core::certify
