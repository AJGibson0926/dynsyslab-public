#pragma once
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/core/System.hpp>
namespace dynsyslab::workflow {
namespace json = dynsyslab::core::json;
json::Value analyticDescriptorJson(const dynsyslab::core::AnalyticSolutionDescriptor &descriptor);
json::Value evaluateAnalyticQuery(const json::Value &request);
// Operation "phase_cover": a checked prime-power orbit tower (PhaseCoverQuery.cpp).
json::Value evaluatePhaseCoverQuery(const json::Value &request);
// Operation "flip_cascade": periodic orbits and period-doubling bifurcations of a driven system (FlipCascadeQuery.cpp).
json::Value evaluateFlipCascadeQuery(const json::Value &request);
// Operation "certify_flips": interval proofs of the first flips of the driven pendulum (CertifyFlipsQuery.cpp).
json::Value evaluateCertifyFlipsQuery(const json::Value &request);
// Operation "cycle_fields": cyclic index and slow principal eigenfunction of a forced cycle on a grid (CycleFieldsQuery.cpp).
json::Value evaluateCycleFieldsQuery(const json::Value &request);
// Operation "forced_orbit": periodic orbits of any stability by multiple shooting, with multipliers (ForcedOrbitQuery.cpp).
json::Value evaluateForcedOrbitQuery(const json::Value &request);
// Operation "horseshoe": topological horseshoes proved by covering relations of h-sets, over parameter boxes (HorseshoeQuery.cpp).
json::Value evaluateHorseshoeQuery(const json::Value &request);
json::Value evaluateSpecialFunctionQuery(const json::Value &request);
} // namespace dynsyslab::workflow
