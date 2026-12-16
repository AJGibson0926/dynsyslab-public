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
// Operation "predict_bifurcation": the diagram's structure predicted from the first flips (PredictBifurcationQuery.cpp).
json::Value evaluatePredictBifurcationQuery(const json::Value &request);
// Operation "certify_flips": interval proofs of the first flips of the driven pendulum (CertifyFlipsQuery.cpp).
json::Value evaluateCertifyFlipsQuery(const json::Value &request);
// Operation "cycle_fields": cyclic index and slow principal eigenfunction of a forced cycle on a grid (CycleFieldsQuery.cpp).
json::Value evaluateCycleFieldsQuery(const json::Value &request);
// Operation "forced_orbit": periodic orbits of any stability by multiple shooting, with multipliers (ForcedOrbitQuery.cpp).
json::Value evaluateForcedOrbitQuery(const json::Value &request);
// Operation "band_merges": band merges and crises as homoclinic tangencies, and merges predicted from flips (BandMergeQuery.cpp).
json::Value evaluateBandMergesQuery(const json::Value &request);
// Operation "horseshoe": topological horseshoes proved by covering relations of h-sets, over parameter boxes (HorseshoeQuery.cpp).
json::Value evaluateHorseshoeQuery(const json::Value &request);
// Operation "cascade_certificate": proof of an infinite period-doubling cascade of the driven pendulum; operation
// "universal_amplitudes": amplitude ratios of the cascade from the renormalization operator (CascadeCertificateQuery.cpp).
// Operation "renormalization_spectrum": eigenvalues of period n-tupling renormalization at a critical point of degree z.
json::Value evaluateCascadeCertificateQuery(const json::Value &request);
json::Value evaluateUniversalAmplitudesQuery(const json::Value &request);
json::Value evaluateUniversalJetsQuery(const json::Value &request);
json::Value evaluateCertifiedJetsQuery(const json::Value &request);
json::Value evaluateClassManifoldQuery(const json::Value &request);
json::Value evaluateRenormalizationSpectrumQuery(const json::Value &request);
// Operation "ergodic_partition": ergodic quotient (time averages of Fourier harmonics), convergence flags, components and a
// diffusion-map embedding of a set of orbits of a map or a sampled flow (ErgodicPartitionQuery.cpp).
json::Value evaluateErgodicPartitionQuery(const json::Value &request);
// Operations "interval_map_orbit" and "interval_map_diagram" (IntervalMapQueries.cpp) and "invariant_density"
// (InvariantDensityQuery.cpp): one-dimensional maps and their classical ergodic theory (docs/architecture/ERGODIC_THEORY.md).
json::Value evaluateIntervalMapOrbitQuery(const json::Value &request);
json::Value evaluateIntervalMapDiagramQuery(const json::Value &request);
json::Value evaluateInvariantDensityQuery(const json::Value &request);
json::Value evaluateSpecialFunctionQuery(const json::Value &request);
} // namespace dynsyslab::workflow
