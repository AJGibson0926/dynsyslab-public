#pragma once
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/core/System.hpp>
namespace dynsyslab::workflow {
namespace json = dynsyslab::core::json;
json::Value analyticDescriptorJson(const dynsyslab::core::AnalyticSolutionDescriptor &descriptor);
json::Value evaluateAnalyticQuery(const json::Value &request);
// The operations a query may name, with one line each (AnalyticOperations.cpp).
json::Value analyticOperationsJson();
// Operation "phase_cover": a checked prime-power orbit tower (PhaseCoverQuery.cpp).
json::Value evaluatePhaseCoverQuery(const json::Value &request);
// Operation "flip_cascade": periodic orbits and period-doubling bifurcations of a driven system (FlipCascadeQuery.cpp).
json::Value evaluateFlipCascadeQuery(const json::Value &request);
// Operation "poincare_cascade": flips, return-time drift and band merges of an autonomous flow on a Poincare section
// (PoincareCascadeQuery.cpp; docs/architecture/POINCARE_CASCADES.md).
json::Value evaluatePoincareCascadeQuery(const json::Value &request);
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
// Operation "certify_morse_smale": proof that the pendulum period map is Morse-Smale on parameter boxes (MorseSmaleQuery.cpp).
json::Value evaluateMorseSmaleQuery(const json::Value &request);
// Operation "cascade_certificate": proof of an infinite period-doubling cascade of the driven pendulum; operation
// "universal_amplitudes": amplitude ratios of the cascade from the renormalization operator (CascadeCertificateQuery.cpp).
// Operation "renormalization_spectrum": eigenvalues of period n-tupling renormalization at a critical point of degree z.
json::Value evaluateCascadeCertificateQuery(const json::Value &request);
json::Value evaluateUniversalAmplitudesQuery(const json::Value &request);
json::Value evaluateUniversalJetsQuery(const json::Value &request);
json::Value evaluateCertifiedJetsQuery(const json::Value &request);
// Operation "class_m_landing": the landing and bound-period constants of the merge map and the verdict on (S) (ClassMLandingQuery.cpp).
json::Value evaluateClassMLandingQuery(const json::Value &request);
json::Value evaluateClassManifoldQuery(const json::Value &request);
json::Value evaluateRenormalizationSpectrumQuery(const json::Value &request);
// Operation "complex_period_map": validated enclosure of P^N of a driven oscillator on a complex polydisc, as a complex
// Taylor model with a sup-norm error (ComplexPeriodMapQuery.cpp).
json::Value evaluateComplexPeriodMapQuery(const json::Value &request);
// Operation "complex_renormalization": P^(N 2^m) on shrinking windows by composition only (ComplexPeriodMapQuery.cpp).
json::Value evaluateComplexRenormalizationQuery(const json::Value &request);
// Operation "forward_chart": validated pieces of the forward chart of a level map and the checks of the box certificate
// (ForwardChartQuery.cpp; docs/architecture/FORWARD_CHART_CERTIFICATE.md).
json::Value evaluateForwardChartQuery(const json::Value &request);
// The family certificate of Hypothesis F: the forward chart with the amplitude as a model variable
// (FamilyCertificateQuery.cpp; docs/architecture/FAMILY_CERTIFICATE.md).
json::Value evaluateFamilyCertificateQuery(const json::Value &request);
// Operation "global_connection": the certified pieces of conjecture C1 (F_c and hypothesis X2 in the full Henon-like
// space) and the status of the rest (GlobalConnectionQuery.cpp; docs/architecture/GLOBAL_CONNECTION.md).
json::Value evaluateGlobalConnectionQuery(const json::Value &request);
// Operation "certificate_cover": the cover of a forward-chart or family certificate as one job, with rule-based refinement
// and the verdict (CertificateCoverQuery.cpp; docs/architecture/CERTIFICATE_COVER.md).
json::Value evaluateCertificateCoverQuery(const json::Value &request);
// Operation "hr_constants": C_0(m), the trapping interval and M_K of the Huberman-Rudnick theorems (CertificateDesignQuery.cpp;
// docs/architecture/HR_CONSTANTS.md).
json::Value evaluateHrConstantsQuery(const json::Value &request);
// Operation "planar_box": Theorem Q4' of Chapter Q, the centred coupling C_N^# and the r1 scan (PlanarBoxQuery.cpp;
// docs/architecture/PLANAR_BOX.md).
json::Value evaluatePlanarBoxQuery(const json::Value &request);
// Operation "ndim_box": Theorem Q4'_n in dimension n = 2 + m with K_n from the native Q2 scalars (PlanarBoxQuery.cpp).
json::Value evaluateNdimBoxQuery(const json::Value &request);
// Operation "universal_spectrum": the universal certificates UC1-UC3 for Lanford's operator (UniversalSpectrumQuery.cpp;
// docs/architecture/UNIVERSAL_SPECTRUM.md).
json::Value evaluateUniversalSpectrumQuery(const json::Value &request);
// Operation "criticality_ladder": the fixed points g_z (z = 2, 4, 6), their connections and the quartic crossover
// cascades (CriticalityLadderQuery.cpp; docs/architecture/CRITICALITY_LADDER.md).
json::Value evaluateCriticalityLadderQuery(const json::Value &request);
json::Value evaluateQuotientSpectrumQuery(const json::Value &request);
// Operation "ergodic_partition": ergodic quotient (time averages of Fourier harmonics), convergence flags, components and a
// diffusion-map embedding of a set of orbits of a map or a sampled flow (ErgodicPartitionQuery.cpp).
json::Value evaluateErgodicPartitionQuery(const json::Value &request);
// Operations "interval_map_orbit" and "interval_map_diagram" (IntervalMapQueries.cpp) and "invariant_density"
// (InvariantDensityQuery.cpp): one-dimensional maps and their classical ergodic theory (docs/architecture/ERGODIC_THEORY.md).
json::Value evaluateIntervalMapOrbitQuery(const json::Value &request);
json::Value evaluateIntervalMapDiagramQuery(const json::Value &request);
json::Value evaluateInvariantDensityQuery(const json::Value &request);
// Operation "transfer_operator" (TransferOperatorQuery.cpp): the transfer operator of a map on chosen function spaces, its
// spectrum, Ruelle-Pollicott resonances and essential radii (docs/architecture/TRANSFER_OPERATORS.md).
json::Value evaluateTransferOperatorQuery(const json::Value &request);
json::Value evaluateSpecialFunctionQuery(const json::Value &request);
} // namespace dynsyslab::workflow
