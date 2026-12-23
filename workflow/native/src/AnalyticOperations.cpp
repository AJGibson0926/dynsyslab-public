// The operations of an analytic query that need no "system" entry: name, function and one line for the reader. A new operation is
// one row here. `dynsyslab-cli analytic --list` prints the table.
#include <dynsyslab/core/TeachingGallery.hpp>
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include "RenormalizationQuery.hpp"

#include <stdexcept>
#include <string>

namespace dynsyslab::workflow {
json::Value evaluateFlipCurvesQuery(const json::Value&);  // FlipCurvesQuery.cpp
json::Value evaluateEnsembleRelaxationQuery(const json::Value&);  // EnsembleRelaxationQuery.cpp
json::Value evaluateErgodicPartitionQuery(const json::Value&);  // ErgodicPartitionQuery.cpp
json::Value evaluateHalfPeriodMapQuery(const json::Value&);  // HalfPeriodQuery.cpp
json::Value evaluateStroboscopicMapQuery(const json::Value&);  // StroboscopicMapQuery.cpp
json::Value evaluateBandMergesQuery(const json::Value&);  // BandMergeQuery.cpp
json::Value evaluateOrbitCensusQuery(const json::Value&);  // OrbitCensusQuery.cpp, MergeStatisticsQuery.cpp
json::Value evaluateQCurvesQuery(const json::Value&);  // MapRenormalizationQuery.cpp
json::Value evaluateMapPCurvesQuery(const json::Value&);
json::Value evaluateMapShadowCurvesQuery(const json::Value&);
json::Value evaluatePeriodicCurvesQuery(const json::Value&);  // ForcedOrbitQuery.cpp
json::Value evaluateMapCascadeQuery(const json::Value&);  // MapCascadeQuery.cpp
json::Value evaluateCrossoverCurveQuery(const json::Value&);  // CascadeAnalysisQuery.cpp
json::Value evaluateSpectralEntryQuery(const json::Value&);  // SpectralEntryQuery.cpp
json::Value evaluateCascadeCorrectionsQuery(const json::Value&);  // CascadeAnalysisQuery.cpp
json::Value evaluateRenormalizationModesQuery(const json::Value&);  // MapRenormalizationQuery.cpp
json::Value evaluateBifurcationCurveQuery(const json::Value&);  // BifurcationCurveQuery.cpp
json::Value evaluateParameterAtlasQuery(const json::Value&);  // ParameterAtlasQuery.cpp
json::Value evaluateBubbleTwistQuery(const json::Value&);  // BubbleTwistQuery.cpp

namespace {
json::Value evaluateTeachingEntry(const json::Value& request) { return core::buildTeachingEntry(request.at("entry")); }

struct Operation {
    const char* name;
    json::Value (*run)(const json::Value&);
    const char* summary;
};
constexpr Operation kOperations[] = {
    {"attractor_census", evaluateOrbitCensusQuery, "the attractors reached from many starts"},
    {"band_merge_lyapunov", evaluateOrbitCensusQuery, "exponents at the band merges"},
    {"band_merges", evaluateBandMergesQuery, "band merges and crises as homoclinic tangencies"},
    {"basin_uncertainty", evaluateOrbitCensusQuery, "uncertainty exponent of a basin boundary"},
    {"bifurcation_curve", evaluateBifurcationCurveQuery, "fold, pitchfork and flip curves in two parameters"},
    {"bubble_twist", evaluateBubbleTwistQuery, "proof that the undamped bubble's period grows with its energy"},
    {"cascade_certificate", evaluateCascadeCertificateQuery, "proof of an infinite period-doubling cascade"},
    {"cascade_corrections", evaluateCascadeCorrectionsQuery, "corrections to the cascade ratios, with fits"},
    {"certificate_cover", evaluateCertificateCoverQuery, "a whole cover of boxes as one job"},
    {"certified_jets", evaluateCertifiedJetsQuery, "enclosed jets of the period map"},
    {"certify_flip_curves", evaluateFlipCurvesQuery, "proofs of flip curves in two parameters"},
    {"certify_flips", evaluateCertifyFlipsQuery, "proofs of the first flips of the driven pendulum"},
    {"certify_hill_flip", evaluateFlipCurvesQuery, "proof of a flip through Hill's equation"},
    {"certify_morse_smale", evaluateMorseSmaleQuery, "proof that the pendulum period map is Morse-Smale on boxes"},
    {"class_m_landing", evaluateClassMLandingQuery, "landing constants of the merge map"},
    {"class_manifold", evaluateClassManifoldQuery, "the class manifold of the operator"},
    {"complex_period_map", evaluateComplexPeriodMapQuery, "enclosure of the period map on a complex polydisc"},
    {"complex_renormalization", evaluateComplexRenormalizationQuery, "renormalized compositions on shrinking windows"},
    {"crisis_lifetimes", evaluateOrbitCensusQuery, "transient lifetimes beyond a crisis"},
    {"criticality_ladder", evaluateCriticalityLadderQuery, "fixed points of higher degree and their connections"},
    {"crossover_curve", evaluateCrossoverCurveQuery, "cascade ratios against the area shrink"},
    {"cycle_fields", evaluateCycleFieldsQuery, "cyclic index and slow eigenfunction of a forced cycle on a grid"},
    {"ensemble_relaxation", evaluateEnsembleRelaxationQuery, "relaxation of an ensemble to its attractor"},
    {"ergodic_partition", evaluateErgodicPartitionQuery, "time averages, convergence and ergodic components"},
    {"family_certificate", evaluateFamilyCertificateQuery, "the forward chart over a parameter interval"},
    {"feigenbaum_fixed_point", evaluateFeigenbaumFixedPointQuery, "the Feigenbaum fixed point"},
    {"flip_cascade", evaluateFlipCascadeQuery, "periodic orbits and period doublings of a driven system"},
    {"forced_orbit", evaluateForcedOrbitQuery, "periodic orbits of any stability by multiple shooting"},
    {"forward_chart", evaluateForwardChartQuery, "pieces of the forward chart of a level map"},
    {"global_connection", evaluateGlobalConnectionQuery, "the certified pieces of conjecture C1"},
    {"half_period_map", evaluateHalfPeriodMapQuery, "the half-period map of a symmetric drive"},
    {"horseshoe", evaluateHorseshoeQuery, "proof of a topological horseshoe"},
    {"hr_constants", evaluateHrConstantsQuery, "constants of the Huberman-Rudnick theorems"},
    {"interval_map_diagram", evaluateIntervalMapDiagramQuery, "the orbit diagram of an interval map"},
    {"interval_map_orbit", evaluateIntervalMapOrbitQuery, "an orbit of an interval map"},
    {"invariant_density", evaluateInvariantDensityQuery, "invariant density, entropy and correlations"},
    {"map_cascade", evaluateMapCascadeQuery, "period doublings of a map"},
    {"map_p_curves", evaluateMapPCurvesQuery, "periodic points of a map against its parameter"},
    {"map_shadow_curves", evaluateMapShadowCurvesQuery, "shadow curves of a map"},
    {"ndim_box", evaluateNdimBoxQuery, "the same in higher dimension"},
    {"parameter_atlas", evaluateParameterAtlasQuery, "attractors over two parameters"},
    {"period_map_lyapunov", evaluateOrbitCensusQuery, "Lyapunov exponents of the period map"},
    {"periodic_curves", evaluatePeriodicCurvesQuery, "curves of periodic points against the parameter"},
    {"periodic_orbit_census", evaluateOrbitCensusQuery, "all periodic orbits found in a region"},
    {"phase_cover", evaluatePhaseCoverQuery, "a checked prime-power tower of an orbit"},
    {"planar_box", evaluatePlanarBoxQuery, "Theorem Q4' and the centred coupling"},
    {"poincare_cascade", evaluatePoincareCascadeQuery, "flips, return times and band merges of a flow on a Poincare section"},
    {"predict_bifurcation", evaluatePredictBifurcationQuery, "the diagram predicted from its first flips"},
    {"q_curves", evaluateQCurvesQuery, "curves of the renormalized map"},
    {"quotient_spectrum", evaluateQuotientSpectrumQuery, "spectrum of the quotient operator, enclosed"},
    {"renormalization_modes", evaluateRenormalizationModesQuery, "modes of the renormalization operator of a map"},
    {"renormalization_profile", evaluateRenormalizationProfileQuery, "the renormalized profile"},
    {"renormalization_spectrum", evaluateRenormalizationSpectrumQuery, "eigenvalues of period n-tupling renormalization"},
    {"slip_rates", evaluateOrbitCensusQuery, "phase slips per period"},
    {"spectral_entry", evaluateSpectralEntryQuery, "the entry of eigenvalues along a cascade"},
    {"stable_windows", evaluateOrbitCensusQuery, "every attracting cycle in a parameter range, small basins included"},
    {"stroboscopic_map", evaluateStroboscopicMapQuery, "points of the period map from many starts"},
    {"teaching_entry", evaluateTeachingEntry, "one entry of the teaching gallery, computed"},
    {"transfer_operator", evaluateTransferOperatorQuery, "spectra of the transfer operator on a chosen space"},
    {"universal_amplitudes", evaluateUniversalAmplitudesQuery, "amplitude ratios from the operator"},
    {"universal_jets", evaluateUniversalJetsQuery, "jets of the universal map"},
    {"universal_spectrum", evaluateUniversalSpectrumQuery, "certificates for Lanford's operator"},
    {"window_order", evaluateOrbitCensusQuery, "the order of periodic windows"},
};
// These read a "system" (AnalyticQuery.cpp).
constexpr Operation kSystemOperations[] = {
    {"evaluate", nullptr, "closed-form solutions of a system at given times"},
    {"histories", nullptr, "a closed-form solution with its history"},
    {"periodic", nullptr, "one period of a closed-form orbit, with its Fourier series"},
    {"coefficient_shift", nullptr, "check of the coefficient shift along a closed-form orbit"},
    {"torus", nullptr, "a closed-form solution on its torus"},
};
}  // namespace

json::Value (*analyticOperation(const std::string& name))(const json::Value&) {
    if (name.empty()) return nullptr;
    for (const auto& operation : kOperations) if (name == operation.name) return operation.run;
    for (const auto& operation : kSystemOperations) if (name == operation.name) return nullptr;
    throw std::invalid_argument("no analytic operation \"" + name + "\"; dynsyslab-cli analytic --list names them");
}

json::Value analyticOperationsJson() {
    json::Value::Array rows;
    const auto add = [&](const Operation& operation, bool system) {
        rows.emplace_back(json::Value::Object{{"operation", operation.name}, {"summary", operation.summary}, {"needs_system", system}});
    };
    for (const auto& operation : kSystemOperations) add(operation, true);
    for (const auto& operation : kOperations) add(operation, false);
    return json::Value::Object{{"schema", "dynsyslab.analytic-operations/v1"}, {"operations", std::move(rows)}};
}
}  // namespace dynsyslab::workflow
