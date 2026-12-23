// The settings each post-processing method reads (checkMethodSettings, MethodCatalog.hpp). A new setting is
// added here with the code that reads it. A suffix gives its type: :n number, :b boolean, :s text, :l list.
#include "MethodCatalog.hpp"

#include <algorithm>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>
#include <vector>

namespace dynsyslab::workflow::methods {
namespace {

// Read for every stage by the dispatcher, the planner and the training-role rules.
constexpr const char* kCommon =
    "additional_coordinates analysis_coordinates:s expanded_for max_memory_mb:n pool:b svd_driver:s training_dynamics:s use_previous_hankel:b use_previous_output:b";

const std::pair<const char*, const char*> kSettings[] = {
    {"affine_dynamics",
     "model scale:n"},
    {"animation",
     "autoplay:b columns:n frame_seconds:n loop:b panels:l title"},
    {"bagged_pca",
     "bagged_center:b bags:n center:b rank:n seed:n"},
    {"band_projection",
     "angles band bandwidth:n harmonics:n invariant krom measures observables order:n packet_centers reference_band "
     "sample_interval:n weights"},
    {"bifurcation_points",
     "array component:n parameter parameter_label parameter_scale:n runs:l tail_fraction:n value_label value_scale:n"},
    {"bilinear_certificate",
     "allow_rank_deficient:b certificate_margin:n contraction:n control_representation equilibrium_tolerance:n "
     "fit_start:n history_transform inflation:n input_bounds krom max_iterations:n measurement_observable "
     "minimum_coverage:n one_sided_sector operators ridge:n sample_time:n solver_margin:n state_radius:n state_window "
     "target target_input tolerance:n zero_input_tolerance:n zero_residual_tolerance:n"},
    {"boundary_eigenfunctions",
     "additional_sources gradient_relative_step:n interpolation_neighbors:n mode_groups observable "
     "recurrence_tolerance:n spectrum spectrum_archive svd_tolerance:n"},
    {"clock_audit",
     "array reference reference_array window:l"},
    {"control_error_compare",
     "candidates fixed_state grid metric relative_floor:n"},
    {"control_map_audit",
     "audit_stride:n geometry:b krom maps relative_floor:n state_scale:l target time training_sources tube_radii:l weights"},
    {"control_regression",
     "additional_sources bilinear_method bounds conjugate_complete:b constant_method eigenfunction_representation "
     "grid_columns:n grid_rows:n krom map_sample_stride:n reconstruction reconstructions ridge:n selected_modes"},
    {"control_score",
     "compare_to:n drive_lowpass_hz:n estimation reference run_values selection settling_band:n tone windows"},
    {"control_target",
     "coordinate_observable history_transform krom measurement_observable state_target time"},
    {"controllability linear_analysis",
     "analysis_method blocks:n control_map coordinate_scales dynamics_weight:n gramian horizon:n measurement "
     "measurement_mismatch_weight:n measurement_observable measurement_standard_deviation:n noise_intensity:n output "
     "output_observable output_rows output_scales process_covariance:n regularization:n relative_tolerance:n role "
     "sample_time:n selected_modes time_domain trajectory"},
    {"coordinate_transform",
     "chain_inputs channels:l columns:l coordinate_rank:n decimation:n definition delays:n derivative diagnostics "
     "eigenfunction fit_sources:l hankel_oversampling:n hankel_rank:n hankel_subspace_iterations:n jet:l kind:s labels:l "
     "lag_samples:l lags:l measurement measurement_array method names:l noise noise_scale:n observable observables:l "
     "observation_units receiver reference_derivatives:l seed:n start:n steps:l stop:n store_values:b system_derivatives:b "
     "time_step:n time_units times:l transform_archive values window_duration:n"},
    {"delay_consistency",
     "lags:l reference stride:n"},
    {"delay_pairs",
     "channel:n half_width:n lags:l stride:n"},
    {"derivative_benchmark",
     "methods:l noises:l observable reference_derivative seeds:n time_window:l trace_window:l"},
    {"dmd",
     "exact:b rank:n sample_stride:n svd_tolerance:n time_window"},
    {"dmdc",
     "augmented_rank:n export_krom:b pool_sources rank:n save_eigenfunction_values:b snapshot_array state_window "
     "svd_tolerance:n time_window validation_sources"},
    {"domain_field",
     "animation divide_by domain function height:n map maximum_step:n operation oversampling:n scales:l steps:n target time_step:n tolerance:n"},
    {"dynamics_validation",
     "compare_model_archive diagnostic_stride:n evaluation_intervals kinematics model_archive peak_channel:n "
     "peak_prominence:n rollout_duration rollout_inverse rollout_map rollout_max_steps:n rollout_segment:n "
     "rollout_starts rollout_vertices:n time_weighted:b"},
    {"echo_history_koopman history_koopman",
     "coordinate_rank:n decimation:n delays:n fit_end:n fit_start:n hankel_oversampling:n hankel_rank:n "
     "hankel_subspace_iterations:n include_real_modes:b input_dimension:n maximum_continuous_imaginary:n maximum_continuous_real:n "
     "maximum_discrete_magnitude:n minimum_continuous_imaginary:n minimum_continuous_real:n "
     "minimum_discrete_magnitude:n observable observation_array observation_units pair_stride:n polynomial_degree:n "
     "relative_ridge:n seed:n time_units validation_sources"},
    {"edmd",
     "centers dictionary include_constant:b polynomial_degree:n regularization:n width:n"},
    {"edmdc",
     "augmented_rank:n dictionary export_krom:b include_constant:b normalize:b polynomial_degree:n pool_sources rank:n "
     "save_eigenfunction_values:b snapshot_array state_window svd_tolerance:n time_window validation_sources"},
    {"eigenfunction_errors",
     "domain include_expansion:b interpolation_methods spectral_weight:b"},
    {"eigenfunction_expansion",
     "coefficients dictionary domain eigenfunctions eigenvalues library reference_state series_order:n series_tolerance:n variables"},
    {"eigenvalue_optimization",
     "additional_sources initial_spectrum lower_bound:n max_iterations:n memory:n mode_groups observable "
     "preserve_conjugates:b spectrum_archive tolerance:n upper_bound:n"},
    {"empirical_observability",
     "horizon:n noise_intensity:n observable points:n relative_perturbation:n samples:n start:n state_scale stop:n "
     "substeps:n"},
    {"field_model",
     "calibrate controls kind library options rates rollout validation_sources"},
    {"figure_dataset",
     "arrays:l grid inputs"},
    {"ftle",
     "auxiliary_spacing:n directions domain initial_time:n integration_time:n lcs maximum_step:n ridge_threshold:n"},
    {"hankel_dmd hdmd",
     "additional_sources additional_time_series channel_scales delay_stride:n hankel_archive "
     "interpolation_coordinate_observable interpolation_domain interpolation_domains interpolation_method "
     "interpolation_neighbors:n matrix_size:n mode_sort observable observables rank:n rank_rule "
     "reconstruction_observables reconstruction_ridge:n representations sample_stride:n sampling_window:n "
     "save_matrix:b snapshot_stride:n svd_tolerance:n time_window window window_alignment"},
    {"hankel_matrix",
     "channel_scales delay_stride:n hankel_archive matrix_size:n observable observables sample_stride:n "
     "sampling_window:n shifted_pair:b snapshot_stride:n time_window window window_alignment"},
    {"hankel_pod hankel_svd",
     "additional_time_series center:b channel_scales coordinate_scaling delay_stride:n hankel_archive matrix_size:n "
     "observable observables rank:n sample_stride:n sampling_window:n save_matrix:b snapshot_stride:n time_window "
     "window window_alignment"},
    {"havok",
     "delays:n derivative_order:n observable rank:n"},
    {"hermitian_dmd koopman_spectral mpedmd multdmd resdmd specrkhs stochastic_resdmd tlsdmd",
     "additional_sources assume_measure_preserving:b assume_self_adjoint:b bandwidth:n channel_scales delay_stride:n "
     "dictionary eigenfunction_representation fixed_eigenvalues hankel_archive matrix_size:n method observable "
     "observables rank:n replicate_count:n residual_grid rigged_measures sample_interval:n sample_stride:n "
     "sampling_window:n save_matrix:b snapshot_stride:n source_weights successor_replicates svd_tolerance:n "
     "time_window weight_policy weights window window_alignment"},
    {"history_basis",
     "coordinate_rank:n decimation:n delays:n hankel_oversampling:n hankel_rank:n hankel_subspace_iterations:n "
     "observable observation_array observation_units seed:n time_units"},
    {"history_control_regression",
     "history_transform krom measurement_observable representation ridge:n"},
    {"history_projection",
     "decimation:n observable observation_array observation_units time_units transform"},
    {"input_map",
     "conjugate_complete:b derivative drift fit fit_start:n history_transform krom map map_name measurement_observable "
     "reconstruction representation ridge:n state_window strict_hold:b input_memory:b"},
    {"io_delay_model",
     "decimation:n fit_offset:b nu:n ny:n observable relative_ridge:n validation_sources"},
    {"klqe observability",
     "balanced_truncation control_map initial_estimate initial_lifted_values initial_state krom measurement measurement_array "
     "measurement_diagonal measurement_origin measurement_variance:n observability_blocks:n observability_horizon:n "
     "observability_maximum_entry:n observability_method observability_sample_time:n observability_tolerance:n "
     "output_reconstruction process_diagonal process_variance:n require_detectable:b sample_stride:n selected_modes "
     "state_reconstruction system_transfer_reason time_window"},
    {"koopman_validation",
     "binned_defect dataset_role history:b horizons krom retain_validation_pointer:b segments start:n stop:n "
     "validation_delta_t:n windows"},
    {"krom_extract",
     "eigenfunction_representation interpolation_domain interpolation_method krom lattice_members mode_selection reconstructions "
     "refit_reconstructions selected_modes"},
    {"krom_readout",
     "readouts"},
    {"krom_recenter",
     "equilibrium_tolerance:n target_state"},
    {"krom_refit",
     "coefficient_summary:n gauge:b gauge_reference krom orient:b prune_threshold:n refit:b"},
    {"krom_rollout",
     "initial_state krom reconstruction times"},
    {"linear_systems",
     "balancing_input control_map frequency_points:n loop_frequency_points:n lqe_measurement_weight:n "
     "lqe_process_weight:n lqr_input_weight:n lqr_state_weight:n ltr_weights measurement measurements operating_lifted "
     "operating_state readouts reduction_error_tolerance:n reduction_method reduction_order:n sample_time:n "
     "selected_modes stability_margin:n structure_tolerance:n time_domain"},
    {"loop_analysis",
     "frequency_points:n loops minimum_phase:b plant_fit root_locus:b root_locus_gains step_responses"},
    {"mode_selection",
     "eigenfunction_polynomial_degree forced_time_window imaginary_tolerance:n invariance_horizon:n krom krom_units "
     "max_samples_per_record:n max_units:n measurement pool_size:n readout_records ridge:n sample_stride:n "
     "sensor_noise:n stability_margin:n time_window write_krom:b"},
    {"observable_reconstruction",
     "eigenfunction_array intercept:b krom observable observable_array quality ridge:n"},
    {"observable_spectrum_comparison",
     "names require_identical_settings:b"},
    {"history_linearity",
     "mode:n quadratic:b quantiles:l"},
    {"orbit_geometry",
     "axes cycle:n cycle_samples:n dimensions groups peaks role"},
    {"packet_validation",
     "band channel_scales delay_stride:n hankel_archive harmonics:n krom matrix_size:n observable observables packets "
     "sample_stride:n sampling_window:n snapshot_stride:n time_window window window_alignment"},
    {"pca pod svd",
     "amplitude_queries:l center:b rank:n"},
    {"pod_galerkin",
     "energy:n rank:n reference"},
    {"prehistory",
     "duration:n maximum_step:n roundtrip_tolerance:n step:n"},
    {"principal_eigenfunctions",
     "additional_sources coordinates degree:n equilibrium:l maximum_time:n sample_stride:n series_order:n "
     "series_tolerance:n twist:b twist_degree:n"},
    {"pulse_response",
     "bands evaluate krom reference_sources"},
    {"receiver_signals",
     "contrast:b range_corrected:b receivers:l sound_speed:n stride:n terms:l window:l"},
    {"reconstruction_transfer",
     "krom rate_tolerance:n reconstruction source_krom"},
    {"reference_signal",
     "clock system target time"},
    {"rigged_measure",
     "krom measures"},
    {"ring_errors",
     "center:l role:s windows"},
    {"robust_pca",
     "lambda:n lambda_value:n max_iterations:n tolerance:n"},
    {"run_invariant",
     "degree:n pair_stride:n"},
    {"sindy",
     "additional_sources agreement_tolerance:n anchor_weight:n archive_coordinate_derivatives:b archive_storage "
     "center compute_training_values:b coordinate_expression coordinate_observable coordinate_observables derivative "
     "derivative_array dictionary directional_derivative directional_step:n domain domain_points domain_time:n "
     "eigenfunctions eigenvalues fit gamma_method include_constant:b include_input_terms:b input_dimension:n "
     "input_space krom make_default:b max_iterations:n modes normalize:b nullspace_solver polynomial_degree:n "
     "readout_transfer reconstruction reconstruction_observables reconstruction_ridge:n refinement_iterations:n "
     "refit:b rescale reuse_conjugate_fits:b sample_stride:n sparsification_policy spectrum_archive threshold:n "
     "time_window validation_tolerance:n"},
    {"sindy_dynamics",
     "derivatives diagnostic_stride:n evaluation_intervals fit_stride:n inverse_degree:n kinematics library "
     "library_centers:n library_families library_family library_harmonics:n max_iterations:n monomials normalize:b "
     "peak_channel:n peak_prominence:n polynomial_degree:n rational_widths response_source ridge:n rollout_duration "
     "rollout_inverse rollout_map rollout_max_steps:n rollout_segment:n rollout_starts rollout_vertices:n "
     "sample_weights speed_scale:n svd_tolerance:n threshold:n time_weighted:b validation_response_sources "
     "validation_sources weak_durations weak_stride:n"},
    {"ssm",
     "backbone derivative_method dimension:n dynamics_order:n equilibrium imaginary_resonance:b master_modes mode "
     "normal_form_order:n order:n resonance_tolerance:n ridge:n skip_time:n style vector_field"},
    {"state_readout",
     "equilibrium:l mode:s neighbors:n ridge:n scales training"},
    {"controller_loops",
     "controller frequency_points:n initial_state:l minimum_phase:b plant_fit root_locus:b root_locus_gains:l solver state:l step_responses system times"},
    {"controller_floquet",
     "controller initial_state:l period:n samples_per_period:n solver start:n"},
    {"tracking_prediction",
     "bound:b certificate:b certificate_domain certificate_period:n certificate_step:n controller directions:n disturbance:n history_loop_stride:n initial_radius:n initial_state:l kroms:l output:n path:b settle:n solver "
     "state_scale:l time tolerance:n tube:b"},
};

using Types = std::map<std::string, char>;

void add(Types& types, const char* text) {
    std::istringstream words(text);
    for (std::string word; words >> word;) {
        const auto colon = word.find(':');
        types[word.substr(0, colon)] = colon == std::string::npos ? '*' : word[colon + 1];
    }
}

const std::map<std::string, Types>& settingsTable() {
    static const std::map<std::string, Types> table = [] {
        std::map<std::string, Types> out;
        for (const auto& [names, settings] : kSettings) {
            std::istringstream words(names);
            for (std::string name; words >> name;) { add(out[name], kCommon); add(out[name], settings); }
        }
        return out;
    }();
    return table;
}

std::size_t distance(const std::string& a, const std::string& b) {  // Levenshtein, for the hint
    std::vector<std::size_t> row(b.size() + 1);
    for (std::size_t j = 0; j <= b.size(); ++j) row[j] = j;
    for (std::size_t i = 1; i <= a.size(); ++i) {
        std::size_t diagonal = row[0];
        row[0] = i;
        for (std::size_t j = 1; j <= b.size(); ++j) {
            const auto above = row[j];
            row[j] = std::min({row[j] + 1, row[j - 1] + 1, diagonal + (a[i - 1] != b[j - 1])});
            diagonal = above;
        }
    }
    return row[b.size()];
}

}  // namespace

std::vector<std::string> settingNames(const std::string& method) {
    std::vector<std::string> out;
    const auto found = settingsTable().find(method);
    if (found != settingsTable().end()) for (const auto& item : found->second) out.push_back(item.first);
    return out;
}

void checkSettings(const std::string& method, const core::json::Value& settings) {
    const auto found = settingsTable().find(method);
    if (found == settingsTable().end()) return;  // an extension stage
    for (const auto& [name, value] : settings.object()) {
        if (name.empty() || name[0] == '_' || name == "comment" || name == "note") continue;  // annotations
        const auto setting = found->second.find(name);
        if (setting == found->second.end()) {
            std::string hint;
            std::size_t best = 4;
            for (const auto& [known, type] : found->second)
                if (const auto d = distance(name, known); d < best) { best = d; hint = "; did you mean \"" + known + "\"?"; }
            throw std::invalid_argument(method + " has no setting \"" + name + "\"" + hint);
        }
        if (value.isNull()) continue;
        const auto& stored = value.storage();
        const char* wanted = setting->second == 'n' && !std::holds_alternative<double>(stored) ? "a number"
            : setting->second == 'b' && !std::holds_alternative<bool>(stored) ? "true or false"
            : setting->second == 'l' && !std::holds_alternative<core::json::Value::Array>(stored) ? "a list"
            : setting->second == 's' && !std::holds_alternative<std::string>(stored) ? "text" : nullptr;
        // An unresolved reference (${...}) or sweep token is checked once it is resolved.
        const auto* text = std::get_if<std::string>(&stored);
        if (wanted && !(text && text->find("{") != std::string::npos))
            throw std::invalid_argument(method + " setting \"" + name + "\" must be " + wanted);
    }
}

}  // namespace dynsyslab::workflow::methods
