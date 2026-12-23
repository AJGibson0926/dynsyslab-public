// The post-processing method catalogue (MethodCatalog.hpp).
#include "MethodCatalog.hpp"

#include "KromTools.hpp"

#include <set>

namespace dynsyslab::workflow::methods {
namespace {
const std::set<std::string>& spectralFits() {
    static const std::set<std::string> names{"koopman_spectral", "resdmd", "mpedmd", "hermitian_dmd", "tlsdmd",
                                             "multdmd", "stochastic_resdmd", "specrkhs"};
    return names;
}
const std::set<std::string>& pooledNames() {
    static const std::set<std::string> names{
        "history_koopman", "echo_history_koopman", "history_basis", "history_control_regression", "input_map", "bilinear_certificate",
        "control_target", "derivative_benchmark", "mode_selection", "krom_recenter", "krom_readout",
        "reference_signal", "control_score", "figure_dataset", "bifurcation_points", "observable_spectrum_comparison",
        "io_delay_model", "animation", "ssm", "orbit_geometry", "history_linearity", "run_invariant", "field_model", "pulse_response",
        "control_map_audit", "tracking_prediction", "controller_loops", "controller_floquet", "band_projection", "packet_validation"};
    return names;
}
const std::set<std::string>& perSourceNames() {
    static const std::set<std::string> names{
        "svd", "pca", "pod", "bagged_pca", "robust_pca", "hankel_pod", "hankel_svd", "hankel_matrix",
        "dmd", "dmdc", "edmdc", "hdmd", "hankel_dmd", "sindy", "edmd", "havok", "eigenfunction_expansion",
        "eigenfunction_errors", "domain_field", "ftle", "receiver_signals", "state_readout", "ring_errors",
        "affine_dynamics", "prehistory", "clock_audit", "delay_pairs", "delay_consistency",
        "control_regression", "krom_extract", "rigged_measure", "koopman_validation", "observable_reconstruction",
        "history_projection", "coordinate_transform", "sindy_dynamics", "dynamics_validation",
        "boundary_eigenfunctions", "principal_eigenfunctions", "eigenvalue_optimization", "observability", "klqe", "linear_analysis",
        "linear_systems", "loop_analysis", "controllability", "empirical_observability"};
    return names;
}
}  // namespace

bool spectralFit(const std::string& name) { return spectralFits().count(name) != 0; }

bool pooled(const std::string& name) { return pooledNames().count(name) != 0 || postprocess_detail::isKromToolMethod(name); }

bool supported(const std::string& name) {
    return perSourceNames().count(name) != 0 || spectralFit(name) || pooled(name);
}

std::vector<std::string> names() {
    std::set<std::string> all(perSourceNames());
    all.insert(spectralFits().begin(), spectralFits().end());
    all.insert(pooledNames().begin(), pooledNames().end());
    for (const auto& name : postprocess_detail::kromToolMethods()) all.insert(name);
    return {all.begin(), all.end()};
}

bool publishesSpectrum(const std::string& name) {
    static const std::set<std::string> methods{"dmd", "hdmd", "hankel_dmd", "edmd", "dmdc", "edmdc", "sindy",
        "eigenfunction_expansion", "boundary_eigenfunctions", "principal_eigenfunctions", "eigenvalue_optimization", "history_koopman",
        "echo_history_koopman", "krom_refit", "krom_extract", "krom_recenter", "krom_readout", "observable_reconstruction",
        "reconstruction_transfer", "input_map", "control_regression", "history_control_regression", "rigged_measure"};
    return spectralFit(name) || methods.count(name) != 0;
}

bool usesHankel(const std::string& name) {
    return spectralFit(name) || name == "hdmd" || name == "hankel_dmd" || name == "hankel_svd" || name == "hankel_pod";
}

bool readsArchiveCoordinates(const std::string& name) {
    static const std::set<std::string> names{"dmd", "hdmd", "hankel_dmd", "sindy", "control_regression", "koopman_validation",
        "boundary_eigenfunctions", "eigenvalue_optimization", "edmd", "havok", "hankel_matrix", "hankel_pod", "hankel_svd",
        "svd", "pca", "pod", "bagged_pca", "robust_pca"};
    return spectralFit(name) || names.count(name) != 0 || !supported(name);
}

bool readsAdditionalSources(const std::string& name) {
    return spectralFit(name) || name == "hdmd" || name == "hankel_dmd" || name == "sindy"
        || name == "eigenvalue_optimization" || name == "control_regression" || name == "boundary_eigenfunctions"
        || name == "principal_eigenfunctions";
}

}  // namespace dynsyslab::workflow::methods
