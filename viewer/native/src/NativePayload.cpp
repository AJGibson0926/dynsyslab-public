#include "ObservablePhasePayload.hpp"
#include <dynsyslab/core/SpectrumArchive.hpp>
#include "PayloadSampling.hpp"
#include <dynsyslab/core/DataObject.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include "AnimationPayload.hpp"
#include "SystemGraphics.hpp"
#include "DomainFieldPayload.hpp"
#include "SpectrumView.hpp"
#include <dynsyslab/core/PathSimplification.hpp>
#include "dynsyslab_viewer/NativePayload.hpp"
#include "dynsyslab_viewer/KromWorkspace.hpp"
#include "KromTraining.hpp"
#include "ObservablePayload.hpp"
#include "LatticePayload.hpp"
#include "KoopmanValidationPayload.hpp"
#include "SindyDynamicsPayload.hpp"
#include "EigenvalueOptimizationPayload.hpp"
#include "KromControlCampaignPayload.hpp"
#include "FourierPayload.hpp"
#include "DisplayCoordinates.hpp"
#include "TrajectoryPresentation.hpp"
#include "AnalyticOverlay.hpp"
#include "FieldPayload.hpp"
#include "SpectralBandPayload.hpp"
#include "ComparisonGridPayload.hpp"
#include "ArchiveArraysPayload.hpp"
#include "ModeWeightPayload.hpp"
#include "LinearSystemsPayload.hpp"
#include "LinearSystemsLoopPayload.hpp"
#include "ArchiveMatrixPayload.hpp"
#include "SystemViewDefaults.hpp"

#include "dynsyslab_viewer/Json.hpp"
#include "LoopAlongTargetPayload.hpp"
#include "EstimatorPayload.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/System.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstring>
#include <initializer_list>
#include <iterator>
#include <optional>
#include <stdexcept>

namespace dsl {
namespace {

using dynsyslab::core::NpyArray;
using dynsyslab::core::NpzRecord;

std::string metadataString(const json::Value& metadata, const char* key,
                           const std::string& fallback = {}) {
    return metadata.at(key).string(fallback);
}

std::string controlAxisSuffix(const json::Value& metadata) {
    const std::string coordinates = metadataString(metadata,
        "control_coordinate_system", metadataString(metadata, "integration_form",
        metadataString(metadata, "coordinate_system")));
    return coordinates == "dimensionless" ? " (dimensionless)" : std::string{};
}

std::string archiveLabel(const json::Value& metadata, const std::filesystem::path& source) {
    return metadataString(metadata, "label", source.stem().u8string());
}

Trace line(std::string label, const std::vector<double>& x, std::vector<double> y,
           std::string role = "data", std::string color = {}, std::string style = "solid") {
    Trace result;
    result.label = std::move(label); result.x = x; result.y = std::move(y);
    result.role = std::move(role); result.color = std::move(color);
    result.lineStyle = std::move(style);
    return result;
}

// The estimator's state estimate on its own (controller) clock, in display coordinates.
struct EstimateOverlay {
    std::vector<double> time;
    NpyArray states;
    std::vector<std::size_t> indices;
};
constexpr const char* kEstimateColor = "#DE9B00";

Figure componentFigure(const std::string& label, const std::string& suffix,
                       const std::string& timeLabel,
                       const std::vector<double>& time, const NpyArray& states,
                       std::size_t component, const std::vector<std::size_t>& indices,
                       const NpyArray* target, const NpyArray* truth,
                       const EstimateOverlay* estimate = nullptr) {
    Figure figure{"time", label + " versus time", timeLabel, label + suffix, false};
    figure.traces.push_back(line(label, time, sampledColumn(states, component, indices)));
    if (target && target->shape.size() == 2 && component < target->shape[1])
        figure.traces.push_back(line("target", time, sampledColumn(*target, component, indices),
                                     "control_target", "#ef4444", "dash"));
    if (truth && truth->shape.size()==2 && component<truth->shape[1])
        figure.traces.push_back(line("true state",time,sampledColumn(*truth,component,indices),
                                     "truth","#94a3b8","dash"));
    if (estimate && component < estimate->states.shape[1])
        figure.traces.push_back(line("estimate", estimate->time,
            sampledColumn(estimate->states, component, estimate->indices), "estimate", kEstimateColor, "dash"));
    return figure;
}

Figure phaseFigure(const std::string& suffix, const std::vector<std::string>& labels,
                   const NpyArray& states, const std::vector<std::size_t>& indices,
                   const NpyArray* target, const NpyArray* truth,
                   const EstimateOverlay* estimate = nullptr) {
    Figure figure{"phase", "Phase space", labels[0] + suffix, labels[1] + suffix, true};
    figure.traces.push_back(line("solution", sampledColumn(states, 0, indices),
                                 sampledColumn(states, 1, indices)));
    if (target && target->shape.size() == 2 && target->shape[1] >= 2)
        figure.traces.push_back(line("target", sampledColumn(*target, 0, indices),
            sampledColumn(*target, 1, indices), "control_target", "#ef4444", "dash"));
    if (truth && truth->shape.size()==2 && truth->shape[1]>=2)
        figure.traces.push_back(line("true state",sampledColumn(*truth,0,indices),
            sampledColumn(*truth,1,indices),"truth","#94a3b8","dash"));
    if (estimate && estimate->states.shape[1] >= 2)
        figure.traces.push_back(line("estimate", sampledColumn(estimate->states, 0, estimate->indices),
            sampledColumn(estimate->states, 1, estimate->indices), "estimate", kEstimateColor, "dash"));
    return figure;
}

Figure threeDimensionalFigure(const std::string& suffix,
                              const std::vector<std::string>& labels,
                              const NpyArray& states,
                              const std::vector<std::size_t>& indices) {
    Figure figure{"three_d", "Three-dimensional state space", labels[0] + suffix,
                  labels[1] + suffix, true};
    figure.zLabel = labels[2] + suffix;
    Trace trace = line("solution", sampledColumn(states, 0, indices),
                       sampledColumn(states, 1, indices));
    trace.z = sampledColumn(states, 2, indices); figure.traces.push_back(std::move(trace));
    return figure;
}

Figure controlFigure(const std::string& suffix, const std::string& timeLabel,
                     const std::vector<double>& time,
                     const NpyArray& controls, const std::vector<std::size_t>& indices) {
    Figure figure{"time", "Control history", timeLabel, "control" + suffix, false};
    const std::size_t columns = controls.shape.size() == 2 ? controls.shape[1] : 1;
    for (std::size_t column = 0; column < columns; ++column) {
        std::vector<double> values;
        if (controls.shape.size() == 2) values = sampledColumn(controls, column, indices);
        else values = sampledVector(&controls, controls.elementCount(), indices);
        figure.traces.push_back(line("u_{" + std::to_string(column) + "}", time,
                                     std::move(values), "control"));
    }
    return figure;
}

Payload trajectoryPayload(const std::filesystem::path& source, const std::string& view,
                          const NpzRecord& record, const json::Value& metadata) {
    const NpyArray* archivedStates = select(record,
        {"values", "states", "controlled_states", "free_training_values"}, 2);
    if (!archivedStates || archivedStates->shape[0] == 0)
        throw std::runtime_error("archive has no state matrix");
    const auto coordinates = displayCoordinateTransform(metadata, archivedStates->shape[1]);
    const auto transformedStates = transformDisplayStates(*archivedStates, coordinates);
    const NpyArray* states = &transformedStates;
    const auto indices = trajectoryDisplayIndices(*states, 100000);
    const NpyArray* timeArray = select(record,
        {"time", "controlled_time", "control_time", "free_time"}, 1);
    const auto time = transformDisplayTime(
        sampledVector(timeArray, states->shape[0], indices), coordinates);
    const NpyArray* archivedTarget = select(record,
        {"control_target_values", "target_values"}, 2);
    const NpyArray* archivedTruth = select(record,{"true_states","truth_values"},2);
    const auto transformedTarget = archivedTarget
        ? transformDisplayStates(*archivedTarget, coordinates) : NpyArray{};
    const auto transformedTruth = archivedTruth
        ? transformDisplayStates(*archivedTruth, coordinates) : NpyArray{};
    const NpyArray* target = archivedTarget ? &transformedTarget : nullptr;
    const NpyArray* truth = archivedTruth ? &transformedTruth : nullptr;
    const NpyArray* controls = select(record,
        {"control_values", "controls", "controlled_controls", "controlled_controls_sample_aligned"});
    // Sampled controllers archive the input actually applied at every controller step
    // on their own clock; prefer it to the output-grid samples in control_values.
    const NpyArray* controlClock = select(record, {"estimator_time", "controller_time"}, 1);
    const NpyArray* applied = select(record, {"applied_input"});
    const bool controllerClock = controlClock && applied && !applied->shape.empty()
        && applied->shape[0] == controlClock->shape[0];
    std::vector<double> controlTime = time;
    std::vector<std::size_t> controlIndices = indices;
    if (controllerClock) {
        controls = applied;
        controlIndices = displayIndices(controlClock->shape[0], 200000);
        controlTime = transformDisplayTime(
            sampledVector(controlClock, controlClock->shape[0], controlIndices), coordinates);
    }
    std::optional<EstimateOverlay> estimate;
    if (const NpyArray* estimated = select(record, {"state_estimate"}, 2);
        estimated && controlClock && estimated->shape[0] == controlClock->shape[0]
        && estimated->shape[1] == states->shape[1]) {
        estimate = EstimateOverlay{};
        estimate->indices = displayIndices(estimated->shape[0], 100000);
        estimate->time = transformDisplayTime(
            sampledVector(controlClock, controlClock->shape[0], estimate->indices), coordinates);
        estimate->states = transformDisplayStates(*estimated, coordinates);
    }
    const EstimateOverlay* estimateOverlay = estimate ? &*estimate : nullptr;
    const std::string& suffix = coordinates.suffix;
    const auto& labels = coordinates.stateLabels;

    Payload payload{source.u8string(), view, archiveLabel(metadata, source), 2};
    if (!coordinates.warning.empty()) payload.warnings.push_back(coordinates.warning);
    if (view == "phase") {
        if (states->shape[1] < 2) throw std::runtime_error("phase view requires two state components");
        payload.figures.push_back(phaseFigure(suffix, labels, *states, indices, target, truth, estimateOverlay));
        appendAnalyticOverlay(payload, record, coordinates, time, indices, states->shape[0], states->shape[1]);
        decorateTrajectory(payload, metadata, coordinates, time);
        return payload;
    }
    if (view == "three_d") {
        if (states->shape[1] < 3) throw std::runtime_error("three-state view requires three components");
        payload.figures.push_back(threeDimensionalFigure(suffix, labels, *states, indices));
        if (const auto camera = systemCamera(metadataString(metadata, "system"))) {
            payload.figures.back().cameraAzimuthDegrees = camera->first;
            payload.figures.back().cameraElevationDegrees = camera->second;
        }
        appendAnalyticOverlay(payload, record, coordinates, time, indices, states->shape[0], states->shape[1]);
        decorateTrajectory(payload, metadata, coordinates, time);
        return payload;
    }
    if (view == "control" && !controls)
        payload.warnings.push_back("This archive has no saved control history.");
    if (controls) payload.figures.push_back(controlFigure(controlAxisSuffix(metadata),
        coordinates.timeLabel, controlTime, *controls, controlIndices));
    for (std::size_t component = 0; component < states->shape[1]; ++component)
        payload.figures.push_back(componentFigure(labels[component], suffix,
                                                  coordinates.timeLabel,
                                                  time, *states, component, indices, target, truth,
                                                  estimateOverlay));
    if ((view == "control" || view == "data_overview") && states->shape[1] >= 2)
        payload.figures.push_back(phaseFigure(suffix, labels, *states, indices, target, truth, estimateOverlay));
    if (view == "data_overview" && states->shape[1] >= 3) {
        payload.figures.push_back(threeDimensionalFigure(suffix, labels, *states, indices));
        if (const auto camera = systemCamera(metadataString(metadata, "system"))) {
            payload.figures.back().cameraAzimuthDegrees = camera->first;
            payload.figures.back().cameraElevationDegrees = camera->second;
        }
    }
    appendAnalyticOverlay(payload, record, coordinates, time, indices, states->shape[0], states->shape[1]);
    decorateTrajectory(payload, metadata, coordinates, time);
    return payload;
}

Payload spectrumPayload(const std::filesystem::path& source, const std::string& view,
                        const NpzRecord& record, const json::Value& metadata) {
    // A child krom stores no spectrum of its own: it is its parent's (on its modes).
    std::optional<NpzRecord> referenced;
    const auto& spectral = [&]() -> const NpzRecord& {
        if (!dynsyslab::core::isKrom(record) || record.contains("continuous_eigenvalues") || record.contains("discrete_eigenvalues"))
            return record;
        const auto model = dynsyslab::core::loadKoopmanModel(source);
        referenced.emplace();
        dynsyslab::core::writeSpectrumArrays(*referenced, model.spectrum());
        return *referenced;
    }();
    const NpyArray* values = select(spectral, {"discrete_eigenvalues"}, 1);
    const bool discrete = values != nullptr;
    if (!values) values = select(spectral, {"continuous_eigenvalues",
                                            "lambda_values", "lambdas"}, 1);
    if (!values) throw std::runtime_error("archive has no one-dimensional eigenvalue spectrum");
    std::vector<std::complex<double>> spectrum;
    if (values->type == dynsyslab::core::ArrayType::complex128) spectrum = values->complexDoubles();
    else for (const double value : values->doubles()) spectrum.emplace_back(value, 0.0);
    Trace trace; trace.label = "eigenvalues"; trace.marker = true; trace.lineStyle = "none";
    for (const auto value : spectrum) { trace.x.push_back(value.real()); trace.y.push_back(value.imag()); }
    Figure figure{"koopman_spectrum", discrete ? "Discrete-time Koopman spectrum" :
                  "Continuous-time Koopman spectrum", discrete ? "Re(mu)" : "Re(lambda)",
                  discrete ? "Im(mu)" : "Im(lambda)", true};
    figure.traces.push_back(std::move(trace));
    // Modal weights are the mode_weights view; an observable's spectral measure is spectral_measures.
    Payload payload{source.u8string(), view, archiveLabel(metadata, source), 1};
    payload.figures.push_back(std::move(figure));
    return payload;
}

Figure matrixHeatmap(const NpyArray& values,const std::string& id,
                     const std::string& title,const std::string& xLabel,
                     const std::string& yLabel) {
    if (values.shape.size()!=2)
        throw std::invalid_argument("decomposition heat map must be a matrix");
    Trace trace; trace.label=title; trace.heatmap=true; trace.z=values.doubles();
    trace.zShape={static_cast<int>(values.shape[0]),static_cast<int>(values.shape[1])};
    for (std::size_t column=0;column<values.shape[1];++column)
        trace.x.push_back(static_cast<double>(column));
    for (std::size_t row=0;row<values.shape[0];++row)
        trace.y.push_back(static_cast<double>(row));
    Figure figure{id,title,xLabel,yLabel,false};
    figure.traces.push_back(std::move(trace)); return figure;
}

Figure singularFigure(const NpyArray& singular) {
    Trace trace; trace.label="singular value"; trace.marker=true;
    const auto values=singular.doubles();
    for (std::size_t index=0;index<values.size();++index) {
        trace.x.push_back(static_cast<double>(index)); trace.y.push_back(values[index]);
    }
    Figure figure{"singular_values","Singular spectrum","mode","singular value",false};
    figure.traces.push_back(std::move(trace)); return figure;
}

Payload decompositionPayload(const std::filesystem::path& source,
    const std::string& view,const NpzRecord& record,const json::Value& metadata) {
    Payload payload{source.u8string(),view,archiveLabel(metadata,source),2};
    if (record.contains("low_rank") && record.contains("sparse")) {
        const auto& low=record.at("low_rank"); const auto& sparse=record.at("sparse");
        if (low.shape.size()!=2 || sparse.shape!=low.shape)
            throw std::runtime_error("robust PCA arrays have incompatible geometry");
        const auto indices=displayIndices(low.shape[0]);
        const auto time=sampledVector(select(record,{"time"},1),low.shape[0],indices);
        for (std::size_t component=0;component<low.shape[1];++component) {
            Figure lowFigure{"robust_pca_low","Low-rank component "+std::to_string(component),
                             "time","value",false};
            lowFigure.traces.push_back(line("low rank",time,
                sampledColumn(low,component,indices)));
            payload.figures.push_back(std::move(lowFigure));
            Figure sparseFigure{"robust_pca_sparse","Sparse component "+std::to_string(component),
                                "time","value",false};
            sparseFigure.traces.push_back(line("sparse",time,
                sampledColumn(sparse,component,indices),"sparse","#ef4444"));
            payload.figures.push_back(std::move(sparseFigure));
        }
        return payload;
    }
    if (record.contains("singular_values"))
        payload.figures.push_back(singularFigure(record.at("singular_values")));
    if (record.contains("explained_variance_ratio")) {
        Trace trace; trace.label="explained variance"; trace.marker=true;
        const auto ratios=record.at("explained_variance_ratio").doubles();
        for (std::size_t index=0;index<ratios.size();++index) {
            trace.x.push_back(static_cast<double>(index)); trace.y.push_back(ratios[index]);
        }
        Figure figure{"explained_variance","Explained variance ratio","mode","fraction",false};
        figure.traces.push_back(std::move(trace)); payload.figures.push_back(std::move(figure));
    }
    if (record.contains("components"))
        payload.figures.push_back(matrixHeatmap(record.at("components"),
            "pca_components","Principal components","feature","mode"));
    if (record.contains("scores")) {
        const auto& scores=record.at("scores");
        if (scores.shape.size()!=2) throw std::runtime_error("PCA scores must be a matrix");
        const auto indices=displayIndices(scores.shape[0]);
        const auto time=sampledVector(select(record,{"time"},1),scores.shape[0],indices);
        Figure figure{"pca_scores","Principal-component scores","time","score",false};
        for (std::size_t mode=0;mode<scores.shape[1];++mode)
            figure.traces.push_back(line("mode "+std::to_string(mode),time,
                sampledColumn(scores,mode,indices)));
        payload.figures.push_back(std::move(figure));
    } else if (record.contains("left_singular_vectors")) {
        const auto& left=record.at("left_singular_vectors");
        if (left.shape.size()==2) {
            const auto indices=displayIndices(left.shape[0]);
            const auto time=sampledVector(select(record,{"time"},1),left.shape[0],indices);
            Figure figure{"left_singular_vectors","Temporal singular vectors",
                          "time","amplitude",false};
            for (std::size_t mode=0;mode<left.shape[1];++mode)
                figure.traces.push_back(line("mode "+std::to_string(mode),time,
                    sampledColumn(left,mode,indices)));
            payload.figures.push_back(std::move(figure));
        }
    }
    const NpyArray* right=select(record,{"right_singular_vectors"},2);
    if (right && !record.contains("components"))
        payload.figures.push_back(matrixHeatmap(*right,"right_singular_vectors",
            "Spatial / delay singular vectors","feature","mode"));
    if (payload.figures.empty())
        throw std::runtime_error("archive has no native decomposition payload");
    return payload;
}



}  // namespace

Payload buildNativePayload(const std::filesystem::path& source, const std::string& view,
                           const NpzRecord& record, const json::Value& metadata, const FourierView& fourier) {
    if (view == "comparison_grid") return buildComparisonGridPayload(source, record);
    if (view == "archive_arrays") return buildArchiveArraysPayload(source, record, metadata);
    if (view == "domain_field") return buildDomainFieldPayload(source, record);
    if (view == "spectrum") return buildSpectrumPayload(source);
    if (view == "observable_phase") return buildObservablePhasePayload(source, record, metadata);
    if (view == "animation") return buildAnimationPayload(source, record);
    if (view == "system_graphics") {
        const auto* states = select(record, {"values", "states", "controlled_states"}, 2);
        const auto* time = select(record, {"time", "controlled_time", "control_time"}, 1);
        const auto system = metadata.at("system").string();
        if (!states || !hasSystemGraphics(system))
            throw std::invalid_argument("System graphics are unavailable for this archive.");
        const auto indices = displayIndices(states->shape[0], 72);
        std::vector<std::string> names;
        for (const auto& item : metadata.at("state_names").array()) names.push_back(item.string());
        if (names.size() != states->shape[1] && states->shape[1] == 12)
            names = {"radius", "radial_velocity", "translation", "translation_velocity",
                     "shape_2", "shape_2_velocity", "shape_3", "shape_3_velocity",
                     "shape_4", "shape_4_velocity", "shape_5", "shape_5_velocity"};
        const auto sampledRows = [](const NpyArray& array, std::size_t width,
                                    const std::vector<std::size_t>& retained) {
            std::vector<double> result(retained.size() * width);
            if (array.type == dynsyslab::core::ArrayType::float64
                && array.data.size() / sizeof(double) == array.elementCount()) {
                for (std::size_t row = 0; row < retained.size(); ++row)
                    std::memcpy(result.data() + row * width,
                        array.data.data() + retained[row] * width * sizeof(double),
                        width * sizeof(double));
            } else {
                const auto converted = array.doubles();
                for (std::size_t row = 0; row < retained.size(); ++row)
                    std::copy_n(converted.begin() + retained[row] * width,
                                width, result.begin() + row * width);
            }
            return result;
        };
        const auto clock = time && time->shape[0] == states->shape[0] ? sampledRows(*time, 1, indices)
            : sampledVector(nullptr, states->shape[0], indices);
        return buildSystemGraphics(source.u8string(), system, names, clock,
            sampledRows(*states, states->shape[1], indices));
    }
    if (view == "estimator") return estimatorPayload(source, view, record, metadata);
    if(view=="sindy_dynamics"||view=="sindy_dynamics_transient")
        return buildSindyDynamicsPayload(source,view,record,metadata);
    if (view == "control_map_error")
        return buildControlErrorPayload(source, view, record, metadata);
    if (view == "krom_dashboard") return buildKromWorkspace(source);
    if (view == "observable_time" || view == "observable_heatmap" || view == "observable_workspace")
        return buildObservablePayload(source, view, record, metadata);
    if (view == "lattice") return buildLatticePayload(source, view, record, metadata);
    if (view == "koopman_validation")
        return buildKoopmanValidationPayload(source,view,record,metadata);
    if (view == "eigenvalue_optimization")
        return buildEigenvalueOptimizationPayload(source,view,record,metadata);
    if(view=="krom_control_campaign")
        return buildKromControlCampaignPayload(source,view,record,metadata);
    if (isFourierView(view)) return buildFourierPayload(source, view, record, metadata, fourier);
    if (view=="observability")
        return buildObservabilityPayload(source,view,record,metadata);
    if (view=="bifurcation") return buildBifurcationPayload(source,view,record,metadata);
    if (view=="observable_spectrum_comparison") return buildObservableSpectraPayload(source,view,record,metadata);
    if (view=="hankel_spectrum" || view=="gramian_spectrum" || view=="frequency_response" || view=="pole_zero"
        || isAlongTargetView(view) || isClassicalLinearSystemsView(view))
        return buildLinearSystemsPayload(source,view,record,metadata);
    if (view == "spectral_measures") return spectralMeasuresPayload(source, view);
    if (view == "mode_weights") return modeWeightPayload(source, view, record, metadata);
    if (view == "koopman_spectrum") return spectrumPayload(source, view, record, metadata);
    if (record.contains("low_rank") || record.contains("singular_values"))
        return decompositionPayload(source,view,record,metadata);
    if (view == "field" || metadataString(metadata, "system_family") == "pde")
        return buildFieldPayload(source, view, record, metadata);
    return trajectoryPayload(source, view, record, metadata);
}

Payload buildNativePayload(const std::filesystem::path& source, const std::string& view, const FourierView& fourier) {
    const NpzRecord record = composedKrom(source, dynsyslab::core::readNpz(source));
    json::Value metadata;
    if (!record.metadataJson().empty()) metadata = json::parse(record.metadataJson());
    return buildNativePayload(source, view, record, metadata, fourier);
}

}  // namespace dsl
