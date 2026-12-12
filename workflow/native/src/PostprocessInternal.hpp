#pragma once

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/Execution.hpp>
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/core/System.hpp>
#include <dynsyslab/core/SINDy.hpp>
#include <dynsyslab/core/KoopmanModel.hpp>
#include <dynsyslab/core/TimeSeriesRecord.hpp>
#include "ObjectPublishing.hpp"

#include <filesystem>
#include <optional>
#include <string>
#include <vector>

namespace dynsyslab::workflow::postprocess_detail {

namespace json = dynsyslab::core::json;

// An opened archive: where it is, its metadata, and its samples as a time-series record (series,
// inputs, channels, origin). The accessors read the record's owned buffers.
struct SourceData {
    std::filesystem::path path;
    std::string metadataJson;
    dynsyslab::core::TimeSeriesRecord record;

    [[nodiscard]] const std::vector<double>& time() const { return record.series.timeVector(); }
    [[nodiscard]] const std::vector<double>& values() const { return record.series.valueVector(); }
    [[nodiscard]] std::size_t samples() const noexcept { return record.series.sampleCount(); }
    [[nodiscard]] std::size_t dimension() const noexcept { return record.series.componentCount(); }
    // Sample x input, or interval x input when record.inputsOnIntervals; empty without inputs.
    [[nodiscard]] const std::vector<double>& inputs() const {
        static const std::vector<double> none;
        return record.inputs ? record.inputs->valueVector() : none;
    }
    [[nodiscard]] std::size_t inputDimension() const noexcept {
        return record.inputs ? record.inputs->componentCount() : 0;
    }
};

// A copy of `like` (path, metadata, inputs, origin; channels when the width is unchanged) holding
// the given samples instead.
SourceData withSeries(const SourceData& like, std::vector<double> time, std::vector<double> values,
                      std::size_t dimension);
// The input-history series for a record with `samples` samples on `time`: one row per sample, or
// per interval (times of interval starts) when `onIntervals`.
dynsyslab::core::TimeSeries inputSeries(const std::vector<double>& time, std::vector<double> inputs,
                                        std::size_t inputDimension, bool onIntervals);

std::string escaped(const std::string& value);
// A setting the stage cannot default (an observable name, ...): its text, or an error naming it.
std::string requiredText(const json::Value& settings, const std::string& key, const std::string& stage);
// The native system identifier of a recorded name (legacy aliases such as "rayleigh-plesset" -> rpe).
std::string systemIdentifier(std::string value);
std::string timestamp();
std::string safeName(std::string value);
// <directory>/<safeName(stem)>.npz, or the first numbered name not yet on disk: time stamps have one-second
// resolution. Write it with writeNpzAtomicNew (or saveKoopmanModel), which never replaces a file.
std::filesystem::path unusedArchivePath(const std::filesystem::path& directory, const std::string& stem);
std::string safeArrayKey(std::string value);
void atomicProgress(const std::filesystem::path& path, double fraction,
                    std::size_t complete, std::size_t planned,
                    const std::string& message);
// A record in the integration (dimensionless) coordinates; with `archiveCoordinates`, as stored
// (dimensional values kept, metadata "analysis_coordinates": "archive"; a step's setting
// "analysis_coordinates": "archive" asks for it).
SourceData loadSource(const std::filesystem::path& path, bool archiveCoordinates = false);
void normalizeSourceCoordinates(SourceData& source);
// The clock and inputs of a measured array in an archive stored in dimensional units, in model units as
// loadSource reads them (the measured values keep their own units).
void normalizeObservationClock(SourceData& source);
// True when the record is stored in dimensional units and loadSource rescales it.
bool storedInDimensionalUnits(const json::Value& metadata);
// Seconds per model time unit of a record stored in dimensional units, as loadSource applies it; 1 for any other.
double storedTimeScale(const SourceData& source);
// Whether a record's values are the physical state of its system: no coordinate provider and no other value
// space. Derived series (receiver pressures, delay pairs, state estimates, rollouts) are not.
bool isStateRecord(const json::Value& metadata);
bool isStateRecord(const SourceData& source);
// Puts the source's input history in `archive` on the output clock `times` (control_values at samples,
// control_interval_values held over steps). An all-zero history is not repeated. When the input is not constant
// over an output step, metadata "inputs_not_carried" says why it is absent.
void carryInputs(const SourceData& source, const std::vector<double>& times,
                 dynsyslab::core::NpzRecord& archive, json::Value& metadata);
double uniformDeltaTime(const SourceData& source);
std::string metadata(const SourceData& source, const std::string& method,
                     const std::string& label, const std::string& details);
// Publishes `model` as a krom (core/KoopmanArchive.hpp) under <root>/objects/krom, named after its
// source and `method`, stamped with the step's provenance; a model loaded from a krom is published as
// its child (only what the step added). `metadataJson` and `extraArrays` hold the method's properties.
std::filesystem::path publishKrom(const std::filesystem::path& root, const SourceData& source,
                                  const dynsyslab::core::KoopmanModel& model, const std::string& method,
                                  const std::string& metadataJson,
                                  std::map<std::string, dynsyslab::core::NpyArray> extraArrays = {},
                                  const std::vector<dynsyslab::core::ChannelDescriptor>& inputChannels = {});
// Writes `archive` as a data object of `kind` (core::object_kind) under <root>/objects/<kind>, named
// after its source and `method`, with the data_object envelope.
std::filesystem::path publishObject(const std::filesystem::path& root, const SourceData& source,
                                    const std::string& kind, const std::string& method,
                                    dynsyslab::core::NpzRecord archive);
std::string jsonNumber(double value);  // 17 significant digits; null when not finite
std::string jsonArray(const std::vector<double>& values);
std::string jsonStringArray(const std::vector<std::string>& values);
dynsyslab::core::SystemConfiguration systemConfiguration(const SourceData& source);
std::vector<double> exactVelocities(const SourceData& source, bool includeInputTerms = true);

std::filesystem::path runKoopmanSpectral(const SourceData&,const json::Value&,
    const std::filesystem::path&,const std::string&,const std::string&);
std::filesystem::path runLinearAnalysis(const std::filesystem::path& source,
    const json::Value& settings,const std::filesystem::path& root,const std::string& label);
std::filesystem::path runLinearSystems(const std::filesystem::path& source,
    const json::Value& settings,const std::filesystem::path& root,const std::string& label);
// A loop_analysis whose loops all state their plants: the settings are written as its source record.
std::filesystem::path runInlineLoopAnalysis(const json::Value& settings,
    const std::filesystem::path& root,const std::string& label);
std::filesystem::path runLoopAnalysis(const std::filesystem::path& source,
    const json::Value& settings,const std::filesystem::path& root,const std::string& label);
std::filesystem::path runEmpiricalObservability(const std::filesystem::path& source,
    const json::Value& settings,const std::filesystem::path& root,const std::string& label);
// The input a coordinate change reads: a measured window integral reads its measurement array,
// every other change the source trajectory (CoordinateTransformPostprocess.cpp).
SourceData loadCoordinateInput(const std::filesystem::path& path, const dynsyslab::core::json::Value& settings);
std::filesystem::path runCoordinateTransform(const SourceData& source,
    const json::Value& settings,const std::filesystem::path& root,const std::string& label);
std::filesystem::path runSindyDynamics(const SourceData& source,
    const json::Value& settings,const std::filesystem::path& root,const std::string& label);
std::filesystem::path runDynamicsValidation(const SourceData& source,
    const json::Value& settings,const std::filesystem::path& root,const std::string& label);
std::filesystem::path runObservableReconstruction(const std::filesystem::path& source,
    const json::Value& settings,const std::filesystem::path& root,const std::string& label);
// H-DMD of the source, pooled with settings "additional_sources" (HdmdPooled.cpp).
std::filesystem::path runHdmd(const SourceData& source, const json::Value& settings,
    const std::filesystem::path& root, const std::string& label);
std::filesystem::path runDmd(
    const SourceData& source, const json::Value& settings,
    const std::filesystem::path& root, const std::string& label);
std::filesystem::path runDmdControl(const std::filesystem::path& source,
    const json::Value& settings, const std::filesystem::path& root,
    const std::string& label, bool extended = false);
std::filesystem::path runExtensionPostprocess(
    const SourceData& source, const json::Value& settings,
    const std::filesystem::path& root, const std::string& label,
    const std::string& method, const std::string& extension);

std::filesystem::path runEigenfunctionErrors(const std::filesystem::path& sourcePath,
    const json::Value& settings, const std::filesystem::path& root, const std::string& label);
std::filesystem::path runEigenfunctionExpansion(const SourceData& source, const json::Value& settings,
                                                const std::filesystem::path& root, const std::string& label);
std::filesystem::path runSystemEigenfunctionExpansion(const json::Value& system, const json::Value& settings,
                                                      const std::filesystem::path& root, const std::string& label);
std::filesystem::path runEigenfunctionExpansion(const std::filesystem::path& sourcePath,
    const json::Value& settings, const std::filesystem::path& root, const std::string& label);
std::filesystem::path runDomainField(const std::filesystem::path& sourcePath,
    const json::Value& settings, const std::filesystem::path& root, const std::string& label);
std::filesystem::path runHankelSvd(const std::string& method, const SourceData& source,
    const json::Value& settings, const std::filesystem::path& root, const std::string& label);
std::filesystem::path runPcaPostprocess(
    const std::string& method, const SourceData& source,
    const json::Value& settings, const std::filesystem::path& root,
    const std::string& label);

std::filesystem::path runControlRegression(
    const SourceData& source, const json::Value& settings,
    const std::filesystem::path& root, const std::string& label);
std::filesystem::path runHistoryControlRegression(
    const std::vector<std::filesystem::path>& sources, const json::Value& settings,
    const std::filesystem::path& root, const std::string& label);
// B_psi for any KROM: exact / history_exact (analytic) or constant / bilinear regressed from forced records.
std::filesystem::path runInputMap(
    const std::vector<std::filesystem::path>& sources, const json::Value& settings,
    const std::filesystem::path& root, const std::string& label);
// Frozen-A certified bilinear design from a K-ROM map and held-input records. Writes a new
// derived/koopman-bilinear-certificate archive; the K-ROM is never modified.
std::filesystem::path runBilinearCertificate(
    const std::vector<std::filesystem::path>& sources, const json::Value& settings,
    const std::filesystem::path& root, const std::string& label);
// Numerical-differentiation benchmark of a measured channel under measurement noise.
std::filesystem::path runDerivativeBenchmark(
    const std::vector<std::filesystem::path>& sources, const json::Value& settings,
    const std::filesystem::path& root, const std::string& label);
// Polynomial K-ROM fitted to a K-ROM's scattered (H-DMD) eigenfunction values: same
// eigenvalues, smooth evaluation. Writes derived/koopman-polynomial-fit; fills report.
std::filesystem::path fitPolynomialEigenfunctions(const std::filesystem::path& kromPath, std::size_t degree,
    const std::filesystem::path& root, json::Value::Object& report);
// Eigenfunction subset selection for echo-only KLQE -> KLQR (docs/architecture/MODE_SELECTION.md).
std::filesystem::path runModeSelection(
    const std::vector<std::filesystem::path>& sources, const json::Value& settings,
    const std::filesystem::path& root, const std::string& label);
// Offline lifting of a state target into a KROM's coordinates (time, values archive).
std::filesystem::path runControlTarget(
    const std::vector<std::filesystem::path>& sources, const json::Value& settings,
    const std::filesystem::path& root, const std::string& label);
// Generic archive-derivation methods (KromEditing, ReferenceSignal, ControlScore, FigureDataset).
#define DYNSYSLAB_POOLED_METHOD(name) std::filesystem::path name( \
    const std::vector<std::filesystem::path>& sources, const json::Value& settings, \
    const std::filesystem::path& root, const std::string& label)
DYNSYSLAB_POOLED_METHOD(runKromRecenter);
DYNSYSLAB_POOLED_METHOD(runAnimation);
DYNSYSLAB_POOLED_METHOD(runKromReadout);
DYNSYSLAB_POOLED_METHOD(runReferenceSignal);
DYNSYSLAB_POOLED_METHOD(runControlScore);
DYNSYSLAB_POOLED_METHOD(runIoDelayModel);
DYNSYSLAB_POOLED_METHOD(runFigureDataset);
DYNSYSLAB_POOLED_METHOD(runBifurcationPoints);  // BifurcationPoints.cpp
DYNSYSLAB_POOLED_METHOD(runObservableSpectrumComparison);  // ObservableSpectrumComparison.cpp
#undef DYNSYSLAB_POOLED_METHOD
std::filesystem::path runKromExtraction(
    const std::filesystem::path& source, const json::Value& settings,
    const std::filesystem::path& root, const std::string& label);
// Rigged DMD measures on a krom with a unitary spectral fit (RiggedMeasurePostprocess.cpp).
// Orbit records against a system's known spectrum (BandProjectionPostprocess.cpp).
// A one-stage job whose fit has settings "pool": true, rewritten as one pooled fit: the first source leads
// and the rest join its settings "additional_sources" (PostprocessPooling.cpp); nullopt otherwise.
std::optional<json::Value> pooledSourcesJob(const json::Value& job);
// edmd (polynomial or RBF dictionary; Williams, Kevrekidis & Rowley 2015) and havok (Brunton et al.
// 2017) on the stage's source (DecompositionPostprocess.cpp).
std::filesystem::path runDecompositionPostprocess(const std::string& method, const SourceData& source,
                                                  const json::Value& settings, const std::filesystem::path& root,
                                                  const std::string& label);
std::filesystem::path runBandProjection(const std::vector<std::filesystem::path>& sources, const json::Value& settings,
                                        const std::filesystem::path& root, const std::string& label);
std::filesystem::path runPacketValidation(const std::vector<std::filesystem::path>& sources, const json::Value& settings,
                                          const std::filesystem::path& root, const std::string& label);
std::filesystem::path runRiggedMeasure(
    const std::filesystem::path& source, const json::Value& settings,
    const std::filesystem::path& root, const std::string& label);
std::filesystem::path runKromValidation(
    const SourceData& source, const json::Value& settings,
    const std::filesystem::path& root, const std::string& label);
// Relative generator residuals of the model's pairs at the source's states, stored in `spectrum`; samples outside a
// function's region (not finite there) are skipped. Returns what was used, for the metadata. The source may only
// name the system (no states of its dimension): then there is nothing to evaluate at.
json::Value generatorResiduals(const SourceData& source, const dynsyslab::core::ODESystem& system,
                               const dynsyslab::core::KoopmanModel& model, dynsyslab::core::Spectrum& spectrum);
// Principal eigenfunctions of an attracting equilibrium over its basin (PrincipalEigenfunctionPostprocess.cpp).
std::filesystem::path runPrincipalEigenfunctions(const SourceData& source, const json::Value& settings,
                                                 const std::filesystem::path& root, const std::string& label);
std::filesystem::path runBoundaryEigenfunctions(
    const SourceData& source, const json::Value& settings,
    const std::filesystem::path& precedingSpectrum,
    const std::filesystem::path& root, const std::string& label);
std::filesystem::path runEigenvalueOptimization(
    const SourceData& source, const json::Value& settings,
    const std::filesystem::path& precedingSpectrum,
    const std::filesystem::path& root, const std::string& label);
std::filesystem::path runSindy(
    const SourceData& source, const json::Value& settings,
    const std::filesystem::path& spectrumPath,
    const std::filesystem::path& root, const std::string& label);
std::filesystem::path runCoordinateSindy(const SourceData& source,const json::Value& settings,
    const std::filesystem::path& spectrumPath,const std::vector<std::complex<double>>& rates,
    const std::optional<dynsyslab::core::Spectrum>& given,const dynsyslab::core::KoopmanSINDyOptions& options,
    const std::filesystem::path& root,const std::string& label);

}  // namespace dynsyslab::workflow::postprocess_detail
