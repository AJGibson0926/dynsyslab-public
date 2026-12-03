// Koopman-with-SINDy on coordinate records (history or other measured coordinates): the generator fit of
// Kaiser, Kutz & Brunton, Mach. Learn.: Sci. Technol. 2:035023 (2021), in q with measured or numerical rates.
#include "PostprocessInternal.hpp"
#include "CoordinateChangeKinds.hpp"
#include "DictionaryTerms.hpp"
#include "KromDatasetSupport.hpp"
#include "ObservationSource.hpp"
#include "SindyCalibration.hpp"
#include "TimeSeriesSource.hpp"

#include <dynsyslab/core/EigenfunctionFit.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace c = dynsyslab::core;
namespace {

// The record's stored rates ("derivative_array"), its rows matched by time after a row selection.
std::vector<double> storedRates(const SourceData& source, const json::Value& settings) {
    const auto a = c::readNpz(source.path);
    const auto& d = a.at(settings.at("derivative_array").string("coordinate_derivatives"));
    if (d.shape.size() != 2 || d.shape[1] != source.dimension())
        throw std::invalid_argument("Measured coordinate derivatives must have one column per coordinate");
    if (d.shape[0] == source.samples()) return d.doubles();
    const auto all = d.doubles(), fullTime = a.at("time").doubles();
    if (fullTime.size() != d.shape[0]) throw std::invalid_argument("Measured coordinate derivatives must align with the archive's time");
    std::vector<double> out;
    std::size_t j = 0;
    for (std::size_t i = 0; i < source.samples(); ++i) {
        const double t = source.time()[i], size = std::max(1.0, std::abs(t));
        while (j < fullTime.size() && fullTime[j] < t - 1e-12 * size) ++j;
        if (j == fullTime.size() || std::abs(fullTime[j] - t) > 1e-9 * size)
            throw std::invalid_argument("Measured coordinate derivatives do not cover the selected rows");
        out.insert(out.end(), all.begin() + std::ptrdiff_t(j * source.dimension()), all.begin() + std::ptrdiff_t((j + 1) * source.dimension()));
    }
    return out;
}

void refuse(const json::Value& settings, std::initializer_list<const char*> keys) {
    for (const char* key : keys) {
        const auto& value = settings.at(key);
        const auto* flag = std::get_if<bool>(&value.storage());
        const auto* list = std::get_if<json::Value::Array>(&value.storage());
        if (value.isNull() || (flag && !*flag) || (list && list->empty())) continue;
        throw std::invalid_argument(std::string("SINDy ") + key + " needs state coordinates, not a coordinate record");
    }
}

}  // namespace

std::filesystem::path runCoordinateSindy(const SourceData& source, const json::Value& settings,
    const std::filesystem::path& spectrumPath, const std::vector<std::complex<double>>& rates,
    const std::optional<c::Spectrum>& given, const c::KoopmanSINDyOptions& requested,
    const std::filesystem::path& root, const std::string& label) {
    refuse(settings, {"domain", "domain_points", "readout_transfer", "refit", "reconstruction_observables",
                      "archive_coordinate_derivatives"});
    if (settings.at("fit").string("nullspace") != "nullspace")
        throw std::invalid_argument("SINDy on a coordinate record fits the null space of the generator equation");
    // q is data: no state map; a history provider is the measurement map (CoordinateChangeKinds.hpp).
    const auto q = coordinateRecordDomain(source);
    const bool history = json::parse(source.metadataJson).at("coordinate_provider").string() == "causal-history";
    const auto method = settings.at("gamma_method").string("finite_difference");
    if (method != "measured" && method != "finite_difference")
        throw std::invalid_argument("Measured/history SINDy uses measured derivatives or finite differences, never a physical RHS");
    if (method == "measured" && !settings.at("derivative").isNull())
        throw std::invalid_argument("SINDy derivative goes with gamma_method finite_difference");

    // The record and, with additional_sources, the records pooled with it; no difference crosses a boundary.
    std::vector<SourceData> records{source};
    for (const auto& path : settings.at("additional_sources").array()) {
        records.push_back(sindyRows(loadSource(std::filesystem::u8path(path.string())), settings));
        const auto other = coordinateRecordDomain(records.back());
        if (other.dimension != q.dimension || other.providerIdentity != q.providerIdentity)
            throw std::invalid_argument("pooled coordinate records must share one coordinate transform: " + path.string());
    }
    std::vector<double> values, time, derivatives;
    std::vector<std::size_t> segments;
    for (const auto& record : records) {
        if (datasetDynamics(record) != "unforced")
            throw std::invalid_argument("Autonomous coordinate SINDy requires confirmed unforced training data");
        values.insert(values.end(), record.values().begin(), record.values().end());
        time.insert(time.end(), record.time().begin(), record.time().end());
        segments.push_back(record.samples());
        if (method == "measured") {
            const auto rows = storedRates(record, settings);
            derivatives.insert(derivatives.end(), rows.begin(), rows.end());
        }
    }
    if (method == "finite_difference" && !settings.at("derivative").isNull())
        derivatives = trajectoryRates(values, time, q.dimension, segments, settings.at("derivative"));
    auto options = requested;
    if (records.size() > 1) options.segments = segments;
    options.dictionary = jobDictionary(settings.at("dictionary"), q.dimension, q.names);
    auto fit = c::fitSindyEigenfunctions(values, time.size(), time, rates, q, derivatives, options);
    // Unit RMS over the training rows, real positive at the first (an eigenfunction's scale is free).
    const auto p = fittedValues(fit, values, time.size());
    const auto calibration = calibrate(fit, {}, nullptr, 0, p, time.size(), 0.0, true);

    const auto physical = observationSystem(source);
    const double inputs = settings.at("input_dimension").number(double(source.inputDimension()));
    if (!std::isfinite(inputs) || inputs < 0 || inputs != std::floor(inputs)
        || inputs > double(std::numeric_limits<std::size_t>::max() / 2))
        throw std::invalid_argument("Coordinate SINDy input_dimension must be a nonnegative integer");
    if (given) {  // the given spectrum's domain, interval and branches
        auto spectrum = *given;
        spectrum.adoptEvidence(fit.spectrum);
        fit.spectrum = std::move(spectrum);
    }
    const double interval = fit.spectrum.sampleInterval();
    auto model = physical ? c::KoopmanModel(fit, *physical) : c::KoopmanModel(fit, static_cast<std::size_t>(inputs));
    if (physical && !settings.at("input_dimension").isNull() && inputs != double(model.inputDimension()))
        throw std::invalid_argument("Declared input dimension conflicts with the physical system");
    c::DataOrigin origin{"sindy", settings, {}};
    for (const auto& record : records) {
        model.addDatasetReference({std::filesystem::absolute(record.path).generic_u8string(), "training", "unforced", {}});
        origin.inputs.push_back(dataReference(record.path, "time_series"));
    }
    if (!spectrumPath.empty()) origin.inputs.push_back(dataReference(spectrumPath, "spectrum"));
    model.setOrigin(std::move(origin));
    if (settings.at("compute_training_values").boolean(false)) {
        c::EigenfunctionSamples samples;
        samples.modes = rates.size();
        samples.values = fittedValues(fit, values, time.size());
        samples.time = time;
        for (const auto& record : records)
            for (std::size_t k = 0; k < record.samples(); ++k) samples.sampleIndices.push_back(k);
        model.setSamples(std::move(samples));
    }
    auto meta = json::parse(metadata(source, "koopman-with-sindy", label, ""));
    meta.object()["source_spectrum_archive"] = spectrumPath.generic_u8string();
    meta.object()["gamma_method"] = method;
    if (!settings.at("derivative").isNull()) meta.object()["coordinate_derivative"] = settings.at("derivative");
    meta.object()["coordinate_provider"] = history ? "causal-history" : "measured";
    meta.object()["delta_t"] = interval > 0 ? json::Value(interval) : json::Value(nullptr);
    json::Value::Array lengths, paths;
    for (const auto length : segments) lengths.emplace_back(double(length));
    for (const auto& record : records) paths.emplace_back(std::filesystem::absolute(record.path).generic_u8string());
    meta.object()["sindy_training"] = json::Value::Object{{"input", records.size() > 1 ? "trajectories" : "trajectory"},
        {"samples", double(time.size())}, {"trajectory_samples", lengths}, {"sources", paths},
        {"trajectory_boundaries_preserved", true}};
    meta.object()["object_properties"] = json::Value::Object{{"per_eigenfunction",
        json::Value::Array{"training_residual_maximum", "calibration_scale"}}};
    std::map<std::string, c::NpyArray> extra;
    extra["training_residual_maximum"] = c::NpyArray::fromDoubles({rates.size()}, fit.diagnostics.residualMaximum);
    extra["calibration_scale"] = c::NpyArray::fromComplex({rates.size()}, calibration.scale);
    extra["training_time"] = c::NpyArray::fromDoubles({time.size()}, time);
    extra["training_coordinates"] = c::NpyArray::fromDoubles({time.size(), q.dimension}, values);
    return publishKrom(root, source, model, "koopman-with-sindy", json::dump(meta), std::move(extra));
}

}  // namespace dynsyslab::workflow::postprocess_detail
