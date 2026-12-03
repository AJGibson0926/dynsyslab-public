#include "OperatorFitSupport.hpp"
#include "CoordinateChangeKinds.hpp"
#include "CoordinateChannels.hpp"
#include "KromDatasetSupport.hpp"
#include "ObjectPublishing.hpp"

#include <dynsyslab/core/KoopmanDatasets.hpp>
#include <dynsyslab/core/System.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace c = dynsyslab::core;
using J = json::Value;

namespace {

J metadataOf(const SourceData& source) { return source.metadataJson.empty() ? J{} : json::parse(source.metadataJson); }

// False for a record named as its own state source whose values are not its system's state: stored units, no
// native system, or another width. Its columns are data coordinates.
bool holdsItsStates(const SourceData& source) {
    if (inArchiveUnits(source)) return false;
    if (!source.record.stateSource || !isStateRecord(source)) return true;  // a derived series: its source decides
    try {
        return c::createSystem(systemConfiguration(source))->descriptor().stateDimension == source.dimension();
    } catch (const std::exception&) {
        return false;
    }
}

// A pooled record in the coordinates of the lead.
SourceData memberRecord(const std::filesystem::path& path, const SourceData& lead, const J& settings,
                        const std::filesystem::path& root, const std::string& label) {
    const bool archive = settings.at("analysis_coordinates").string() == "archive";
    auto member = loadSource(path, archive);
    const auto leadMeta = metadataOf(lead), own = metadataOf(member);
    if (!settings.at("use_previous_output").boolean(false) || !own.at("coordinate_transform_kind").string().empty()) return member;
    const auto kind = leadMeta.at("coordinate_transform_kind").string();
    if (kind.empty()) return member;
    if (kind != "identity" && kind != "observable" && kind != "channels")
        throw std::invalid_argument("pooled records of a fit on " + kind + " coordinates must be coordinate records themselves: "
                                    + path.filename().u8string() + " is not one (transform it first, with the lead's frozen transform)");
    const auto& change = leadMeta.at("data_object").at("produced_by").at("settings");
    const StageScope scope("coordinate_transform", change, {path});
    const auto transformed = runCoordinateTransform(loadCoordinateInput(path, change), change, root, label);
    registerAdditionalObject(transformed);
    return loadSource(transformed);
}

}  // namespace

std::size_t countSetting(const J& settings, const char* name, std::size_t fallback, std::size_t minimum) {
    const auto& item = settings.at(name);
    if (item.isNull()) return fallback;
    const double value = item.number(-1.0);
    if (!std::isfinite(value) || value < double(minimum) || std::floor(value) != value || value > 9007199254740991.0)
        throw std::invalid_argument(std::string(name) + " must be a whole number of at least " + std::to_string(minimum));
    return static_cast<std::size_t>(value);
}

bool inArchiveUnits(const SourceData& source) {
    const auto meta = metadataOf(source);
    return meta.at("analysis_coordinates").string() == "archive" && storedInDimensionalUnits(meta);
}

std::vector<SourceData> fitRecords(const SourceData& lead, const J& settings, const std::filesystem::path& root,
                                   const std::string& label) {
    std::vector<SourceData> out{lead};
    for (const auto& item : settings.at("additional_sources").array())
        out.push_back(memberRecord(std::filesystem::u8path(item.string()), lead, settings, root, label));
    for (auto& record : out)
        if (!holdsItsStates(record)) record.record.stateSource.reset();
    return out;
}

std::optional<c::FunctionDomain> recordDomain(const SourceData& source) {
    const std::size_t dimension = source.dimension();
    if (inArchiveUnits(source)) return std::nullopt;
    const auto meta = metadataOf(source);
    if (meta.at("coordinate_transform_kind").string().empty() && meta.at("value_space").string().empty()) {
        const auto method = meta.at("method").string();
        if (!method.empty() && method != "solve") return std::nullopt;
        try {
            if (c::createSystem(systemConfiguration(source))->descriptor().stateDimension == dimension)
                return c::FunctionDomain::physicalState(dimension);
        } catch (const std::exception&) {}  // no native system: the columns are data
        return std::nullopt;
    }
    const auto analytic = analyticCoordinateInput(source, J::Object{});
    if (analytic.source.path != source.path) {
        const auto catalog = c::createSystem(systemConfiguration(analytic.source))->observableCatalog();
        auto domain = c::FunctionDomain::ofObservable(coordinateObservable(analytic.settings, catalog));
        if (domain.dimension != dimension) return std::nullopt;
        return domain;
    }
    return coordinateRecordDomain(source);
}

std::string withTrainingReferences(const std::string& metadataJson, const std::vector<SourceData>& records) {
    auto meta = json::parse(metadataJson);
    auto references = c::koopmanDatasetReferencesFromMetadata(meta);
    for (const auto& record : records)
        c::mergeKoopmanDatasetReference(references,
            {std::filesystem::absolute(record.path).lexically_normal().generic_u8string(), "training", datasetDynamics(record), {}});
    meta.object()["dataset_references"] = c::koopmanDatasetReferencesJson(references);
    return json::dump(meta);
}

void setOneStepResiduals(c::KoopmanModel& model, const std::vector<double>& residuals, const std::string& definition) {
    if (residuals.size() != model.liftedDimension()) throw std::logic_error("one residual per eigenpair");
    for (std::size_t mode = 0; mode < residuals.size(); ++mode)
        if (std::isfinite(residuals[mode]))
            model.setResidual(mode, c::EigenpairResidual{residuals[mode], definition, c::residual_scope::empiricalTraining});
}

c::KoopmanModes channelModes(std::vector<std::complex<double>> row, const std::vector<std::complex<double>>& psi,
                             const std::vector<double>& channel, double offset) {
    const std::size_t modes = row.size(), samples = channel.size();
    if (!samples || psi.size() != samples * modes) throw std::logic_error("channel modes need the eigenfunctions at the channel's samples");
    c::KoopmanModes out{std::move(row), 1, modes};
    if (offset != 0.0) out.offset = {offset};
    double error = 0, norm = 0;
    for (std::size_t k = 0; k < samples; ++k) {
        std::complex<double> value = offset;
        for (std::size_t j = 0; j < modes; ++j) value += out.matrix[j] * psi[k * modes + j];
        const double e = std::abs(value - channel[k]);
        out.residualMaximum = std::max(out.residualMaximum, e);
        error += e * e;
        norm += channel[k] * channel[k];
    }
    out.residualRms = std::sqrt(error / double(samples));
    out.relativeResidual = std::sqrt(error) / std::max(std::sqrt(norm), 1e-30);
    return out;
}

void setColumnReadouts(c::KoopmanModel& model, const SourceData& source, const std::vector<std::complex<double>>& modes) {
    const std::size_t n = source.dimension(), r = model.liftedDimension();
    const auto names = timeSeriesColumnNames(source);
    for (std::size_t column = 0; column < n; ++column) {
        std::vector<double> channel;
        for (std::size_t k = 0; k < source.samples(); ++k) channel.push_back(source.values()[k * n + column]);
        model.setReconstruction(names.at(column), channelModes({modes.begin() + std::ptrdiff_t(column * r),
            modes.begin() + std::ptrdiff_t((column + 1) * r)}, model.samples().values, channel));
    }
}

}  // namespace dynsyslab::workflow::postprocess_detail
