// Postprocess method principal_eigenfunctions: the smooth principal eigenfunctions of an attracting equilibrium
// over the part of its basin the records cover (core/PrincipalEigenfunctions.hpp). For any system that gives its
// equations as expressions; the eigenvalues and the functions follow from them, the records say where.
//
//   {"name": "principal_eigenfunctions", "settings": {
//      "additional_sources": [...],        more free records of the same system
//      "equilibrium": [1, 0],              default: the library's (nearest the record's end), else found from there
//      "coordinates": ["x - 1", "v"],      of the state; default: the library's for that basin, else linear ones
//      "degree": 12, "twist": true, "twist_degree": 6, "series_order": 16, "series_tolerance": 1e-11,
//      "maximum_time": 400, "sample_stride": 1}}
//
// The krom's pairs carry their relative generator residual at the leading record; its metadata the error of the
// expansion on samples kept out of the fit.
#include "ExpansionArchive.hpp"
#include "KromDatasetSupport.hpp"
#include "OperatorFitSupport.hpp"
#include "PostprocessInternal.hpp"
#include "SpectrumSource.hpp"
#include "TimeSeriesSource.hpp"

#include <dynsyslab/core/KnownEigenfunctions.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/PrincipalEigenfunctions.hpp>
#include <dynsyslab/core/System.hpp>

#include <cmath>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace c = dynsyslab::core;
using J = json::Value;

namespace {

J numbers(const std::vector<double>& values) {
    J::Array out;
    for (double v : values) out.emplace_back(v);
    return J(std::move(out));
}

bool sameSystem(const c::SystemConfiguration& a, const c::SystemConfiguration& b) {
    return a.identifier == b.identifier && a.parameters == b.parameters;
}

}  // namespace

std::filesystem::path runPrincipalEigenfunctions(const SourceData& primary, const J& settings, const std::filesystem::path& root,
                                                 const std::string& label) {
    const auto configuration = systemConfiguration(primary);
    if (configuration.driver.amplitude != 0)
        throw std::invalid_argument("principal_eigenfunctions needs a system without a driver");
    const auto system = c::createSystem(configuration);
    const std::size_t n = system->descriptor().stateDimension;
    std::vector<SourceData> sources{primary};
    for (const auto& item : settings.at("additional_sources").array()) sources.push_back(loadSource(std::filesystem::u8path(item.string())));
    std::vector<c::FreeRecord> records;
    for (const auto& source : sources) {
        requireIntegrationStates(source, "principal_eigenfunctions");
        if (source.dimension() != n || !sameSystem(configuration, systemConfiguration(source)))
            throw std::invalid_argument("principal_eigenfunctions: the records must be states of one system with the same parameters");
        records.push_back({source.time(), source.values()});
    }
    const std::vector<double> last(records.front().states.end() - std::ptrdiff_t(n), records.front().states.end());

    // The equilibrium and the coordinates: given, else the system library's, else found from the record's end.
    std::vector<double> point;
    std::vector<c::AnalyticExpression> coordinates;
    if (!settings.at("equilibrium").isNull())
        for (const auto& v : settings.at("equilibrium").array()) point.push_back(v.number());
    const auto& guess = point.empty() ? last : point;
    if (guess.size() != n) throw std::invalid_argument("principal_eigenfunctions: equilibrium needs one value per state component");
    const auto equilibrium = c::equilibriumNear(system->driftExpressions(), guess);
    std::string coordinateSource = "linear";
    for (const auto& known : c::libraryEquilibria(*system)) {
        double distance = 0, size = 1;
        for (std::size_t i = 0; i < n; ++i) {
            distance = std::max(distance, std::abs(known.point[i] - equilibrium[i]));
            size = std::max(size, std::abs(equilibrium[i]));
        }
        if (distance < 1e-6 * size && !known.coordinates.empty()) { coordinates = known.coordinates; coordinateSource = "system-library"; }
    }
    if (const auto& given = settings.at("coordinates"); !given.isNull()) {
        coordinates.clear();
        coordinateSource = "linear";
        if (!(std::holds_alternative<std::string>(given.storage()) && given.string() == "linear")) {
            for (const auto& text : given.array())
                coordinates.push_back(c::AnalyticExpression::parse(text.string(), system->descriptor().stateNames, configuration.parameters));
            coordinateSource = "settings";
        }
    }
    c::PrincipalFitOptions options;
    options.seriesOrder = countSetting(settings, "series_order", options.seriesOrder, 2);
    options.seriesTolerance = settings.at("series_tolerance").number(options.seriesTolerance);
    options.maximumTime = settings.at("maximum_time").number(0);
    options.degree = countSetting(settings, "degree", options.degree, 1);
    options.twist = settings.at("twist").boolean(true);
    options.twistDegree = countSetting(settings, "twist_degree", options.twistDegree, 1);
    options.sampleStride = countSetting(settings, "sample_stride", 1, 1);
    const auto fit = c::fitPrincipalEigenfunctions(*system, equilibrium, records, coordinates, options);

    c::EigenfunctionFitResult bank{fit.functions, c::Spectrum::fromContinuousRates(fit.modes.eigenvalues), {}};
    bank.diagnostics.algorithm = "principal_eigenfunctions";
    const c::KoopmanModel model(bank, configuration);
    const auto evidence = generatorResiduals(primary, *system, model, bank.spectrum);
    auto meta = json::parse(metadata(primary, "principal-eigenfunctions", label, "\"extraction_algorithm\":\"principal_eigenfunctions\""));
    meta.object()["generator_residual"] = evidence;
    meta.object()["principal_eigenfunctions"] = J::Object{
        {"equilibrium", numbers(fit.equilibrium)}, {"coordinates", coordinateSource}, {"coordinate_scale", numbers(fit.scale)},
        {"degree", double(options.degree)}, {"twist", fit.twist}, {"series_order", double(options.seriesOrder)},
        {"records", double(fit.recordCount)}, {"records_continued", double(fit.continued)},
        {"fit_samples", double(fit.fitSamples)}, {"held_out_samples", double(fit.heldOutSamples)},
        {"held_out_relative_error", numbers(fit.heldOutError)}, {"held_out_worst_relative_error", numbers(fit.heldOutWorst)}};
    meta.object()["references"] = J::Array{"Mezic 2020, J. Nonlinear Sci. 30:2091-2145", "Kvalheim and Revzen 2021, Physica D 425:132959",
        "Lan and Mezic 2013, Physica D 242:42-53", "Sanders, Verhulst and Murdock 2007, Averaging Methods in Nonlinear Dynamical Systems"};
    std::vector<double> time;
    for (const auto& record : records) time.insert(time.end(), record.time.begin(), record.time.end());
    c::DataOrigin origin{"principal_eigenfunctions", settings, {}};
    for (const auto& source : sources) origin.inputs.push_back(dataReference(source.path, "time_series"));
    c::NpzRecord archive;
    std::string reason;
    if (!writeExpansionKrom(archive, bank, origin, time, fit.values, {}, withTrainingReferences(json::dump(meta), sources), reason))
        throw std::invalid_argument("principal_eigenfunctions: " + reason);
    return publishObject(root, primary, c::object_kind::krom, "principal-eigenfunctions", std::move(archive));
}

}  // namespace dynsyslab::workflow::postprocess_detail
