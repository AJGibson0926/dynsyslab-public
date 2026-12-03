// Postprocess method eigenfunction_errors: error metrics of an eigenfunction set, swept over
// interpolant methods (and optionally its expansions), to choose the interpolant for an application. An
// interpolant is scored by leave-one-out: its value at each sample from the other samples (at its own
// nodes every interpolant that reproduces them would score zero). Expansions are scored at the samples.
//
//   {"name": "eigenfunction_errors", "settings": {
//      "interpolation_methods": [{"name": "inverse_distance", "neighbors": 8, "power": 2},
//                                {"name": "rbf_thin_plate", "neighbors": 16}],   default: every method
//      "domain": "state",                         optional check of the interpolation's domain
//      "include_expansion": true,                 also score every other representation: the time-delay window
//                                                 map (needs the input) and the polynomials or other expansions
//                                                 (a krom without an interpolation has only these)
//      "spectral_weight": true}}                  also write each mode's empirical spectral weight
//
// Output arrays (rows in the order evaluated): value_error and koopman_residual, rows x modes;
// metadata "rows" names each row.
#include "PostprocessInternal.hpp"
#include "SampledDomain.hpp"
#include "TimeSeriesSource.hpp"
#include <dynsyslab/core/KoopmanArchive.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace c = dynsyslab::core;
using J = json::Value;

namespace {

using Complex = std::complex<double>;

// Value errors and one-step residuals of predicted values (samples x modes) against the samples, as
// KoopmanModel::errors defines them; a sample whose time does not advance starts another trajectory.
c::EigenfunctionErrors errorsOf(const c::KoopmanModel& set, const std::vector<Complex>& predicted,
                                const std::string& name, const std::string& domain) {
    const auto& trained = set.samples();
    const std::size_t n = trained.samples(), m = trained.modes;
    c::EigenfunctionErrors out{name, domain, n, std::vector<double>(m), std::vector<double>(m)};
    for (std::size_t mode = 0; mode < m; ++mode) {
        double error = 0, norm = 0, residual = 0, base = 0;
        for (std::size_t k = 0; k < n; ++k) {
            const auto value = predicted[k * m + mode], truth = trained.values[k * m + mode];
            error += std::norm(value - truth);
            norm += std::norm(truth);
            if (k + 1 == n || !(trained.time[k + 1] > trained.time[k])) continue;
            residual += std::norm(predicted[(k + 1) * m + mode]
                - set.spectrum().transition(mode, trained.time[k + 1] - trained.time[k]) * value);
            base += std::norm(value);
        }
        out.valueRelative[mode] = std::sqrt(error / std::max(norm, 1e-300));
        out.koopmanResidual[mode] = std::sqrt(residual / std::max(base, 1e-300));
    }
    return out;
}

c::EigenfunctionErrors leaveOneOutErrors(const c::KoopmanModel& set) {
    const auto& interpolation = set.interpolation();
    const auto& trained = set.samples();
    if (interpolation.data().samples != trained.samples() || interpolation.outputCount() != trained.modes)
        throw std::invalid_argument("interpolation points do not match the samples");
    std::vector<Complex> predicted;
    predicted.reserve(trained.values.size());
    for (std::size_t k = 0; k < trained.samples(); ++k) {
        const auto psi = interpolation.evaluateWithout(k);
        predicted.insert(predicted.end(), psi.begin(), psi.end());
    }
    return errorsOf(set, predicted, "interpolation", c::domainName(interpolation.coordinates()));
}

// A representation without a window, at the samples' points of its domain: from the states at the samples when its
// domain is computed from the state, else the interpolation's points when both are on the same coordinates.
c::EigenfunctionErrors expansionErrors(const c::KoopmanModel& set, const c::EigenfunctionRepresentation& rep) {
    const auto& trained = set.samples();
    if (!trained.samples()) throw std::invalid_argument("eigenfunction_errors: this krom stores no eigenfunction values to compare with");
    const auto name = c::domainName(rep.function->coordinates());
    std::vector<double> points;
    if (rep.function->coordinates().requiresExternalValues()) {
        if (c::domainName(set.interpolation().coordinates()) != name || set.interpolation().data().samples != trained.samples())
            throw std::invalid_argument("eigenfunction_errors: the " + rep.name + " representation is on " + name
                                        + ", whose values at the samples are not stored");
        points = set.interpolation().points();
    } else {
        const auto states = trainingStates(set);
        auto domain = rep.function->coordinates();
        if (domain.needsCatalog()) {
            const auto system = c::createSystem(set.hasPhysicalSystem() ? set.systemConfiguration() : states.system);
            domain = domain.bound(system->observableCatalog());
        }
        points = domain.stateMap->evaluateRealBatch(states.values, trained.samples());
    }
    const std::size_t width = rep.function->coordinateDimension();
    if (points.size() != trained.samples() * width) throw std::invalid_argument("eigenfunction_errors: the samples' points do not fit the " + rep.name + " domain");
    std::vector<Complex> predicted;
    for (std::size_t k = 0; k < trained.samples(); ++k) {
        const auto psi = rep.function->evaluate(points.data() + k * width);
        predicted.insert(predicted.end(), psi.begin(), psi.end());
    }
    return errorsOf(set, predicted, rep.name, name);
}

}  // namespace

std::filesystem::path runEigenfunctionErrors(const std::filesystem::path& sourcePath, const J& settings,
                                             const std::filesystem::path& root, const std::string& label) {
    const auto archive = c::readNpz(sourcePath);
    if (!c::isKrom(archive)) throw std::invalid_argument("eigenfunction_errors needs a krom");
    auto set = c::loadKoopmanModel(sourcePath);
    const bool interpolated = std::any_of(set.representations().begin(), set.representations().end(), [](const auto& rep) {
        return dynamic_cast<const c::FunctionInterpolation*>(rep.function.get()) != nullptr; });
    if (!interpolated && (!settings.at("interpolation_methods").isNull() || !settings.at("domain").isNull()))
        throw std::invalid_argument("eigenfunction_errors: this krom has no interpolation to sweep; it scores its other representations");
    std::vector<J> methods;
    if (!interpolated) {
    } else if (settings.at("interpolation_methods").isNull())
        for (const auto& name : c::interpolationMethods()) methods.push_back(J::Object{{"name", name}});
    else
        for (const auto& item : settings.at("interpolation_methods").array()) methods.push_back(item);
    // The interpolation has one domain, fixed when the eigenfunctions were made; "domain" only checks it.
    const auto domain = settings.at("domain").string();
    if (const auto own = interpolated ? c::domainName(set.interpolation().coordinates()) : domain; !domain.empty() && domain != own)
        throw std::invalid_argument("these eigenfunctions are interpolated on " + own + ", not " + domain);
    const std::size_t modes = set.liftedDimension();
    std::vector<double> value, residual;
    J::Array rows;
    auto record = [&](const c::EigenfunctionErrors& e, J row) {
        value.insert(value.end(), e.valueRelative.begin(), e.valueRelative.end());
        residual.insert(residual.end(), e.koopmanResidual.begin(), e.koopmanResidual.end());
        row.object()["domain"] = e.domain;
        row.object()["samples"] = double(e.samples);
        rows.emplace_back(std::move(row));
    };
    const std::size_t defaultNeighbors = interpolated ? set.interpolation().data().neighbors : 0;
    for (const auto& spec : methods) {
        std::size_t neighbors = defaultNeighbors;
        const auto method = c::interpolationMethodFromJson(spec, &neighbors);
        set.setInterpolationMethod(method, neighbors);
        record(leaveOneOutErrors(set), J::Object{{"representation", "interpolation"}, {"scoring", "leave-one-out"},
               {"method", c::interpolationMethodJson(method, neighbors)}});
    }
    if (!interpolated || settings.at("include_expansion").boolean(false)) {
        std::size_t scored = 0;
        for (const auto& rep : set.representations()) {
            if (dynamic_cast<const c::FunctionInterpolation*>(rep.function.get())) continue;
            J row = J::Object{{"representation", rep.name}, {"scoring", "at the samples"}};
            ++scored;
            if (rep.function->coordinates().window) {
                std::vector<std::filesystem::path> inputs;
                for (const auto& input : set.origin().inputs)
                    if (input.role == "time_series") inputs.push_back(std::filesystem::u8path(input.path));
                const auto input = loadTimeSeriesRecords(inputs);
                record(set.errors(rep.name, &input), std::move(row));
            } else {
                record(expansionErrors(set, rep), std::move(row));
            }
        }
        if (!scored) throw std::invalid_argument("eigenfunction_errors include_expansion: this krom has no representation besides its interpolation");
    }
    c::NpzRecord out;
    out.arrays["value_error"] = c::NpyArray::fromDoubles({rows.size(), modes}, value);
    out.arrays["koopman_residual"] = c::NpyArray::fromDoubles({rows.size(), modes}, residual);
    out.arrays["continuous_eigenvalues"] = c::NpyArray::fromComplex({modes}, set.spectrum().continuousRates());
    if (settings.at("spectral_weight").boolean(false))  // samples x modes (KoopmanModel.hpp empiricalSpectralWeight)
        out.arrays["spectral_weight"] = c::NpyArray::fromDoubles({set.samples().samples(), modes}, c::empiricalSpectralWeight(set.samples()));
    SourceData source;  // provenance only: the eigenfunction archive is not a time series
    source.path = sourcePath;
    source.metadataJson = archive.metadataJson();
    auto meta = json::parse(metadata(source, "eigenfunction-errors", label, "\"source_eigenfunctions\":\""
        + escaped(std::filesystem::absolute(sourcePath).generic_u8string()) + "\""));
    meta.object()["rows"] = rows;
    out.arrays["metadata_json"] = c::NpyArray::fromString(json::dump(meta));
    return publishObject(root, source, dynsyslab::core::object_kind::report, "eigenfunction-errors", std::move(out));
}

}  // namespace dynsyslab::workflow::postprocess_detail
