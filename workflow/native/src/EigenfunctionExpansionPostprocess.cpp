// Postprocess method eigenfunction_expansion: eigenfunctions delivered by hand. Like any other
// method it supplies a dictionary and coefficients; it just takes them from the job.
//
//   {"name": "eigenfunction_expansion", "settings": {
//      "domain": "state" | ["echo", "echo_dot"],        state, or catalog observables of the state
//      "variables": ["r", "v"],                          names used in expressions (default q0, q1, ...)
//      "eigenvalues": [[-0.1, 1.7]],                     continuous rates, [re, im]
//      "dictionary": [{"monomial": [1, 0]}, {"exponential": [0, -0.5]}, {"expression": "sin(r)*v"},
//                     {"gaussian": {"node": [1, 0], "width": 0.3}}, {"cosine": [2, 0], "phase": 0.1}],
//      "coefficients": [[[1, 0], [0.5, -0.2], 0.1, [0, 1], 2]]}}   one row per eigenvalue
//
// Shorthand: "eigenfunctions": [{"real": "r", "imag": "-v/1.7"}] decomposes each text into
// dictionary terms (FunctionExpansion::fromExpressions): polynomial parts become monomials, other
// pieces expression terms, so hand-written and fitted eigenfunctions share terms.
//
// Library: "library": true | ["x_1", "eta"] loads the source system's own hand-derived (a job may name a "system" instead of
// sources: runSystemEigenfunctionExpansion)
// eigenfunctions (DynamicalKnowledge::eigenfunctions) with its parameters, and its spectrum's regions and lattices;
// "series_order" or "series_tolerance" (default 1e-10 on the source's states) sets how far a series entry is summed. Entries with
// a constant eigenvalue are the krom's eigenpairs (a principal entry with a power series is that series, exact
// but local to its equilibrium; stage principal_eigenfunctions covers the basin); shell entries are spectral bands of its spectrum.
//
// Each pair carries its relative generator residual ||grad psi . f - lambda psi|| / ||psi|| (core/Eigenpair.hpp) at
// the source's states, f the system's unforced vector field: a function that is not an eigenfunction shows it.
#include <dynsyslab/core/LongPath.hpp>
#include "TimeSeriesSource.hpp"
#include "DictionaryTerms.hpp"
#include "ExpansionArchive.hpp"
#include "PostprocessInternal.hpp"
#include <dynsyslab/core/AnalyticExpression.hpp>
#include <dynsyslab/core/EigenfunctionFit.hpp>
#include <dynsyslab/core/KnownEigenfunctions.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/System.hpp>

#include <cmath>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace c = dynsyslab::core;
using J = json::Value;

namespace {

std::complex<double> coefficient(const J& value) {
    if (std::holds_alternative<double>(value.storage())) return value.number();
    const auto& pair = value.array();
    if (pair.size() != 2) throw std::invalid_argument("a complex coefficient is [real, imaginary]");
    return {pair[0].number(), pair[1].number()};
}

}  // namespace

J generatorResiduals(const SourceData& source, const c::ODESystem& system, const c::KoopmanModel& model, c::Spectrum& spectrum) {
    const std::size_t n = system.descriptor().stateDimension, m = spectrum.size();
    if (!source.samples() || source.dimension() != n || !isStateRecord(source) || model.requiresExternalCoordinates())
        return J::Object{{"status", "not evaluated: the source holds no states of the system"}};
    std::vector<double> residual(m, 0.0), norm(m, 0.0), f(n);
    std::vector<std::size_t> used(m, 0);
    for (std::size_t k = 0; k < source.samples(); ++k) {
        const double* x = source.values().data() + k * n;
        system.rhsWithInput(source.time()[k], x, 0.0, f.data());
        const auto psi = model.evaluate(x);
        const auto gradient = model.stateJacobian(x);
        for (std::size_t j = 0; j < m; ++j) {
            std::complex<double> defect = -spectrum.continuousRates()[j] * psi[j];
            for (std::size_t a = 0; a < n; ++a) defect += gradient[j * n + a] * f[a];
            const double r = std::norm(defect), w = std::norm(psi[j]);
            if (!std::isfinite(r) || !std::isfinite(w)) continue;
            residual[j] += r; norm[j] += w; ++used[j];
        }
    }
    J::Array counts;
    for (std::size_t j = 0; j < m; ++j) {
        counts.emplace_back(double(used[j]));
        if (used[j] && norm[j] > 0)
            spectrum.setResidual(j, c::EigenpairResidual{std::sqrt(residual[j] / norm[j]), c::residual_definition::generatorRelative,
                                                         c::residual_scope::empiricalHeldOut});
    }
    return J::Object{{"status", "evaluated"}, {"samples", double(source.samples())}, {"samples_used", J(std::move(counts))}};
}

std::filesystem::path runEigenfunctionExpansion(const std::filesystem::path& sourcePath, const J& settings,
                                                const std::filesystem::path& root, const std::string& label) {
    return runEigenfunctionExpansion(loadSource(sourcePath), settings, root, label);
}

// A job without sources that names a system: {"kind": "postprocess", "system": {"name": "rpe", "preset": ..., "parameters": {...}},
// "methods": [{"name": "eigenfunction_expansion", "settings": {"library": true}}]}. The system stands in for a record: it gives the
// configuration and nothing else, so there is no residual check and a series is summed to series_order (default 30).
std::filesystem::path runSystemEigenfunctionExpansion(const J& system, const J& settings, const std::filesystem::path& root,
                                                      const std::string& label) {
    if (settings.at("library").isNull()) throw std::invalid_argument("eigenfunction_expansion without sources loads a system's library: give \"library\"");
    c::SystemConfiguration requested;
    requested.identifier = system.at("name").string();
    requested.preset = system.at("preset").string();
    for (const auto& [name, value] : system.at("parameters").object()) requested.parameters[name] = value.number();
    if (requested.identifier.empty()) throw std::invalid_argument("a system without sources needs its \"name\"");
    const auto resolved = c::createSystem(requested)->configuration();
    J::Object parameters;
    for (const auto& [name, value] : resolved.parameters) parameters[name] = value;
    SourceData source;
    source.metadataJson = json::dump(J(J::Object{{"label", resolved.identifier + " (system)"}, {"system", resolved.identifier},
        {"system_configuration", J::Object{{"identifier", resolved.identifier}, {"preset", resolved.preset}, {"parameters", J(std::move(parameters))},
                                           {"equations_version", resolved.equationsVersion}}}}));
    // The system's configuration is the input on record: a small archive of it, named by its content, under <root>/systems.
    const auto directory = root / "systems";
    std::filesystem::create_directories(dynsyslab::core::extendedLengthPath(directory));
    source.path = directory / std::filesystem::u8path(resolved.identifier + "-" + c::equationsFingerprint(resolved).substr(0, 12) + ".system.npz");
    if (!std::filesystem::exists(dynsyslab::core::extendedLengthPath(source.path))) {
        c::NpzRecord record;
        record.arrays["metadata_json"] = c::NpyArray::fromString(source.metadataJson);
        c::writeNpzAtomic(source.path, record);
    }
    return runEigenfunctionExpansion(source, settings, root, label);
}

std::filesystem::path runEigenfunctionExpansion(const SourceData& source, const J& settings,
                                                const std::filesystem::path& root, const std::string& label) {
    const auto configuration = systemConfiguration(source);
    const auto system = c::createSystem(configuration);
    std::size_t seriesOrder = 0;   // the order a library series was summed to
    const auto publishBank = [&](c::EigenfunctionFitResult bank, const char* sourceKind) {
        const c::KoopmanModel model(bank, configuration);  // the eigenfunctions must form a model of this system
        const auto evidence = generatorResiduals(source, *system, model, bank.spectrum);
        auto meta = json::parse(metadata(source, "eigenfunction-expansion", label,
            std::string("\"eigenfunction_source\":\"") + sourceKind + "\",\"extraction_algorithm\":\"eigenfunction_expansion\""));
        meta.object()["eigenfunction_expansion_settings"] = settings;
        meta.object()["generator_residual"] = evidence;
        if (seriesOrder) meta.object()["series_order"] = double(seriesOrder);
        c::NpzRecord archive;
        std::string reason;
        const c::DataOrigin origin{"eigenfunction_expansion", settings, {dataReference(source.path, "time_series")}};
        if (!writeExpansionKrom(archive, bank, origin, {}, {}, {}, json::dump(meta), reason))
            throw std::invalid_argument("eigenfunction_expansion: " + reason);
        return publishObject(root, source, dynsyslab::core::object_kind::krom, "koopman-eigenfunction-expansion", std::move(archive));
    };
    if (const auto& library = settings.at("library"); !library.isNull() && library.boolean(true)) {
        for (const char* key : {"domain", "variables", "eigenvalues", "dictionary", "coefficients", "eigenfunctions"})
            if (!settings.at(key).isNull())
                throw std::invalid_argument(std::string("eigenfunction_expansion: \"library\" takes the system's own functions and "
                                                        "domain; it does not read \"") + key + "\"");
        std::vector<std::string> ids;
        if (!std::holds_alternative<bool>(library.storage()))
            for (const auto& id : library.array()) ids.push_back(id.string());
        // Shell entries are generalized eigenfunctions: they join the krom's spectrum as bands, not pairs.
        if (!settings.at("reference_state").isNull())
            throw std::invalid_argument("eigenfunction_expansion: reference_state is gone; shell entries load as spectral bands"
                                        " (generalized eigenfunctions on the continuous spectrum), not as eigenpairs of one orbit");
        // A series entry is summed to "series_order", or to the order whose generator residual on the source's states (up to
        // 400 of them) is at most "series_tolerance" (KnownEigenfunctions.hpp).
        c::LibrarySeriesOptions series;
        series.order = std::size_t(settings.at("series_order").number(0));
        series.tolerance = settings.at("series_tolerance").number(series.tolerance);
        if (const auto n = system->descriptor().stateDimension; source.samples() && source.dimension() == n && isStateRecord(source)) {
            const auto stride = std::max<std::size_t>(1, source.samples() / 400);
            for (std::size_t k = 0; k < source.samples(); k += stride)
                series.states.insert(series.states.end(), source.values().begin() + std::ptrdiff_t(k * n), source.values().begin() + std::ptrdiff_t((k + 1) * n));
        }
        auto bank = c::libraryEigenfunctionBank(*system, ids, series);
        seriesOrder = bank.diagnostics.directFitCount;
        return publishBank(std::move(bank), "system-library");
    }
    c::FunctionDomain domain;
    const auto& requested = settings.at("domain");
    if (requested.isNull() || (std::holds_alternative<std::string>(requested.storage()) && requested.string() == "state")) {
        domain = c::FunctionDomain::physicalState(system->descriptor().stateDimension);
    } else {
        std::vector<std::string> names;
        for (const auto& name : requested.array()) names.push_back(name.string());
        if (names.empty()) throw std::invalid_argument("eigenfunction_expansion: domain is \"state\" or a list of catalog observables");
        const auto catalog = system->observableCatalog();
        std::size_t dimension = 0;  // a vector observable contributes one coordinate per output
        for (const auto& name : names) dimension += catalog.at(name).outputDimension();
        domain = c::FunctionDomain::fromCatalog(names, dimension, &catalog);
    }
    std::vector<std::string> variables;
    for (const auto& name : settings.at("variables").array()) variables.push_back(name.string());
    if (variables.empty())
        for (std::size_t k = 0; k < domain.dimension; ++k) variables.push_back("q" + std::to_string(k));
    if (variables.size() != domain.dimension)
        throw std::invalid_argument("eigenfunction_expansion needs one variable name per domain coordinate");

    std::vector<std::complex<double>> rates;
    for (const auto& value : settings.at("eigenvalues").array()) rates.push_back(coefficient(value));
    if (rates.empty()) throw std::invalid_argument("eigenfunction_expansion needs eigenvalues");

    std::vector<c::DictionaryTerm> terms;
    std::vector<std::complex<double>> coefficients;
    if (!settings.at("dictionary").isNull()) {
        for (const auto& spec : settings.at("dictionary").array()) terms.push_back(dictionaryTerm(spec, domain.dimension, variables));
        const auto& rows = settings.at("coefficients").array();
        if (rows.size() != rates.size()) throw std::invalid_argument("eigenfunction_expansion needs one coefficient row per eigenvalue");
        for (const auto& row : rows) {
            if (row.array().size() != terms.size()) throw std::invalid_argument("each coefficient row needs one entry per dictionary term");
            for (const auto& value : row.array()) coefficients.push_back(coefficient(value));
        }
        if (!settings.at("eigenfunctions").isNull())
            throw std::invalid_argument("eigenfunction_expansion takes a dictionary with coefficients or written eigenfunctions, not both");
    } else {  // shorthand: each written function decomposes into dictionary terms
        const auto& written = settings.at("eigenfunctions").array();
        if (written.size() != rates.size()) throw std::invalid_argument("eigenfunction_expansion needs one eigenfunction per eigenvalue");
        std::vector<c::AnalyticExpression> parts;
        for (const auto& item : written)
            for (const char* part : {"real", "imag"}) parts.push_back(c::AnalyticExpression::parse(item.at(part).string("0"), variables));
        const auto split = c::FunctionExpansion::fromExpressions(parts, domain);
        terms = split.dictionary().terms();
        const std::size_t n = terms.size();
        coefficients.assign(rates.size() * n, {});
        for (std::size_t j = 0; j < rates.size(); ++j)
            for (std::size_t k = 0; k < n; ++k)
                coefficients[j * n + k] = split.coefficients()[2 * j * n + k]
                                        + std::complex<double>(0.0, 1.0) * split.coefficients()[(2 * j + 1) * n + k];
    }
    return publishBank({c::FunctionExpansion(std::make_shared<const c::ExpansionDictionary>(domain.dimension, std::move(terms)),
                                             std::move(coefficients), domain),
                        c::Spectrum::fromContinuousRates(rates), {}},
                       "hand-written");
}

}  // namespace dynsyslab::workflow::postprocess_detail
