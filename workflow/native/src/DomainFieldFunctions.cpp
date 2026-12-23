// domain_field functions (DomainFieldFunctions.hpp), split from DomainFieldPostprocess.cpp, whose header comment documents
// the settings and cites the methods (ComplexContinuation.hpp, LaplaceAverage.hpp, EquilibriumSeries.hpp).
#include "DomainFieldFunctions.hpp"
#include "JobDefaults.hpp"

#include "CoordinateChangeKinds.hpp"
#include "DomainFieldDerived.hpp"
#include "DomainFieldLift.hpp"
#include "PostprocessInternal.hpp"
#include <dynsyslab/core/ComplexContinuation.hpp>
#include <dynsyslab/core/HistoryObservationArchive.hpp>
#include <dynsyslab/core/CoordinateMaps.hpp>
#include <dynsyslab/core/GridFieldArchive.hpp>
#include <dynsyslab/core/KnownEigenfunctions.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/EquilibriumSeries.hpp>
#include <dynsyslab/core/LaplaceAverage.hpp>
#include <dynsyslab/core/System.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
using J = json::Value;

namespace {

std::vector<double> numbers(const J& value) {
    std::vector<double> out;
    for (const auto& item : value.array()) out.push_back(item.number());
    return out;
}
std::vector<std::string> strings(const J& value) {
    std::vector<std::string> out;
    if (std::holds_alternative<std::string>(value.storage())) return {value.string()};
    for (const auto& item : value.array()) out.push_back(item.string());
    return out;
}


// A frame of a grid-field archive (a domain_field result) as the function: sampled only on its own grid.
Function storedField(const J& spec) {
    const bool bare = std::holds_alternative<std::string>(spec.storage());
    const auto path = std::filesystem::u8path(bare ? spec.string() : spec.at("archive").string());
    if (path.empty()) throw std::invalid_argument("domain_field field needs the grid-field archive");
    auto series = c::readGridFieldArchive(c::readNpz(path));
    const auto frame = bare ? std::size_t(0) : std::size_t(spec.at("frame").number(0));
    if (frame >= series.frames.size()) throw std::invalid_argument("domain_field field: the archive has no frame " + std::to_string(frame));
    auto stored = std::make_shared<const c::GridField>(std::move(series.frames[frame]));
    Function out;
    out.outputs = stored->outputs;
    out.dimension = stored->grid.dimension();
    out.storedGrid = stored->grid;
    out.field = [stored](const c::DomainGrid&) { return *stored; };
    return out;
}

// A principal series entry continued along the flow: at complex states (`real` false: the grid is the complex plane of one
// state component, the others at `at`) or on the real state space (`real`: the grid is the state's own).
// The series is a catalogue entry ("library") or, for any system that gives its equations as expressions, computed from them
// at the equilibrium near "equilibrium" for its linear mode "mode" (index by decreasing real part, a pair's upper member first;
// default 0, the slowest), the same Poincare series (EquilibriumSeries.hpp).
c::LibraryPrincipalSeries principalSeriesOf(const J& spec, const c::ODESystem& system) {
    const auto order = std::size_t(spec.at("order").number(jobDefault("domain-field-functions.order")));
    if (!spec.at("library").isNull()) return c::libraryPrincipalSeries(system, spec.at("library").string(), order);
    if (spec.at("equilibrium").isNull()) throw std::invalid_argument("continued/complexified need \"library\" (a principal series entry) or \"equilibrium\"");
    const auto field = system.driftExpressions();
    if (field.empty()) throw std::invalid_argument("continued/complexified equilibrium: the system does not give its equations as expressions");
    const auto x0 = c::equilibriumNear(field, numbers(spec.at("equilibrium")));
    const auto all = c::linearModes(field, x0);
    const auto n = x0.size(), j = std::size_t(spec.at("mode").number(0));
    if (j >= all.eigenvalues.size()) throw std::invalid_argument("continued/complexified mode: the equilibrium has " + std::to_string(all.eigenvalues.size()) + " modes");
    c::LinearModes one{{all.eigenvalues[j]}, {all.gradients.begin() + std::ptrdiff_t(j * n), all.gradients.begin() + std::ptrdiff_t((j + 1) * n)}};
    return {field, x0, all.eigenvalues[j], c::principalSeries(field, x0, one, order)};
}

Function complexifiedFunction(const J& spec, const c::ODESystem& system, bool real) {
    const auto id = spec.at("library").isNull() ? std::string("principal") : spec.at("library").string();
    const auto s = principalSeriesOf(spec, system);
    const auto n = s.equilibrium.size();
    const auto axis = std::size_t(spec.at("axis").number(0));
    const auto at = spec.at("at").isNull() ? s.equilibrium : numbers(spec.at("at"));
    if (axis >= n || at.size() != n) throw std::invalid_argument("complexified: axis is a state component and at one value per component");
    c::ComplexContinuationOptions o;
    o.seriesTolerance = spec.at("series_tolerance").number(o.seriesTolerance);
    o.maximumTime = spec.at("maximum_time").number(0);
    Function out;
    out.outputs = 1;
    out.dimension = real ? n : 2;
    out.rates = {s.rate};
    if (!real) {
        auto domain = c::FunctionDomain::supplied(2);
        const auto& name = system.descriptor().stateNames.at(axis);
        domain.names = {"Re " + name, "Im " + name};
        out.domain = domain;
    }
    out.field = [s, axis, at, o, id, real](const c::DomainGrid& g) {
        const auto points = g.points();
        const auto n = at.size(), count = g.size();
        std::vector<std::complex<double>> z;
        z.reserve(count * n);
        for (std::size_t k = 0; k < count; ++k)
            for (std::size_t j = 0; j < n; ++j)
                z.push_back(real ? std::complex<double>(points[k * n + j])
                                 : j == axis ? std::complex<double>(points[2 * k], points[2 * k + 1]) : std::complex<double>(at[j]));
        const auto r = c::continueComplexified(s.field, s.series, 0, s.rate, z, o);
        c::GridField f;
        f.grid = g;
        f.outputs = 1;
        f.outputNames = {id};
        f.complexValued = true;
        f.values = r.values;
        for (const auto end : r.ends)
            f.status.push_back(end == c::ComplexPathEnd::series || end == c::ComplexPathEnd::flowed ? c::GridStatus::valid : c::GridStatus::undefined);
        return f;
    };
    return out;
}
}  // namespace


Function function(const J& spec, const c::ODESystem& system, const std::vector<std::string>& variables) {
    const auto catalog = system.observableCatalog();
    const auto& parameters = system.configuration().parameters;
    if (!spec.at("observable").isNull()) return {catalog.at(spec.at("observable").string()), {}, 0, 0};
    if (!spec.at("observables").isNull()) return {catalog.coordinates(strings(spec.at("observables")), "domain_function"), {}, 0, 0};
    if (!spec.at("expression").isNull()) {
        auto names = spec.at("variables").isNull() ? variables : strings(spec.at("variables"));
        std::vector<c::AnalyticExpression> parts;
        for (const auto& text : strings(spec.at("expression"))) parts.push_back(c::AnalyticExpression::parse(text, names, parameters));
        const auto label = spec.at("label").string("g");
        return {c::Observable::fromExpressions({label, label, "", "native", {}, false}, std::move(parts)), {}, 0, 0};
    }
    if (!spec.at("library").isNull()) {
        // An entry with a constant eigenvalue is an eigenfunction; a shell entry is a band's generalized
        // eigenfunctions, plotted as their profile e^{i n phi}.
        std::vector<c::Observable> parts;
        std::vector<std::complex<double>> rates;
        for (const auto& id : strings(spec.at("library"))) {
            const auto bands = c::libraryBands(system, {id});
            if (bands.empty()) {
                auto psi = c::libraryEigenfunctions(system, {id}).front();
                rates.push_back(psi.eigenvalue().continuous);
                parts.push_back(std::move(psi));
            }
            else parts.push_back(c::Observable::fromRepresentation({id, id + " profile"}, bands.front().eigenfunctions.functions));
        }
        if (rates.size() != parts.size()) rates.clear();
        return {parts.size() == 1 ? parts.front() : c::Observable::stack("library", "Library eigenfunctions", parts), {}, 0, 0, rates, {}};
    }
    if (!spec.at("krom").isNull()) {
        std::vector<std::size_t> modes;
        for (const auto m : numbers(spec.at("modes"))) {
            if (!(m >= 0) || m != std::floor(m)) throw std::invalid_argument("domain_field krom modes are mode indices");
            modes.push_back(std::size_t(m));
        }
        auto model = std::make_shared<c::KoopmanModel>(c::loadKoopmanModel(std::filesystem::u8path(spec.at("krom").string()),
            system.configuration(), modes, composedBinding(spec)));
        // "coordinates": the state's measurement the K-ROM was fitted on, so psi(q(x)) is drawn on the state space.
        if (!spec.at("coordinates").isNull()) {
            // Also for a K-ROM fitted on a stored series of the measurement, which names that series state_0: the
            // job's "coordinates" says what it was, and the dimensions must agree.
            const auto& q = spec.at("coordinates");
            auto map = !q.at("observables").isNull() ? catalog.coordinates(strings(q.at("observables")), "domain_coordinates") : catalog.at(q.at("observable").string());
            if (map.outputDimension() != model->coordinateDimension())
                throw std::invalid_argument("domain_field coordinates: the K-ROM has another number of coordinates");
            std::vector<std::pair<double, double>> range;
            if (!spec.at("coordinate_range").isNull())
                for (const auto& pair : spec.at("coordinate_range").array()) {
                    const auto v = numbers(pair);
                    if (v.size() != 2) throw std::invalid_argument("domain_field coordinate_range needs [low, high] pairs");
                    range.emplace_back(v[0], v[1]);
                }
            Function out;
            out.outputs = model->eigenfunctionCount();
            out.dimension = system.descriptor().stateDimension;
            out.rates = model->continuousEigenvalues();
            out.composed = composedFunction([model](const double* v) { return model->evaluateCoordinates(v); }, std::move(map), std::move(range));
            return out;
        }
        if (model->requiresExternalCoordinates())
            return {std::nullopt, [model](const double* q) { return model->evaluateCoordinates(q); },
                    model->eigenfunctionCount(), model->coordinateDimension(), model->continuousEigenvalues(), {}};
        std::vector<c::Observable> parts;
        for (std::size_t j = 0; j < model->eigenfunctionCount(); ++j) parts.push_back(model->eigenfunction(j));
        return {parts.size() == 1 ? parts.front() : c::Observable::stack("psi", "K-ROM eigenfunctions", parts), {}, 0, 0,
                model->continuousEigenvalues(), {}};
    }
    if (!spec.at("complexified").isNull()) return complexifiedFunction(spec.at("complexified"), system, false);
    if (!spec.at("continued").isNull()) return complexifiedFunction(spec.at("continued"), system, true);
    if (!spec.at("field").isNull()) return storedField(spec.at("field"));
    throw std::invalid_argument("domain_field function needs observable, observables, expression, library, krom, complexified, continued, field or laplace_average");
}

// The coordinate map h: a function of the state, or the history coordinates of an unforced state
// through a frozen history transform (core::historyMap).
c::Observable coordinateMap(const J& spec, const std::shared_ptr<const c::ODESystem>& system) {
    const auto& history = spec.at("history");
    if (history.isNull()) {
        auto f = function(spec, *system, system->descriptor().stateNames);
        if (!f.observable) throw std::invalid_argument("domain_field map must be a function evaluated point by point (observable, expression, library or krom)");
        return *f.observable;
    }
    if (system->configuration().driver.amplitude != 0) throw std::invalid_argument("a history map needs the unforced system");
    const auto transform = c::loadFrozenHistoryTransform(historyTransformArchive(std::filesystem::u8path(history.at("transform_archive").string())));
    const auto& given = history.at("observable");
    std::optional<c::Observable> measurement;
    if (std::holds_alternative<J::Object>(given.storage()))
        measurement = function(given, *system, system->descriptor().stateNames).observable;
    else measurement = system->observableCatalog().at(given.string(transform.measurement()));
    if (!measurement) throw std::invalid_argument("a history map observable must be a function evaluated point by point");
    auto all = c::historyMap(system, *measurement, transform, history.at("maximum_step").number(jobDefault("domain-field-functions.maximum_step")));
    // xi_k = u_k' window / sigma_k: a vanishing sigma_k carries only roundoff (a constant or too-short record).
    const auto& sigma = transform.basis().singularValues;
    const auto resolved = [&](std::size_t k) {
        if (!(sigma.at(transform.retainedCoordinates().at(k)) > 1e-10 * sigma.front()))
            throw std::invalid_argument("history map: latent coordinate xi_" + std::to_string(k + 1)
                + " has a singular value at roundoff level; the training record does not determine it");
    };
    if (history.at("coordinates").isNull()) {
        for (std::size_t k = 0; k < all.outputDimension(); ++k) resolved(k);
        return all;
    }
    // The latent coordinates to draw, e.g. [0, 1, 3]; they keep their names xi_k.
    std::vector<std::size_t> picks;
    auto descriptor = all.descriptor();
    descriptor.outputNames.clear();
    for (const auto k : numbers(history.at("coordinates"))) {
        if (!(k >= 0) || k != std::floor(k) || std::size_t(k) >= all.outputDimension())
            throw std::invalid_argument("history map coordinates are indices of the retained latent coordinates");
        picks.push_back(std::size_t(k));
        resolved(picks.back());
        descriptor.outputNames.push_back(all.descriptor().outputNames.at(picks.back()));
    }
    const auto n = all.stateDimension(), m = picks.size();
    return c::Observable(std::move(descriptor), n, m, [all, picks](const double* x) {
        const auto values = all.evaluate(x);
        c::Observable::Values out;
        for (const auto k : picks) out.push_back(values[k]);
        return out;
    });
}

// The eigenfunction inside a measurement, by Laplace averages from the grid's points.
Function laplaceFunction(const J& spec, const c::ODESystem& system, const std::vector<double>& last) {
    const auto& configuration = system.configuration();
    if (configuration.driver.amplitude != 0) throw std::invalid_argument("laplace_average needs the unforced system");
    const auto n = system.descriptor().stateDimension;
    const auto name = spec.at("observable").string();
    c::LaplaceAverageOptions o;
    auto point = spec.at("equilibrium").isNull() ? last : numbers(spec.at("equilibrium"));
    if (point.size() != n) throw std::invalid_argument("laplace_average equilibrium needs one value per state component");
    if (const auto field = system.driftExpressions(); !field.empty() && spec.at("equilibrium").isNull() && spec.at("eigenvalue").isNull())
        point = c::equilibriumNear(field, point);
    if (!spec.at("eigenvalue").isNull()) {
        const auto v = numbers(spec.at("eigenvalue"));
        if (v.size() != 2) throw std::invalid_argument("laplace_average eigenvalue is [re, im]");
        o.rate = {v[0], v[1]};
    } else {
        const auto field = system.driftExpressions();
        if (field.empty()) throw std::invalid_argument("laplace_average needs \"eigenvalue\": the system does not give its equations as expressions");
        o.rate = c::linearModes(field, point).eigenvalues.front();
    }
    const auto catalog = system.observableCatalog();
    o.offset = !spec.at("offset").isNull() ? spec.at("offset").number() : o.rate.real() < 0 ? catalog.at(name).evaluateReal(point.data()).front() : 0.0;
    o.start = spec.at("start").number(0);
    o.duration = spec.at("duration").number(o.duration);
    o.step = spec.at("step").number(o.step);
    Function out;
    out.outputs = 1;
    out.dimension = n;
    out.rates = {o.rate};
    out.field = [configuration, name, o](const c::DomainGrid& g) { return c::laplaceAverageField(configuration, name, o, g); };
    return out;
}

}  // namespace dynsyslab::workflow::postprocess_detail
