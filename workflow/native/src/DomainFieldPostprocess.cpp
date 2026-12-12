// Postprocess method domain_field: a function sampled on a grid of its domain, or a coordinate map
// acting on it, archived as dynsyslab.grid-field/v1 for Viewer (core/DomainGrid.hpp,
// core/CoordinateMaps.hpp, core/GridFieldArchive.hpp).
//
//   {"name": "domain_field", "settings": {
//      "function": {"observable": "angle"} | {"observables": ["echo", "echo_dot"]}
//                | {"expression": "x_1*cos(x_2)", "variables": [...]}       (default: state names)
//                | {"library": "libration_phase"}  (a shell entry plots its profile e^{i n phi})
//                | {"krom": "path.npz", "modes": [0, 1], "eigenfunction_representation": "polynomial"}
//                | {"complexified": {"library": "principal", "axis": 0, "at": [1, 0], "order": 40,
//                   "series_tolerance": 1e-10, "maximum_time": 0}}   (core/ComplexContinuation.hpp: a principal series
//                  entry at complex states, continued along the complexified flow. The domain is the complex plane of
//                  state `axis`, (Re, Im), the other states held at `at` (default the equilibrium); give its lower and
//                  upper. States the flow does not carry to the series' disc are left undefined.)
//                | {"continued": {"library": "principal", "order": 40}}   (the same entry on the real state grid: the series
//                  where it converges, the flow elsewhere, backward for a repelling equilibrium; the exact eigenfunction on
//                  the whole (backward) basin)
//                | {"continued": {"equilibrium": [6, 6, 14], "mode": 0, "order": 20}}   (no catalogue entry: the series of
//                  linear mode `mode` computed from the system's equations at the equilibrium near `equilibrium`; also
//                  for complexified)
//                | {"laplace_average": {"observable": "radius", "eigenvalue": [-0.06, 6.28], "duration": 20,
//                   "start": 0, "step": 0.01, "offset": 1, "equilibrium": [1, 0]}},   (core/LaplaceAverage.hpp;
//                  eigenvalue: default the slowest oscillation of the equilibrium's Jacobian; offset: default the
//                  observable there; equilibrium: default found from the source's last sample)
//                | {"field": "grid-field.npz"} | {"field": {"archive": "...", "frame": 0}}   (a stored domain_field
//                  result, e.g. a continued psi, reused on its own grid; `domain` is then ignored)
//      "domain": {"lower": [...], "upper": [...], "points": 101 | [per axis], "axes": [0, 1], "anchor": [...]},
//                default: the source trajectory's bounds, every coordinate up to three
//                | {"krom": ..., "modes": [0], "coordinates": {"observable": "far_field_acoustic_echo"},
//                   "coordinate_range": [[-0.5, 0.8]]}   (a K-ROM of a measurement, drawn on the state space; undefined
//                  where the measurement leaves the range)
//      "divide_by": [re, im] | {"input_map_of": krom} | {"input_action_at": [1, 0]},   scales the values
//      "operation": "evaluate" (default) | "phase_amplitude" | "input_action" | "gradient_norm"
//                 | "koopman_action" | "push_forward" | "pull_back"
//                 | "round_trip" | "fold_set",
//      "time_step": 0.1, "steps": 8, "maximum_step": 0.01,     koopman_action: g o Phi^{k dt}
//      "map": {"observables": ["echo", "echo_dot"]} | {"expression": [...]},   the coordinate map h
//           | {"history": {"transform_archive": "xi.npz", "observable": "name" | {"expression": ...},
//                          "coordinates": [0, 1, 2], "maximum_step": 0.01}}
//                  the H-SVD latent coordinates xi = Phi(x) of a scalar observable along the unforced orbit ending at x
//                  (core::historyMap; observable defaults to the transform's measurement, coordinates to all it retains)
//      "target": {"lower": [...], "upper": [...], "points": 101},  default: bounds of h(domain)
//      "tolerance": 1e-3, "oversampling": 3,                   push_forward / round_trip conflicts
//                                                              and source refinement
//      "animation": {"frame_seconds": 0.4, "loop": true, "autoplay": true}}}   several frames
//
// phase_amplitude turns each eigenfunction psi into (arg psi, ln|psi| / Re lambda) (|psi| alone when Re lambda is 0 or not
// known): their level sets are the isochrons and the isostables, the states that reach the attractor in step and at
// the same time (Winfree 1967, J. Theor. Biol. 16:15-42; Mauroy, Mezic and Moehlis 2013, Physica D 261:19-30).
// input_action is grad psi . g (the input map B_psi of a krom), one complex output per function and input; gradient_norm
// is |grad psi| over the state, one real output per function (DomainFieldDerived.hpp).
//
// pull_back evaluates G o h on the domain, with `function` written in the map's output
// coordinates (an expression whose variables default to the map's output names).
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
namespace c = dynsyslab::core;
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

// A real or complex function of `variables`, from a catalog, an expression, the library or a K-ROM.
// `pointFunction` is set instead when a K-ROM is a function of coordinates the state cannot give.
struct Function {
    std::optional<c::Observable> observable;
    c::PointFunction pointFunction;
    std::size_t outputs{}, dimension{};
    std::vector<std::complex<double>> rates;  // of eigenfunctions, when known
    std::function<c::GridField(const c::DomainGrid&)> field;  // computed on a whole grid
    std::optional<c::FunctionDomain> domain;                   // its own domain, when not the state
    std::optional<c::DomainGrid> storedGrid;                   // a stored field: only its own grid
    c::PointFunction composed;                                  // a K-ROM of a measurement, as a function of the state
};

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
    const auto order = std::size_t(spec.at("order").number(40));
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
    auto all = c::historyMap(system, *measurement, transform, history.at("maximum_step").number(1e-2));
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

// (arg psi, ln|psi| / Re lambda) per eigenfunction.
c::GridField phaseAmplitude(const c::GridField& psi, const std::vector<std::complex<double>>& rates) {
    auto out = psi;
    const auto m = psi.outputs;
    out.outputs = 2 * m;
    out.values.assign(psi.values.size() * 2, {});
    const auto points = m ? psi.values.size() / m : 0;
    for (std::size_t k = 0; k < points; ++k)
        for (std::size_t j = 0; j < m; ++j) {
            const auto v = psi.values[k * m + j];
            const double rate = j < rates.size() ? rates[j].real() : 0;
            out.values[k * 2 * m + 2 * j] = std::arg(v);
            out.values[k * 2 * m + 2 * j + 1] = rate != 0 ? std::log(std::abs(v)) / rate : std::abs(v);
        }
    return out;
}

// "divide_by": a complex number [re, im], {"input_map_of": krom, "mode": j} (that K-ROM's constant input map b_fit) or
// {"input_action_at": [x...]} (b(x*) = grad psi . g of the plotted function there). Output j (input 0 of an input action)
// is divided by it; |grad psi| is divided by its magnitude.
void divideBy(c::GridFieldSeries& series, const J& spec, const Function& f, const c::ODESystem& system, bool normOnly) {
    std::complex<double> divisor;
    if (std::holds_alternative<J::Array>(spec.storage())) {
        const auto v = numbers(spec);
        divisor = {v.at(0), v.size() > 1 ? v[1] : 0.0};
    } else if (!spec.at("input_map_of").isNull()) {
        const auto record = c::readNpz(std::filesystem::u8path(spec.at("input_map_of").string()));
        divisor = record.at("control_constant_matrix").complexDoubles().at(std::size_t(spec.at("mode").number(0)));
    } else {
        const auto x = numbers(spec.at("input_action_at"));
        const auto n = system.descriptor().stateDimension;
        if (x.size() != n) throw std::invalid_argument("divide_by input_action_at needs one value per state component");
        const auto jacobian = functionJacobian(f.observable ? &*f.observable : nullptr, f.composed, x.data(),
                                               f.observable ? f.observable->outputDimension() : f.outputs, n);
        const auto B = system.inputMatrix(x.data());
        const auto m = B.size() / n, j = std::size_t(spec.at("mode").number(0));
        for (std::size_t a = 0; a < n; ++a) divisor += jacobian.at(j * n + a) * B[a * m];
    }
    if (!(std::abs(divisor) > 0)) throw std::invalid_argument("domain_field divide_by is zero");
    if (normOnly) divisor = std::abs(divisor);
    for (auto& frame : series.frames) {
        for (auto& v : frame.values) v /= divisor;
        if (!normOnly && divisor.imag() != 0) frame.complexValued = true;
    }
}

c::DomainGrid grid(const J& spec, c::FunctionDomain domain, const std::vector<double>& samples) {
    const auto d = domain.dimension;
    const auto& given = spec.at("points");
    const bool perAxis = std::holds_alternative<J::Array>(given.storage());
    const auto points = std::size_t(perAxis ? 2 : given.number(d <= 2 ? 101 : 41));
    auto out = spec.at("lower").isNull() ? c::DomainGrid::around(domain, samples, points)
                                         : c::DomainGrid::box(domain, numbers(spec.at("lower")), numbers(spec.at("upper")), points);
    std::vector<std::size_t> axes;
    if (!spec.at("axes").isNull()) for (const auto a : numbers(spec.at("axes"))) axes.push_back(std::size_t(a));
    else for (std::size_t j = 0; j < std::min<std::size_t>(d, 3); ++j) axes.push_back(j);
    for (std::size_t j = 0; j < d; ++j) out.anchor[j] = (out.axes[j].lower + out.axes[j].upper) / 2;  // default slice: the middle
    if (!spec.at("anchor").isNull()) out.anchor = numbers(spec.at("anchor"));
    std::vector<c::GridAxis> kept;
    for (const auto a : axes) kept.push_back(out.axes.at(a));
    if (perAxis) {
        const auto counts = numbers(given);
        if (counts.size() != kept.size()) throw std::invalid_argument("domain points need one count per axis");
        for (std::size_t a = 0; a < kept.size(); ++a) kept[a].points = std::size_t(counts[a]);
    }
    out.axes = std::move(kept);
    out.validate();
    return out;
}

c::GridField evaluate(const Function& f, const c::DomainGrid& g) {
    if (f.field) return f.field(g);
    if (f.composed) {
        auto out = c::evaluateOnGrid(f.composed, f.outputs, g);
        out.complexValued = true;
        return out;
    }
    return f.observable ? c::evaluateOnGrid(*f.observable, g) : c::evaluateOnGrid(f.pointFunction, f.outputs, g);
}

}  // namespace

std::filesystem::path runDomainField(const std::filesystem::path& sourcePath, const J& settings,
                                     const std::filesystem::path& root, const std::string& label) {
    const auto source = loadSource(sourcePath);
    const auto configuration = systemConfiguration(source);
    const std::shared_ptr<const c::ODESystem> system = c::createSystem(configuration);
    const auto& stateNames = system->descriptor().stateNames;
    const auto operation = settings.at("operation").string("evaluate");
    const auto mapSpec = settings.at("map");
    std::optional<c::Observable> map;
    if (!mapSpec.isNull()) map = coordinateMap(mapSpec, system);
    const bool derivative = operation == "input_action" || operation == "gradient_norm";
    if (!map && !derivative && operation != "evaluate" && operation != "koopman_action" && operation != "phase_amplitude")
        throw std::invalid_argument("domain_field " + operation + " needs a coordinate map");

    // The domain: the state space, or the K-ROM's own coordinates when the state cannot give them.
    const bool ownFunction = operation != "pull_back" && operation != "fold_set";  // a fold set is the map's alone
    const auto& averageSpec = settings.at("function").at("laplace_average");
    const auto d = source.dimension();
    auto f = !ownFunction ? Function{}
        : averageSpec.isNull() ? function(settings.at("function"), *system, stateNames)
        : laplaceFunction(averageSpec, *system, source.samples() ? std::vector<double>(source.values().end() - std::ptrdiff_t(d), source.values().end())
                                                                 : system->initialState());
    const bool external = !f.observable && !f.field && !f.composed && ownFunction;
    if (!external && !f.domain && (!isStateRecord(source) || source.dimension() != system->descriptor().stateDimension))
        throw std::invalid_argument("domain_field evaluates functions of the state; the source holds other coordinates");
    auto domain = f.domain ? *f.domain : external ? c::FunctionDomain::supplied(f.dimension) : c::FunctionDomain::physicalState(source.dimension());
    if (!external && !f.domain) domain.names = stateNames;
    if ((external || f.domain) && operation != "evaluate") throw std::invalid_argument("domain_field " + operation + " needs a function of the state");
    if (f.domain && settings.at("domain").at("lower").isNull())
        throw std::invalid_argument("domain_field complexified needs its domain's lower and upper (Re, Im)");
    const auto g = f.storedGrid ? *f.storedGrid
                 : grid(settings.at("domain"), domain, external || f.domain ? std::vector<double>{} : source.values());

    c::GridFieldSeries series;
    json::Value liftReport;
    auto target = [&]() {
        std::vector<double> image;
        const auto pts = g.points();
        // The image's bounds are needed only when the target's are not given (a history map is costly).
        if (settings.at("target").at("lower").isNull())
        for (std::size_t k = 0; k < g.size(); ++k) {
            try {
                const auto v = map->evaluateReal(pts.data() + k * g.dimension());
                image.insert(image.end(), v.begin(), v.end());
            } catch (const std::exception&) {}
        }
        auto q = c::FunctionDomain::supplied(map->outputDimension());
        q.names = map->outputDimension() == 1 ? std::vector<std::string>{map->descriptor().name} : map->descriptor().outputNames;
        if (q.names.size() != q.dimension) q.names.clear();
        return grid(settings.at("target"), q, image);
    };
    const c::PushForwardOptions options{settings.at("tolerance").number(1e-3),
                                        std::size_t(settings.at("oversampling").number(3))};
    if (operation == "evaluate") {
        series.frames = {evaluate(f, g)};
        series.frameTime = {0};
    } else if (operation == "phase_amplitude") {
        series.frames = {phaseAmplitude(evaluate(f, g), f.rates)};
        series.frameTime = {0};
    } else if (derivative) {
        if (!f.observable && !f.composed) throw std::invalid_argument(operation + " needs a function of the state");
        const bool norm = operation == "gradient_norm";
        auto field = derivativeField(f.observable ? &*f.observable : nullptr, f.composed,
                                     f.observable ? f.observable->outputDimension() : f.outputs, *system, g, norm);
        field.complexValued = !norm && (bool(f.composed) || f.observable->descriptor().complexValued);
        series.frames = {std::move(field)};
        series.frameTime = {0};
    } else if (operation == "koopman_action") {
        if (!f.observable) throw std::invalid_argument("koopman_action needs a function of the state");
        if (configuration.driver.amplitude != 0) throw std::invalid_argument("koopman_action needs the unforced system");
        const double dt = settings.at("time_step").number(0.1);
        const auto steps = std::size_t(settings.at("steps").number(8));
        series.frames = c::koopmanAction(*f.observable, *system, g, dt, steps, settings.at("maximum_step").number(1e-2));
        for (std::size_t k = 0; k <= steps; ++k) series.frameTime.push_back(double(k) * dt);
    } else if (operation == "push_forward") {
        // A function computed on a whole grid (continued, laplace_average, a stored field) is sampled on the
        // refined grid first; a stored field only exists on its own grid.
        series.frames = {f.observable ? c::pushForward(*f.observable, *map, g, target(), options)
                                      : c::pushForward(evaluate(f, f.storedGrid ? g : c::refinedGrid(g, options.oversampling)), *map, target(), options)};
        series.frameTime = {0};
    } else if (operation == "lift") {
        std::optional<std::size_t> height;
        if (!settings.at("height").isNull()) height = std::size_t(settings.at("height").number(0));
        auto lift = liftField(evaluate(f, g), *map, height);
        series.frames = {std::move(lift.field)};
        series.frameTime = {0};
        liftReport = std::move(lift.report);
    } else if (operation == "round_trip") {
        series.frames = {f.observable ? c::roundTripError(*f.observable, *map, g, target(), options)
                                      : c::roundTripError(evaluate(f, g), *map, target(), options)};
        series.frameTime = {0};
    } else if (operation == "fold_set") {
        series.frames = {c::mapVolumeFactor(*map, g)};
        series.frameTime = {0};
    } else if (operation == "pull_back") {
        auto names = map->descriptor().outputNames;
        if (map->outputDimension() == 1) names = {map->descriptor().name};
        const auto G = function(settings.at("function"), *system, names);
        if (!G.observable) throw std::invalid_argument("pull_back needs a function of the map's coordinates");
        series.frames = {c::evaluateOnGrid(c::pullBack(*G.observable, *map), g)};
        series.frameTime = {0};
    } else {
        throw std::invalid_argument("Unknown domain_field operation " + operation);
    }
    if (!settings.at("divide_by").isNull()) {
        if (operation != "evaluate" && !derivative) throw std::invalid_argument("domain_field divide_by applies to evaluate, input_action and gradient_norm");
        divideBy(series, settings.at("divide_by"), f, *system, operation == "gradient_norm");
    }
    auto meta = json::parse(metadata(source, "domain-field", label, "\"operation\":\"" + escaped(operation) + "\""));
    meta.object()["domain_field_settings"] = settings;
    if (!liftReport.isNull()) meta.object()["lift"] = liftReport;
    if (!settings.at("animation").isNull()) meta.object()["animation"] = settings.at("animation");  // frame_seconds, loop, autoplay
    series.metadata = std::move(meta);
    return publishObject(root, source, dynsyslab::core::object_kind::field, "domain-field", c::gridFieldArchive(series));
}

}  // namespace dynsyslab::workflow::postprocess_detail
