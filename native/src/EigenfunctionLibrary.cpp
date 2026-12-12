// Loads a system's hand-derived eigenfunctions (DynamicalKnowledge::eigenfunctions) as Eigenfunction
// objects (or as their shared expansion plus spectrum) and checks them against the equations.
#include <dynsyslab/core/KnownEigenfunctions.hpp>
#include <dynsyslab/core/EquilibriumSeries.hpp>
#include "DynamicalKnowledgeInternal.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {

namespace {

// The applicable entries named by `ids` (all of `kind` "shell" or all others, per `shells`), in that order;
// by default every applicable entry of that sort.
std::vector<const EigenfunctionEntry*> chosenEntries(const ODESystem& system, const DynamicalKnowledge& knowledge,
                                                     const std::vector<std::string>& ids, bool shells) {
    std::vector<const EigenfunctionEntry*> chosen;
    for (const auto& id : ids) {
        const auto found = std::find_if(knowledge.eigenfunctions.begin(), knowledge.eigenfunctions.end(),
                                        [&](const EigenfunctionEntry& e) { return e.id == id; });
        if (found == knowledge.eigenfunctions.end())
            throw std::invalid_argument(system.descriptor().identifier + " has no library eigenfunction " + id);
        if (!found->applicable)
            throw std::invalid_argument("library eigenfunction " + id + " does not apply here: " + found->conditions);
        if ((found->kind == "shell") == shells) chosen.push_back(&*found);
    }
    if (ids.empty())   // approximate entries only when named, so that a default load holds exact functions alone
        for (const auto& e : knowledge.eigenfunctions)
            if (e.applicable && (e.kind == "shell") == shells && e.kind != "approximate") chosen.push_back(&e);
    return chosen;
}

FunctionDomain stateDomain(const ODESystem& system) {
    auto domain = FunctionDomain::physicalState(system.descriptor().stateNames.size());
    domain.names = system.descriptor().stateNames;
    return domain;
}

// One complex function per pair of real expressions (real, imaginary), on one shared dictionary.
FunctionExpansion complexExpansion(const std::vector<AnalyticExpression>& parts, const FunctionDomain& domain,
                                   std::vector<std::string> outputs) {
    const auto split = FunctionExpansion::fromExpressions(parts, domain);
    const std::size_t K = split.dictionary().size(), m = parts.size() / 2;
    std::vector<std::complex<double>> c(m * K);
    for (std::size_t j = 0; j < m; ++j)
        for (std::size_t k = 0; k < K; ++k)
            c[j * K + k] = split.coefficients()[2 * j * K + k] + std::complex<double>(0, 1) * split.coefficients()[(2 * j + 1) * K + k];
    return FunctionExpansion(split.dictionaryHandle(), std::move(c), domain, std::move(outputs));
}

std::vector<double> evaluated(const std::vector<std::string>& texts, const ODESystem& system) {
    const auto& names = system.descriptor().stateNames;
    const auto parameters = detail::catalogConstants(system.configuration());
    const std::vector<double> at(names.size(), 0.0);
    std::vector<double> out;
    for (const auto& text : texts) out.push_back(AnalyticExpression::parse(text, names, parameters).evaluate(at.data()));
    return out;
}

// A principal entry's point, its mode (the linear part the entry states) and the equations.
struct SeriesEntry {
    std::vector<AnalyticExpression> field;
    std::vector<double> point;
    LinearModes mode;
};
SeriesEntry seriesEntry(const ODESystem& system, const EigenfunctionEntry& entry, std::complex<double> rate) {
    const auto& names = system.descriptor().stateNames;
    const auto parameters = detail::catalogConstants(system.configuration());
    const auto field = system.driftExpressions();
    if (field.empty()) throw std::invalid_argument("library series " + entry.id + ": the system does not give its equations as expressions");
    const auto point = equilibriumNear(field, evaluated(entry.equilibrium, system));
    const auto re = AnalyticExpression::parse(entry.real, names, parameters), im = AnalyticExpression::parse(entry.imag, names, parameters);
    LinearModes mode{{rate}, {}};
    for (std::size_t i = 0; i < names.size(); ++i)
        mode.gradients.emplace_back(re.derivative(i).evaluate(point.data()), im.derivative(i).evaluate(point.data()));
    return {field, point, std::move(mode)};
}

// The power series of a principal entry, to `order`.
FunctionExpansion seriesExpansion(const ODESystem& system, const EigenfunctionEntry& entry, std::complex<double> rate, std::size_t order) {
    const auto s = seriesEntry(system, entry, rate);
    return principalSeries(s.field, s.point, s.mode, order);
}

// A catalogue bound: an expression, or "inf" / "-inf" after the shared definitions.
double bound(const std::string& text, const ODESystem& system) {
    const auto cut = text.rfind(';');
    auto tail = text.substr(cut == std::string::npos ? 0 : cut + 1);
    tail.erase(0, tail.find_first_not_of(' '));
    if (tail == "inf") return INFINITY;
    if (tail == "-inf") return -INFINITY;
    return evaluated({text}, system).front();
}

// The applicable regions, and the lattices whose generators are among `loaded` (entry ids by position).
void addSpectralSets(const ODESystem& system, const std::vector<std::string>& loaded, Spectrum& spectrum) {
    for (const auto& s : system.dynamicalKnowledge().spectralSets) {
        if (!s.applicable) continue;
        const auto text = [&] { std::string out = s.conditions; if (!s.derivation.empty()) out += (out.empty() ? "" : " ") + s.derivation; return out; }();
        if (s.kind == "region") {
            SpectralRegion r;
            r.name = s.id; r.part = s.part; r.functionSpace = s.functionSpace; r.multiplicity = s.multiplicity;
            r.description = s.description; r.label = s.label; r.spaceLabel = s.spaceLabel; r.assumptions = text; r.references = s.references;
            r.completeness = s.completeness; r.completenessStatement = s.completenessStatement;
            for (const auto& p : s.pieces) {
                RegionPiece q{bound(p.realLow, system), bound(p.realHigh, system), bound(p.imagLow, system), bound(p.imagHigh, system),
                              p.open[0], p.open[1], p.open[2], p.open[3]};
                if (std::isnan(q.realLow) || std::isnan(q.realHigh) || std::isnan(q.imagLow) || std::isnan(q.imagHigh))
                    throw std::invalid_argument("library region " + s.id + " has an undefined bound here");
                r.pieces.push_back(q);
            }
            spectrum.addRegion(std::move(r));
            continue;
        }
        SpectralLattice l;
        l.name = s.id; l.functionSpace = s.functionSpace; l.spaceLabel = s.spaceLabel; l.assumptions = text; l.references = s.references;
        l.completeness = s.completeness; l.completenessStatement = s.completenessStatement;
        for (const auto& g : s.generators) {
            const auto at = std::find(loaded.begin(), loaded.end(), g);
            if (at == loaded.end()) { l.generators.clear(); break; }
            l.generators.push_back(spectrum.modeId(std::size_t(at - loaded.begin())));
        }
        if (!l.generators.empty()) spectrum.addLattice(std::move(l));
    }
}

// The resummed form exp(h(E)) P(q) of entries that share an equilibrium and its coordinates; nullopt when they do not.
std::optional<FunctionExpansion> continuedExpansion(const ODESystem& system, const std::vector<const EigenfunctionEntry*>& chosen,
                                                    const std::vector<std::complex<double>>& rates, std::size_t order) {
    const auto& first = *chosen.front();
    if (!first.series || first.coordinates.size() != 2 || system.descriptor().stateNames.size() != 2) return std::nullopt;
    for (const auto* e : chosen)
        if (!e->series || e->equilibrium != first.equilibrium || e->coordinates != first.coordinates) return std::nullopt;
    LinearModes modes;
    SeriesEntry base;
    for (std::size_t j = 0; j < chosen.size(); ++j) {
        auto s = seriesEntry(system, *chosen[j], rates[j]);
        modes.eigenvalues.push_back(rates[j]);
        modes.gradients.insert(modes.gradients.end(), s.mode.gradients.begin(), s.mode.gradients.end());
        if (!j) base = std::move(s);
    }
    if (rates.front().imag() == 0) return std::nullopt;
    std::vector<AnalyticExpression> coordinates;
    for (const auto& text : first.coordinates)
        coordinates.push_back(AnalyticExpression::parse(text, system.descriptor().stateNames, detail::catalogConstants(system.configuration())));
    return principalContinuation(base.field, base.point, modes, coordinates, order);
}

}  // namespace

std::vector<LibraryEquilibrium> libraryEquilibria(const ODESystem& system) {
    const auto parameters = detail::catalogConstants(system.configuration());
    std::vector<LibraryEquilibrium> out;
    for (const auto& e : system.dynamicalKnowledge().eigenfunctions) {
        if (!e.applicable || !e.series) continue;
        LibraryEquilibrium found{evaluated(e.equilibrium, system), {}};
        for (const auto& text : e.coordinates)
            found.coordinates.push_back(AnalyticExpression::parse(text, system.descriptor().stateNames, parameters));
        if (std::none_of(out.begin(), out.end(), [&](const LibraryEquilibrium& o) { return o.point == found.point; }))
            out.push_back(std::move(found));
    }
    return out;
}

std::vector<SpectralBand> libraryBands(const ODESystem& system, const std::vector<std::string>& ids,
                                       const std::vector<double>& grid) {
    const auto knowledge = system.dynamicalKnowledge();
    const auto& names = system.descriptor().stateNames;
    const auto parameters = detail::catalogConstants(system.configuration());  // parameters, groups, driver
    const auto domain = stateDomain(system);
    std::vector<SpectralBand> out;
    for (const auto* e : chosenEntries(system, knowledge, ids, true)) {
        // psi_p = delta(level(x) - p) e^{i n phi(x)} with level(x) = n Omega(H(x)), the frequency on the shell
        // through x: a conservative entry's eigenvalue is i level(x) (Mezic 2020, section 11).
        if (e->rate != "0")
            throw std::invalid_argument("library shell entry " + e->id + " has a nonzero growth rate; its band is not on the imaginary axis");
        SpectralBand band;
        band.name = e->id;
        band.support = band_support::imaginaryAxis;
        band.method = "system-library";
        band.assumptions = e->conditions;
        for (const auto& reference : e->references) band.assumptions += (band.assumptions.empty() ? "" : "; ") + reference;
        band.grid = grid;
        band.eigenfunctions.functions = std::make_shared<const FunctionExpansion>(complexExpansion(
            {AnalyticExpression::parse(e->real, names, parameters), AnalyticExpression::parse(e->imag, names, parameters)},
            domain, {e->id}));
        if (!e->familyReal.empty()) {  // psi_p(x) written out on (state, p)
            FunctionDomain both;
            both.dimension = names.size() + 1;
            both.names = names;
            both.names.push_back("p");
            band.eigenfunctions.family = std::make_shared<const FunctionExpansion>(complexExpansion(
                {AnalyticExpression::parse(e->familyReal, both.names, parameters), AnalyticExpression::parse(e->familyImag, both.names, parameters)},
                both, {e->id + "_family"}));
        }
        band.eigenfunctions.level = std::make_shared<const FunctionExpansion>(FunctionExpansion::fromExpressions(
            {AnalyticExpression::parse(e->rateImag, names, parameters)}, domain, {e->id + "_frequency"}));
        out.push_back(std::move(band));
    }
    return out;
}

namespace {
EigenfunctionFitResult bankAtOrder(const ODESystem& system, const std::vector<std::string>& ids, std::size_t order);
}

EigenfunctionFitResult libraryEigenfunctionBank(const ODESystem& system, const std::vector<std::string>& ids, const LibrarySeriesOptions& options) {
    const auto& entries = system.dynamicalKnowledge().eigenfunctions;
    const bool anySeries = std::any_of(entries.begin(), entries.end(), [&](const EigenfunctionEntry& e) {
        return e.applicable && e.series && e.kind != "shell" && (ids.empty() || std::find(ids.begin(), ids.end(), e.id) != ids.end()); });
    const auto n = system.descriptor().stateDimension;
    if (!options.states.empty() && options.states.size() % n) throw std::invalid_argument("library series: states are rows of the state");
    // The relative generator residual of each pair on the states (Eigenpair.hpp).
    const auto residuals = [&](const EigenfunctionFitResult& bank) {
        const auto shared = std::make_shared<const FunctionExpansion>(bank.functions);
        std::vector<Eigenfunction> psi;
        for (std::size_t j = 0; j < shared->outputCount(); ++j)
            psi.push_back(Eigenfunction::fromRepresentation({shared->outputNames()[j], shared->outputNames()[j]}, shared, j, bank.spectrum.eigenvalue(j)));
        return eigenfunctionGeneratorResidual(system, psi, options.states);
    };
    const auto finish = [&](EigenfunctionFitResult bank, std::size_t order) {
        if (!options.states.empty()) bank.spectrum.setResiduals(residuals(bank), "max |grad psi . f - lambda psi| / max |psi|", "the source's states");
        bank.diagnostics.directFitCount = order;
        return bank;
    };
    if (!anySeries) return finish(bankAtOrder(system, ids, 0), 0);
    if (options.order || options.states.empty()) {
        const auto order = options.order ? options.order : std::size_t(30);
        return finish(bankAtOrder(system, ids, order), order);
    }
    std::optional<EigenfunctionFitResult> last;
    std::size_t order = 10;
    for (; ; order += 10) {
        order = std::min(order, std::max<std::size_t>(options.maximumOrder, 2));
        last = bankAtOrder(system, ids, order);
        const auto r = residuals(*last);
        if (*std::max_element(r.begin(), r.end()) <= options.tolerance || order >= options.maximumOrder) break;
    }
    return finish(std::move(*last), order);
}

LibraryPrincipalSeries libraryPrincipalSeries(const ODESystem& system, const std::string& id, std::size_t order) {
    const auto knowledge = system.dynamicalKnowledge();
    const auto chosen = chosenEntries(system, knowledge, {id}, false);
    if (chosen.empty() || !chosen.front()->series)
        throw std::invalid_argument("library eigenfunction " + id + " is not a principal entry with a power series");
    const auto& names = system.descriptor().stateNames;
    const auto parameters = detail::catalogConstants(system.configuration());
    const std::vector<double> at(names.size(), 0.0);
    const std::complex<double> rate(AnalyticExpression::parse(chosen.front()->rate, names, parameters).evaluate(at.data()),
                                    AnalyticExpression::parse(chosen.front()->rateImag, names, parameters).evaluate(at.data()));
    const auto s = seriesEntry(system, *chosen.front(), rate);
    return {s.field, s.point, rate, principalSeries(s.field, s.point, s.mode, order)};
}

namespace {
EigenfunctionFitResult bankAtOrder(const ODESystem& system, const std::vector<std::string>& ids, std::size_t order) {
    const auto knowledge = system.dynamicalKnowledge();
    const auto& names = system.descriptor().stateNames;
    const auto parameters = detail::catalogConstants(system.configuration());  // parameters, groups, driver
    const auto chosen = chosenEntries(system, knowledge, ids, false);
    if (chosen.empty())
        throw std::invalid_argument(system.descriptor().identifier + " has no applicable library eigenfunctions with constant eigenvalues"
                                    " (shell entries are generalized eigenfunctions on spectral bands)");
    const auto domain = stateDomain(system);
    std::vector<AnalyticExpression> parts;
    std::vector<std::complex<double>> rates;
    std::vector<std::string> outputs;
    const std::vector<double> at(names.size(), 0.0);
    for (const auto* e : chosen) {
        parts.push_back(AnalyticExpression::parse(e->real, names, parameters));
        parts.push_back(AnalyticExpression::parse(e->imag, names, parameters));
        rates.emplace_back(AnalyticExpression::parse(e->rate, names, parameters).evaluate(at.data()),
                           AnalyticExpression::parse(e->rateImag, names, parameters).evaluate(at.data()));
        if (!std::isfinite(rates.back().real()) || !std::isfinite(rates.back().imag()))
            throw std::invalid_argument("library eigenvalue of " + e->id + " is not finite here (outside its region?)");
        outputs.push_back(e->id);
    }
    EigenfunctionFitDiagnostics provenance;
    provenance.algorithm = "system-library";
    // The atomic part, and the shell entries requested (or all, by default) as spectral bands.
    auto spectrum = Spectrum::fromContinuousRates(std::move(rates));
    for (auto& band : libraryBands(system, ids)) spectrum.addBand(std::move(band));
    addSpectralSets(system, outputs, spectrum);
    if (const auto continued = order ? continuedExpansion(system, chosen, spectrum.continuousRates(), order) : std::nullopt)
        return {FunctionExpansion(continued->dictionaryHandle(), continued->coefficients(), continued->coordinates(), std::move(outputs)),
                std::move(spectrum), std::move(provenance)};
    auto functions = complexExpansion(parts, domain, outputs);
    // A series replaces the linear part it extends; modes of one equilibrium share one monomial table.
    std::vector<std::optional<FunctionExpansion>> series(chosen.size());
    bool table = true;
    for (std::size_t j = 0; j < chosen.size(); ++j) {
        if (chosen[j]->series && order) series[j] = seriesExpansion(system, *chosen[j], spectrum.continuousRates()[j], order);
        table = table && series[j] && series[j]->monomialTable().exponents == series[0]->monomialTable().exponents
             && series[j]->monomialTable().center == series[0]->monomialTable().center;
    }
    auto dictionary = table ? series[0]->dictionaryHandle() : functions.dictionaryHandle();
    if (!table)
        for (const auto& f : series) if (f) dictionary = mergeDictionaries(*dictionary, f->dictionary());
    if (!table && dictionary != functions.dictionaryHandle()) functions = functions.inDictionary(dictionary);
    auto rows = table ? std::vector<std::complex<double>>(chosen.size() * dictionary->size()) : functions.coefficients();
    for (std::size_t j = 0; j < chosen.size(); ++j) {
        if (!series[j]) continue;
        const auto row = series[j]->inDictionary(dictionary).coefficients();
        std::copy(row.begin(), row.end(), rows.begin() + std::ptrdiff_t(j * dictionary->size()));
    }
    functions = FunctionExpansion(dictionary, std::move(rows), domain, std::move(outputs));
    return {std::move(functions), std::move(spectrum), std::move(provenance)};
}
}  // namespace

std::vector<Eigenfunction> libraryEigenfunctions(const ODESystem& system, const std::vector<std::string>& ids) {
    for (const auto& id : ids)
        for (const auto& e : system.dynamicalKnowledge().eigenfunctions)
            if (e.id == id && e.kind == "shell")
                throw std::invalid_argument("library entry " + id + " is a generalized eigenfunction on a spectral band; load it with libraryBands");
    const auto bank = libraryEigenfunctionBank(system, ids);
    const auto shared = std::make_shared<const FunctionExpansion>(bank.functions);
    std::vector<Eigenfunction> out;
    for (std::size_t j = 0; j < shared->outputCount(); ++j) {
        const auto& id = shared->outputNames()[j];
        out.push_back(Eigenfunction::fromRepresentation({id, id}, shared, j, bank.spectrum.eigenvalue(j)));
    }
    return out;
}

std::vector<double> eigenfunctionGeneratorResidual(const ODESystem& system, const std::vector<Eigenfunction>& psi,
                                                   const std::vector<double>& states) {
    const std::size_t n = system.descriptor().stateDimension, m = psi.size();
    for (const auto& e : psi)
        if (e.stateDimension() != n) throw std::invalid_argument("generator residual needs eigenfunctions of the physical state");
    if (states.empty() || states.size() % n) throw std::invalid_argument("residual states must be rows of the physical state");
    std::vector<double> worst(m, 0.0), scale(m, 0.0), f(n);
    for (std::size_t s = 0; s < states.size() / n; ++s) {
        const double* x = states.data() + s * n;
        system.rhs(0.0, x, f.data());
        for (std::size_t j = 0; j < m; ++j) {
            const auto J = psi[j].jacobian(x);
            const auto v = psi[j].evaluate(x).front();
            std::complex<double> lie{};
            for (std::size_t i = 0; i < n; ++i) lie += J[i] * f[i];
            worst[j] = std::max(worst[j], std::abs(lie - psi[j].eigenvalue().continuous * v));
            scale[j] = std::max(scale[j], std::abs(v));
        }
    }
    for (std::size_t j = 0; j < m; ++j) worst[j] /= std::max(scale[j], 1e-300);
    return worst;
}

}  // namespace dynsyslab::core
