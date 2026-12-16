// The system catalogue (native/catalog/systems/<id>.json, embedded at build time by
// cmake/EmbedCatalog.cmake): each system's known Koopman eigenfunctions as data. One loader serves
// every system; adding an exact expression is a data change.
//
// A file (schema dynsyslab.system-catalog/v1) holds named references, shared "definitions" (ordered
// [name, expression] pairs) and "eigenfunctions". An entry has an id, title and kind (exact,
// principal, approximate (an eigenfunction to a stated order; loaded only when named) or shell); expressions "psi", "psi_imag", "eigenvalue", "eigenvalue_imag" (for a shell
// entry the eigenvalue is its level map, constant on each level set); optional entry definitions;
// conditions and derivation as text; reference keys; and "requires", the checks that decide where
// it applies: lists of expressions that must be "zero", "positive" or "nonnegative", and "near":
// [expression, tolerance] pairs. A shell entry's generalized eigenfunctions are written out as
// "generalized_eigenfunction" (and "_imag") in the state and the band parameter p; by default
// delta(eigenvalue_imag - p) psi. A principal entry may have a "series": the "equilibrium" (one expression
// per state component), its own "requires" (without it the entry is the linearization), and "coordinates":
// "expressions" of the state, zero at the equilibrium, suited to the basin, such as the square roots of the
// potential and kinetic energy above it, with their own "requires". The series has no order: its linear part
// and the equations define every coefficient.
// "regions" (SpectralRegions.hpp): id, part (point | continuous), function_space, multiplicity, description, pieces
// [{"real": [low, high], "imag": [low, high], "open": [4 booleans]}] whose bounds are expressions or "-inf" / "inf",
// conditions, derivation, references and requires; "label" and "space_label" are the same in TeX for plots. "lattices": id, generators (entry ids), function_space and the same.
// Either may carry "completeness": {"status": "proved" | "open", "statement": the theorem, hypotheses and domain}. A region
// with "orders": [k, ...] is one region per smoothness order k: "<k>" in its id and texts becomes k, and k is defined for
// its bounds (e.g. C^k eigenvalues Re lambda < k lambda_slow; docs/architecture/EIGENFUNCTION_OBJECTS.md).
// Expressions name the system's state, its parameters, its
// dimensionless groups and the driver (driver_amplitude, driver_frequency_hz, driver_phase_radians). "parameter_defaults"
// gives the value of a parameter the system records only when it is set (so adding it changed no existing fingerprint).
#include "DynamicalKnowledgeInternal.hpp"

#include <dynsyslab/core/AnalyticExpression.hpp>
#include <dynsyslab/core/Json.hpp>

#include <cmath>
#include <sstream>
#include <stdexcept>

namespace dynsyslab::core::detail {

const std::map<std::string, std::string>& systemCatalogTexts();  // generated: SystemCatalogData.cpp

// A file's "parameter_defaults" ({name: value}) name parameters that the system records only when they are set, such as the
// pendulum's bias_torque_n_m: absent, an expression reads the default. Read once for every catalogue file.
const std::map<std::string, double>& parameterDefaults(const std::string& identifier) {
    static const auto all = [] {
        std::map<std::string, std::map<std::string, double>> out;
        for (const auto& [id, text] : systemCatalogTexts()) {
            const auto catalog = json::parse(text);
            if (catalog.at("parameter_defaults").isNull()) continue;
            for (const auto& [name, value] : catalog.at("parameter_defaults").object()) out[id][name] = value.number();
        }
        return out;
    }();
    static const std::map<std::string, double> none;
    const auto found = all.find(identifier);
    return found == all.end() ? none : found->second;
}

std::map<std::string, double> catalogConstants(const SystemConfiguration& c) {
    auto out = c.parameters;
    for (const auto& [name, value] : parameterDefaults(c.identifier)) out.emplace(name, value);
    for (const auto& [name, value] : c.dimensionlessGroups) out.emplace(name, value);
    out["driver_amplitude"] = c.driver.amplitude;
    out["driver_frequency_hz"] = c.driver.frequencyHz;
    out["driver_phase_radians"] = c.driver.phaseRadians;
    return out;
}

namespace {

std::string definitionsText(const json::Value& list) {
    std::string out;
    for (const auto& pair : list.array()) {
        const auto& item = pair.array();
        if (item.size() != 2) throw std::invalid_argument("a catalogue definition is [name, expression]");
        out += item[0].string() + " = " + item[1].string() + "; ";
    }
    return out;
}

bool satisfied(const json::Value& requires, const std::string& definitions, const std::vector<std::string>& names,
               const std::map<std::string, double>& constants, const std::string& where) {
    if (requires.isNull()) return true;
    std::vector<double> zero(names.size(), 0.0);
    const auto value = [&](const std::string& text) {
        return AnalyticExpression::parse(definitions + text, names, constants).evaluate(zero.data());
    };
    try {
        for (const auto& e : requires.at("zero").array()) if (value(e.string()) != 0) return false;
        for (const auto& e : requires.at("positive").array()) if (!(value(e.string()) > 0)) return false;
        for (const auto& e : requires.at("nonnegative").array()) if (!(value(e.string()) >= 0)) return false;
        for (const auto& e : requires.at("near").array()) {
            const auto& pair = e.array();
            if (pair.size() != 2) throw std::invalid_argument("a catalogue 'near' check is [expression, tolerance]");
            if (!(std::abs(value(pair[0].string())) <= pair[1].number())) return false;
        }
    } catch (const std::invalid_argument& error) {
        throw std::invalid_argument("catalogue entry " + where + ": " + error.what());
    }
    return true;
}

}  // namespace

std::vector<EigenfunctionEntry> catalogEigenfunctions(const SystemDescriptor& d, const SystemConfiguration& c) {
    const auto& texts = systemCatalogTexts();
    const auto found = texts.find(d.identifier);
    if (found == texts.end() || d.stateNames.empty()) return {};
    const auto catalog = json::parse(found->second);
    if (catalog.at("schema").string() != "dynsyslab.system-catalog/v1" || catalog.at("system").string() != d.identifier)
        throw std::invalid_argument("the catalogue file of " + d.identifier + " is not a dynsyslab.system-catalog/v1 entry for it");
    const auto constants = catalogConstants(c);
    const auto shared = definitionsText(catalog.at("definitions"));
    std::vector<EigenfunctionEntry> out;
    for (const auto& e : catalog.at("eigenfunctions").array()) {
        const auto id = e.at("id").string();
        const auto definitions = shared + (e.at("definitions").isNull() ? std::string() : definitionsText(e.at("definitions")));
        EigenfunctionEntry entry;
        entry.id = id;
        entry.title = e.at("title").string();
        entry.kind = e.at("kind").string("exact");
        const auto text = [&](const char* key) {  // a bare "0" stays bare: the loaders read it as zero
            const auto value = e.at(key).string("0");
            return value == "0" ? value : definitions + value;
        };
        entry.real = text("psi");
        entry.imag = text("psi_imag");
        entry.rate = text("eigenvalue");
        entry.rateImag = text("eigenvalue_imag");
        if (entry.kind == "shell") {  // the explicit family delta(level(x) - p) profile(x), unless stated
            const auto level = e.at("eigenvalue_imag").string("0");
            entry.familyReal = definitions + e.at("generalized_eigenfunction").string("dirac(" + level + " - p)*(" + e.at("psi").string("0") + ")");
            entry.familyImag = definitions + e.at("generalized_eigenfunction_imag").string("dirac(" + level + " - p)*(" + e.at("psi_imag").string("0") + ")");
        }
        entry.conditions = e.at("conditions").string();
        entry.derivation = e.at("derivation").string();
        for (const auto& key : e.at("references").array()) {
            const auto reference = catalog.at("references").at(key.string()).string();
            entry.references.push_back(reference.empty() ? key.string() : reference);
        }
        const auto& series = e.at("series");
        if (!series.isNull() && satisfied(series.at("requires"), shared, d.stateNames, constants, d.identifier + "/" + id)) {
            entry.series = true;
            for (const auto& x : series.at("equilibrium").array()) entry.equilibrium.push_back(definitions + x.string());
            const auto& coordinates = series.at("coordinates");
            if (!coordinates.isNull() && satisfied(coordinates.at("requires"), shared, d.stateNames, constants, d.identifier + "/" + id))
                for (const auto& x : coordinates.at("expressions").array()) entry.coordinates.push_back(definitions + x.string());
            if (entry.equilibrium.size() != d.stateNames.size()
                || (!entry.coordinates.empty() && entry.coordinates.size() != d.stateNames.size()))
                throw std::invalid_argument("catalogue entry " + d.identifier + "/" + id + ": a series needs one equilibrium (and coordinate) expression per state component");
        }
        entry.applicable = satisfied(e.at("requires"), shared, d.stateNames, constants, d.identifier + "/" + id);
        out.push_back(std::move(entry));
    }
    return out;
}

std::vector<SpectralSetEntry> catalogSpectralSets(const SystemDescriptor& d, const SystemConfiguration& c) {
    const auto& texts = systemCatalogTexts();
    const auto found = texts.find(d.identifier);
    if (found == texts.end() || d.stateNames.empty()) return {};
    const auto catalog = json::parse(found->second);
    const auto constants = catalogConstants(c);
    const auto shared = definitionsText(catalog.at("definitions"));
    std::vector<SpectralSetEntry> out;
    for (const char* kind : {"regions", "lattices"})
        for (const auto& e : catalog.at(kind).array()) {
          std::vector<std::string> orders{""};   // one pass; "orders" makes one per smoothness order
          if (const auto& list = e.at("orders"); !list.isNull()) {
              orders.clear();
              for (const auto& k : list.array()) {
                  const auto n = k.number();
                  if (!(n >= 1) || n != std::floor(n)) throw std::invalid_argument("catalogue " + d.identifier + ": orders are integers >= 1");
                  orders.push_back(std::to_string(static_cast<long long>(n)));
              }
          }
          for (const auto& order : orders) {
            const auto text = [&](const char* key) {   // "<k>" becomes the order
                auto out = e.at(key).string();
                for (auto at = out.find("<k>"); !order.empty() && at != std::string::npos; at = out.find("<k>", at + order.size()))
                    out.replace(at, 3, order);
                return out;
            };
            const auto defined = shared + (order.empty() ? std::string() : "k = " + order + "; ");
            SpectralSetEntry s;
            s.id = text("id");
            s.kind = kind[0] == 'r' ? "region" : "lattice";
            s.part = e.at("part").string("point");
            s.functionSpace = text("function_space");
            s.multiplicity = e.at("multiplicity").string();
            s.description = text("description");
            s.label = text("label");
            s.spaceLabel = text("space_label");
            s.conditions = e.at("conditions").string();
            s.derivation = text("derivation");
            if (const auto& c = e.at("completeness"); !c.isNull()) {
                s.completeness = c.at("status").string();
                s.completenessStatement = c.at("statement").string();
                if (s.completeness != "proved" && s.completeness != "open")
                    throw std::invalid_argument("catalogue " + d.identifier + "/" + s.id + ": completeness status is proved or open");
            }
            for (const auto& key : e.at("references").array()) {
                const auto text = catalog.at("references").at(key.string()).string();
                s.references.push_back(text.empty() ? key.string() : text);
            }
            for (const auto& g : e.at("generators").array()) s.generators.push_back(g.string());
            for (const auto& p : e.at("pieces").array()) {
                SpectralSetEntry::Piece piece;
                // null is unbounded on that side; a number or an expression otherwise
                const auto bound = [&](const json::Value& v, const char* unbounded) {
                    if (v.isNull()) return std::string(unbounded);
                    if (std::holds_alternative<double>(v.storage())) { std::ostringstream o; o.precision(17); o << v.number(); return o.str(); }
                    return v.string();
                };
                piece.realLow = defined + bound(p.at("real").array().at(0), "-inf"); piece.realHigh = defined + bound(p.at("real").array().at(1), "inf");
                piece.imagLow = defined + bound(p.at("imag").array().at(0), "-inf"); piece.imagHigh = defined + bound(p.at("imag").array().at(1), "inf");
                if (const auto& open = p.at("open"); !open.isNull())
                    for (int k = 0; k < 4; ++k) piece.open[k] = open.array().at(std::size_t(k)).boolean(true);
                s.pieces.push_back(std::move(piece));
            }
            if (s.id.empty() || (s.kind == "region" && s.pieces.empty()) || (s.kind == "lattice" && s.generators.empty()))
                throw std::invalid_argument("catalogue " + d.identifier + ": a region needs an id and pieces, a lattice an id and generators");
            s.applicable = satisfied(e.at("requires"), shared, d.stateNames, constants, d.identifier + "/" + s.id);
            out.push_back(std::move(s));
          }
        }
    return out;
}

}  // namespace dynsyslab::core::detail

namespace dynsyslab::core {

std::vector<double> catalogEigenfunctionDomain(const std::string& identifier) {
    const auto& texts = detail::systemCatalogTexts();
    const auto found = texts.find(identifier);
    if (found == texts.end()) return {};
    std::vector<double> box;
    try {
        for (const auto& v : json::parse(found->second).at("eigenfunction_domain").array()) box.push_back(v.number());
    } catch (const std::exception&) { return {}; }
    return box.size() == 4 && box[1] > box[0] && box[3] > box[2] ? box : std::vector<double>{};
}

}  // namespace dynsyslab::core
