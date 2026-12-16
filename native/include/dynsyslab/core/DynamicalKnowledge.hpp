#pragma once
#include <functional>
#include <string>
#include <vector>
namespace dynsyslab::core {
// Bibliographic information is advisory; adding a paper never installs executable guides.
struct ResearchPaper {
    std::string id, title, venue, doi;
    int year{};
    std::vector<std::string> authors, urls, topics, relatedFactIds;
    std::string findings, applicability, coordinates, verification, notes;
};
struct DynamicalFact {
    std::string id, title, kind, statement, formula, conditions, coordinates;
    std::vector<std::string> references;
    bool applicable{};
    std::string applicabilityReason;
    std::string evidence{"researched relation; verify against configured equations"};
};
// A hand-derived eigenfunction of the configured system, kept as text so that systems carry their
// own eigenfunctions without depending on the Koopman libraries. Expressions use the state names and
// the parameter names; the eigenvalue is the continuous-time rate lambda with psi(x(t)) =
// exp(lambda t) psi(x(0)). kind "exact" holds on the stated region; "principal" is the linearization
// w^T (x - x*) of a principal eigenfunction at an equilibrium (accurate near x* only), or its power
// series there when the entry has one; "shell" is
// a phase whose rate text uses the state through an invariant (e.g. i n Omega(H)): the profile of
// generalized eigenfunctions on a spectral band, not an eigenfunction (libraryBands).
// Expressions may use atan2 and the elliptic integrals (AnalyticExpressionText.cpp).
// Loaded by libraryEigenfunctions (KnownEigenfunctions.hpp) as Eigenfunction objects, shell entries
// by libraryBands as spectral bands.
struct EigenfunctionEntry {
    std::string id, title, kind{"exact"};
    std::string real, imag{"0"};               // psi(x) = real + i imag
    std::string rate, rateImag{"0"};           // lambda = rate + i rateImag
    std::string conditions, derivation;
    std::vector<std::string> references;
    bool applicable{true};                     // false when the configuration violates `conditions`
    // A shell entry's generalized eigenfunctions written out, in the state and the band parameter p:
    // psi_p(x) = delta(level(x) - p) profile(x) unless the catalogue states another form.
    std::string familyReal, familyImag;
    // A principal entry with `series` is the power series at `equilibrium` (one expression per state
    // component): its linear part `real`, `imag` and grad(psi) . f = lambda psi define every coefficient,
    // which the library computes from the configured equations (EquilibriumSeries.hpp) to the order a
    // load asks for or needs; the entry itself is not truncated. `coordinates`
    // are coordinates of the state suited to the basin, when known: the library then gives the continued form
    // (principalContinuation) when the entries asked for share the equilibrium.
    bool series{};
    std::vector<std::string> equilibrium, coordinates;
};
// A set of the spectrum that is not finitely many pairs (SpectralRegions.hpp), as text: a "region" (pieces of rectangles
// in the continuous rate, each bound an expression, "-inf" or "inf") or a "lattice" of library entries (`generators`).
struct SpectralSetEntry {
    std::string id, kind{"region"}, part{"point"}, functionSpace, multiplicity, description, conditions, derivation, label, spaceLabel;
    std::vector<std::string> references, generators;
    struct Piece { std::string realLow, realHigh, imagLow, imagHigh; bool open[4]{true, true, true, true}; };
    std::vector<Piece> pieces;
    // "proved": the set holds every eigenfunction of its function space on its domain; "open": not known. Empty: not stated.
    std::string completeness, completenessStatement;
    bool applicable{true};
};
struct EquilibriumGuide {
    std::string factId;
    std::vector<double> state;
};
struct InvariantGuide {
    std::string factId, label;
    std::function<double(const std::vector<double> &)> value;
};
struct DynamicalKnowledge {
    std::string schema{"dynsyslab.dynamical-knowledge/v1"}, version{"1"},
        researchStatus{"not_reviewed"};
    std::vector<DynamicalFact> facts;
    std::vector<ResearchPaper> papers;
    // Suggestions only. The sidecar always checks f(x)=0 and classifies the actual Jacobian.
    std::function<std::vector<EquilibriumGuide>(const std::vector<double> &lower,
                                                const std::vector<double> &upper)>
        equilibriumGuides;
    std::vector<InvariantGuide> invariantGuides;
    std::vector<EigenfunctionEntry> eigenfunctions;
    std::vector<SpectralSetEntry> spectralSets;
};
// The state box {x0, x1, y0, y1} in which the catalogue draws this system's eigenfunctions ("eigenfunction_domain" in
// native/catalog/systems/<id>.json); empty when it names none.
std::vector<double> catalogEigenfunctionDomain(const std::string& identifier);
} // namespace dynsyslab::core
