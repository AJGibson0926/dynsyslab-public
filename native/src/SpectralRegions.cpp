#include <dynsyslab/core/SpectralRegions.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using J = json::Value;
constexpr double kInfinity = std::numeric_limits<double>::infinity();

bool inside(double value, double low, double high, bool lowOpen, bool highOpen) {
    return (lowOpen ? value > low : value >= low) && (highOpen ? value < high : value <= high);
}
// JSON has no infinity: an unbounded side is null.
J bound(double v) { return std::isfinite(v) ? J(v) : J(); }
double bound(const J& v, double unbounded) { return v.isNull() ? unbounded : v.number(); }
J strings(const std::vector<std::string>& v) { J::Array out; for (const auto& s : v) out.emplace_back(s); return J(std::move(out)); }
std::vector<std::string> strings(const J& v) { std::vector<std::string> out; for (const auto& s : v.array()) out.push_back(s.string()); return out; }
}  // namespace

bool RegionPiece::contains(std::complex<double> z) const {
    return inside(z.real(), realLow, realHigh, realLowOpen, realHighOpen) && inside(z.imag(), imagLow, imagHigh, imagLowOpen, imagHighOpen);
}

bool SpectralRegion::contains(std::complex<double> z) const {
    for (const auto& p : pieces) if (p.contains(z)) return true;
    return false;
}

std::vector<std::vector<std::size_t>> SpectralLattice::exponents(std::size_t order) const {
    std::vector<std::vector<std::size_t>> out;
    const auto g = generators.size();
    if (!g) return out;
    std::vector<std::size_t> n(g, 0);
    while (true) {   // every n with sum <= order, in lexicographic order
        std::size_t total = 0;
        for (auto v : n) total += v;
        if (total >= 2 && total <= order) out.push_back(n);
        std::size_t i = 0;
        while (i < g) {
            ++n[i];
            std::size_t sum = 0;
            for (auto v : n) sum += v;
            if (sum <= order) break;
            n[i] = 0;
            ++i;
        }
        if (i == g) break;
    }
    return out;
}

J spectralRegionJson(const SpectralRegion& r) {
    J::Array pieces;
    for (const auto& p : r.pieces)
        pieces.emplace_back(J::Object{{"real", J::Array{bound(p.realLow), bound(p.realHigh)}}, {"imag", J::Array{bound(p.imagLow), bound(p.imagHigh)}},
                                      {"open", J::Array{p.realLowOpen, p.realHighOpen, p.imagLowOpen, p.imagHighOpen}}});
    return J::Object{{"name", r.name}, {"part", r.part}, {"function_space", r.functionSpace}, {"multiplicity", r.multiplicity},
                     {"description", r.description}, {"label", r.label}, {"space_label", r.spaceLabel}, {"assumptions", r.assumptions},
                     {"completeness", r.completeness}, {"completeness_statement", r.completenessStatement}, {"references", strings(r.references)}, {"pieces", J(std::move(pieces))}};
}

SpectralRegion spectralRegionFromJson(const J& v) {
    SpectralRegion r;
    r.name = v.at("name").string();
    r.part = v.at("part").string(region_part::point);
    if (r.part != region_part::point && r.part != region_part::continuous) throw std::invalid_argument("a spectral region is point or continuous: " + r.part);
    r.functionSpace = v.at("function_space").string();
    r.multiplicity = v.at("multiplicity").string();
    r.description = v.at("description").string();
    r.label = v.at("label").string();
    r.spaceLabel = v.at("space_label").string();
    r.assumptions = v.at("assumptions").string();
    r.completeness = v.at("completeness").string();
    r.completenessStatement = v.at("completeness_statement").string();
    r.references = strings(v.at("references"));
    for (const auto& p : v.at("pieces").array()) {
        RegionPiece q;
        q.realLow = bound(p.at("real").array().at(0), -kInfinity);
        q.realHigh = bound(p.at("real").array().at(1), kInfinity);
        q.imagLow = bound(p.at("imag").array().at(0), -kInfinity);
        q.imagHigh = bound(p.at("imag").array().at(1), kInfinity);
        if (const auto& open = p.at("open"); !open.isNull()) {
            q.realLowOpen = open.array().at(0).boolean(true); q.realHighOpen = open.array().at(1).boolean(true);
            q.imagLowOpen = open.array().at(2).boolean(true); q.imagHighOpen = open.array().at(3).boolean(true);
        }
        if (!(q.realLow <= q.realHigh) || !(q.imagLow <= q.imagHigh)) throw std::invalid_argument("a region piece needs low <= high");
        r.pieces.push_back(q);
    }
    if (r.name.empty() || r.pieces.empty()) throw std::invalid_argument("a spectral region needs a name and pieces");
    return r;
}

J spectralLatticeJson(const SpectralLattice& l) {
    J::Array g;
    for (const auto id : l.generators) g.emplace_back(double(id));
    return J::Object{{"name", l.name}, {"function_space", l.functionSpace}, {"space_label", l.spaceLabel}, {"assumptions", l.assumptions}, {"references", strings(l.references)},
                     {"completeness", l.completeness}, {"completeness_statement", l.completenessStatement}, {"generators", J(std::move(g))}};
}

SpectralLattice spectralLatticeFromJson(const J& v) {
    SpectralLattice l;
    l.name = v.at("name").string();
    l.functionSpace = v.at("function_space").string();
    l.spaceLabel = v.at("space_label").string();
    l.assumptions = v.at("assumptions").string();
    l.completeness = v.at("completeness").string();
    l.completenessStatement = v.at("completeness_statement").string();
    l.references = strings(v.at("references"));
    for (const auto& g : v.at("generators").array()) l.generators.push_back(std::size_t(g.number()));
    if (l.name.empty() || l.generators.empty()) throw std::invalid_argument("a spectral lattice needs a name and generators");
    return l;
}

}  // namespace dynsyslab::core
