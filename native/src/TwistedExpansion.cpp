// Expansions with a twist factor (TwistedExpansion.hpp).
#include "TwistedExpansion.hpp"

#include <dynsyslab/core/Observable.hpp>

namespace dynsyslab::core::detail {

FunctionExpansion twistedExpansion(const TwistedTerms& t, const std::vector<std::vector<std::complex<double>>>& rows,
                                   const std::vector<bool>& conjugate) {
    const std::size_t n = t.coordinates.size(), m = rows.size();
    const bool twist = !t.twist.empty();
    std::vector<std::string> names;
    for (std::size_t a = 0; a < n; ++a) names.push_back("q" + std::to_string(a + 1));
    auto maps = t.coordinates;
    if (twist) {
        const auto dimension = t.coordinates.front().stateDimension();
        auto E = AnalyticExpression::constant(0, dimension);
        for (const auto& e : t.coordinates) E = E + e * e;
        E = E / t.top;
        auto a = AnalyticExpression::constant(0, dimension), s = a;
        for (std::size_t k = t.twist.size(); k-- > 0;) { a = (a + t.twist[k].real()) * E; s = (s + t.twist[k].imag()) * E; }
        const auto size = a.unary("exp");
        maps.push_back(size * s.unary("cos"));
        maps.push_back(size * s.unary("sin"));
        names.push_back("twist_re");
        names.push_back("twist_im");
    }
    const std::size_t width = maps.size();
    auto scale = t.scale;
    scale.resize(width, 1.0);
    std::vector<DictionaryTerm> terms;
    std::vector<std::vector<std::complex<double>>> out(m);
    for (std::size_t part = 0; part < (twist ? 2u : 1u); ++part)
        for (std::size_t k = 0; k < t.orders.size(); ++k) {
            DictionaryTerm term;
            term.kind = t.kind;
            term.orders = t.orders[k];
            term.orders.resize(width, 0);
            if (twist) term.orders[n + part] = 1;
            term.center.assign(width, 0.0);
            term.scale = scale;
            terms.push_back(std::move(term));
            for (std::size_t j = 0; j < m; ++j)
                out[j].push_back(part ? rows[j][k] * std::complex<double>(0, conjugate[j] ? -1 : 1) : rows[j][k]);
        }
    std::vector<std::complex<double>> coefficients;
    for (const auto& row : out) coefficients.insert(coefficients.end(), row.begin(), row.end());
    return FunctionExpansion(std::make_shared<const ExpansionDictionary>(width, std::move(terms)), std::move(coefficients),
        FunctionDomain::fromStateMap(Observable::fromExpressions({"principal_coordinates", "Coordinates of the principal eigenfunctions",
                                                                  "", "dimensionless", names, false}, maps)));
}

}  // namespace dynsyslab::core::detail
