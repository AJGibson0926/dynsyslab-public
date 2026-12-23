// Period doubling by composition of complex Taylor models (ComplexRenormalization.hpp).
#include <dynsyslab/core/ComplexRenormalization.hpp>

#include <stdexcept>
#include <string>

namespace dynsyslab::core {

ChartedMap restrictToChart(const ChartedMap& F, const PolydiscChart& next) {
    const auto start = chartModels(next, F.x.degree(), F.x.paramDegree());
    const auto w = toChart(F.chart, start[0], start[1]);   // the points of `next` in F's chart coordinates
    return {next, compose(F.x, w[0], w[1]), compose(F.v, w[0], w[1])};
}

ChartedMap squareOnChart(const ChartedMap& F, const PolydiscChart& next) {
    ChartedMap once;
    try { once = restrictToChart(F, next); }
    catch (const std::domain_error& e) { throw std::domain_error(std::string("the next chart is not inside F's chart: ") + e.what()); }
    const auto w = toChart(F.chart, once.x, once.v);        // F(next) in F's chart coordinates
    try { return {next, compose(F.x, w[0], w[1]), compose(F.v, w[0], w[1])}; }
    catch (const std::domain_error& e) { throw std::domain_error(std::string("F(next chart) is not inside F's chart: ") + e.what()); }
}

}  // namespace dynsyslab::core
