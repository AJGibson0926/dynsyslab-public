// figure_dataset operations (FigureDatasetOperations.hpp).
#include "FigureDatasetOperations.hpp"
#include "PostprocessInternal.hpp"

#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/KoopmanModel.hpp>

#include <cmath>
#include <complex>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {

FigureSeries psiSeries(const json::Value& spec, const core::NpzRecord& source, const std::filesystem::path& path) {
    const auto kromPath = spec.at("krom").string();
    if (kromPath.empty()) throw std::invalid_argument("figure_dataset psi needs a krom path");
    const auto model = core::loadKoopmanModel(std::filesystem::u8path(kromPath));
    if (!spec.at("column").isNull() || !spec.at("columns").isNull())
        throw std::invalid_argument("figure_dataset psi reads every column of its array; select modes instead");
    const auto arrayName = spec.at("array").string("values");
    const auto& states = source.at(arrayName);
    const std::size_t columns = states.shape.size() == 2 ? states.shape[1] : 1;
    // Rows are physical states, or the K-ROM's own coordinates (e, xi, ...): a causal-history
    // K-ROM is evaluated only on its coordinates, since its state map needs the history window.
    // "domain": "state" | "coordinates" overrides the choice.
    auto domain = spec.at("domain").string();
    if (domain.empty()) domain = model.requiresExternalCoordinates()
        || (columns == model.coordinateDimension() && columns != model.stateDimension()) ? "coordinates" : "state";
    if (domain != "state" && domain != "coordinates")
        throw std::invalid_argument("figure_dataset psi domain must be state or coordinates");
    const bool onCoordinates = domain == "coordinates";
    if (columns != (onCoordinates ? model.coordinateDimension() : model.stateDimension()))
        throw std::invalid_argument(std::string("figure_dataset psi: the source rows are not ")
            + (onCoordinates ? "coordinates" : "states") + " of the K-ROM");
    std::vector<std::size_t> modes;
    for (const auto& mode : spec.at("modes").array()) modes.push_back(static_cast<std::size_t>(mode.number()));
    if (modes.empty()) for (std::size_t k = 0; k < model.eigenfunctionCount(); ++k) modes.push_back(k);
    const auto part = spec.at("part").string("real");
    if (part != "real" && part != "imag" && part != "abs" && part != "phase")
        throw std::invalid_argument("figure_dataset psi part must be real, imag, abs or phase");
    auto values = states.doubles();
    const auto meta = source.metadataJson().empty() ? json::Value{} : json::parse(source.metadataJson());
    if (!onCoordinates && arrayName == (source.contains("values") ? "values" : "states") && storedInDimensionalUnits(meta))
        values = loadSource(path).values();  // the model's units, in which psi is a function of the state
    const std::size_t rows = values.size() / columns;
    FigureSeries series(modes.size(), std::vector<double>(rows));
    for (std::size_t r = 0; r < rows; ++r) {
        const auto psi = onCoordinates ? model.evaluateCoordinates(values.data() + r * columns)
                                       : model.evaluate(values.data() + r * columns);
        for (std::size_t k = 0; k < modes.size(); ++k) {
            if (modes[k] >= psi.size()) throw std::invalid_argument("figure_dataset psi mode is outside the K-ROM");
            const auto value = psi[modes[k]];
            series[k][r] = part == "real" ? value.real() : part == "imag" ? value.imag()
                         : part == "abs" ? std::abs(value) : std::arg(value);
        }
    }
    return series;
}

void applyOperation(const std::string& operation, const json::Value& spec, FigureSeries& series,
                    const std::function<FigureSeries(const json::Value&)>& seriesOf,
                    const std::function<std::vector<double>(const json::Value&)>& clockOf) {
    if (series.empty() || series.front().empty()) throw std::invalid_argument("figure_dataset: empty series");
    const std::size_t rows = series.front().size();
    if (operation == "column" || operation == "psi") return;
    if (operation == "norm") {
        std::vector<double> norm(rows, 0.0);
        for (const auto& column : series)
            for (std::size_t r = 0; r < rows; ++r) norm[r] += column[r] * column[r];
        for (auto& value : norm) value = std::sqrt(value);
        series = {std::move(norm)};
        return;
    }
    if (operation == "difference") {
        if (spec.at("minus").isNull()) throw std::invalid_argument("figure_dataset difference needs \"minus\"");
        const auto other = seriesOf(spec.at("minus"));
        if (other.front().size() != rows || (other.size() != 1 && other.size() != series.size()))
            throw std::invalid_argument("figure_dataset difference: the two specs differ in shape");
        const auto here = clockOf(spec), there = clockOf(spec.at("minus"));
        if (here.size() == rows && there.size() == rows && rows > 1) {
            const double step = std::abs(here.back() - here.front()) / double(rows - 1);
            for (std::size_t r = 0; r < rows; ++r)
                if (std::abs(here[r] - there[r]) > 1e-6 * step + 1e-12 * std::abs(here[r]))
                    throw std::invalid_argument("figure_dataset difference: the two specs are sampled at different times; "
                                                "put one \"onto\" the other's clock");
        }
        for (std::size_t k = 0; k < series.size(); ++k)
            for (std::size_t r = 0; r < rows; ++r) series[k][r] -= other[other.size() == 1 ? 0 : k][r];
        return;
    }
    if (operation == "diff") {
        if (rows < 2) throw std::invalid_argument("figure_dataset diff needs two rows");
        std::vector<double> step(rows - 1, 1.0);
        if (spec.at("per_time").boolean(false)) {
            const auto clock = clockOf(spec);
            if (clock.size() != rows) throw std::invalid_argument("figure_dataset diff per_time needs a matching clock");
            for (std::size_t r = 0; r + 1 < rows; ++r) step[r] = clock[r + 1] - clock[r];
        }
        for (auto& column : series) {
            std::vector<double> differences(rows - 1);
            for (std::size_t r = 0; r + 1 < rows; ++r) differences[r] = (column[r + 1] - column[r]) / step[r];
            column = std::move(differences);
        }
        return;
    }
    throw std::invalid_argument("figure_dataset: unknown operation '" + operation + "'");
}

}  // namespace dynsyslab::workflow::postprocess_detail
