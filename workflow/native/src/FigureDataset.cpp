// Post-processing method "figure_dataset": a plotting table assembled from existing archives.
//
// Settings: {"inputs":{"run":PATH,...},
//            "arrays":[{"name":"radius","from":"run","array":"values","column":0,
//                       "onto":{"from":"base","array":"time"},"clock":"time","scale":1.0,
//                       "scale_before":1.0 (applied before interpolation; "scale" after),
//                       "offset":0.0 (added after "scale"),
//                       "keep_times":[t,...] (NaN except at the nearest samples, for point markers),
//                       "nan_after_end":false}, ...]}
// "columns":[0,1] keeps a matrix. "onto" interpolates linearly onto another array's clock, with
// the arithmetic of numpy.interp, and "nan_after_end" marks samples past a run's last time.
// "operation" (FigureDatasetOperations.hpp) then derives the array: "column" (default), "norm",
// "difference" (minus another spec), "diff" (successive differences) or "psi" (K-ROM eigenfunctions
// evaluated along the source's rows). scale_before, onto, scale, offset and keep_times apply to the
// columns, or to psi.
// "grid" (viewer/native/src/ComparisonGridPayload.hpp) lays the arrays out as panels, rows of signals
// against columns of time windows or runs; the Viewer then shows the archive as a comparison grid.
#include <dynsyslab/core/LongPath.hpp>
#include "PostprocessInternal.hpp"

#include "FigureDatasetOperations.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/Text.hpp>

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace {

namespace c = dynsyslab::core;

std::vector<double> interpolate(const std::vector<double>& x, const std::vector<double>& xp,
                                const std::vector<double>& fp, bool nanAfterEnd) {
    if (xp.empty() || xp.size() != fp.size()) throw std::invalid_argument("figure_dataset: clock and values differ in length");
    std::vector<double> out(x.size());
    const auto last = xp.size() - 1;
    for (std::size_t k = 0; k < x.size(); ++k) {
        const double value = x[k];
        if (nanAfterEnd && value > xp[last]) { out[k] = std::numeric_limits<double>::quiet_NaN(); continue; }
        if (value < xp[0]) { out[k] = fp[0]; continue; }
        if (value > xp[last]) { out[k] = fp[last]; continue; }
        const auto j = static_cast<std::size_t>(std::upper_bound(xp.begin(), xp.end(), value) - xp.begin()) - 1;
        if (j == last || xp[j] == value) { out[k] = fp[j]; continue; }
        const double slope = (fp[j + 1] - fp[j]) / (xp[j + 1] - xp[j]);
        double result = slope * (value - xp[j]) + fp[j];
        if (std::isnan(result)) {
            result = slope * (value - xp[j + 1]) + fp[j + 1];
            if (std::isnan(result) && fp[j] == fp[j + 1]) result = fp[j];
        }
        out[k] = result;
    }
    return out;
}

// A grid must name arrays of this table, each sampled on its clock, and nonempty windows.
void checkGrid(const json::Value& grid, const c::NpzRecord& table) {
    const auto& columns = grid.at("columns").array();
    const auto& rows = grid.at("rows").array();
    if (columns.empty() || rows.empty()) throw std::invalid_argument("figure_dataset: a grid needs rows and columns");
    const auto share = grid.at("share_y").string("none");
    if (share != "none" && share != "row") throw std::invalid_argument("figure_dataset: grid share_y must be none or row");
    for (const auto& item : columns) {
        const auto array = [&](const std::string& name) -> const c::NpyArray& {
            const auto mapped = item.at("arrays").at(name).string(name);
            if (!table.contains(mapped)) throw std::invalid_argument("figure_dataset: the grid names no array '" + mapped + "'");
            return table.at(mapped);
        };
        if (!item.at("start").isNull() && !item.at("stop").isNull() && !(item.at("stop").number() > item.at("start").number()))
            throw std::invalid_argument("figure_dataset: a grid column's stop must follow its start");
        for (const auto& span : item.at("spans").array())
            if (!(span.at("stop").number() > span.at("start").number()))
                throw std::invalid_argument("figure_dataset: a grid span's stop must follow its start");
        for (const auto& row : rows) {
            if (row.at("curves").array().empty()) throw std::invalid_argument("figure_dataset: a grid row needs curves");
            for (const auto& curve : row.at("curves").array()) {
                const auto samples = array(curve.at("clock").string("time")).shape.at(0);
                const auto series = curve.at("series").string();  // "key", or "xkey,ykey" for a phase curve
                const auto comma = series.find(',');
                const auto check = [&](const std::string& name) {
                    const auto& values = array(name);
                    if (values.shape.size() != 1 || values.shape[0] != samples)
                        throw std::invalid_argument("figure_dataset: grid series '" + name + "' is not one column on its clock");
                };
                if (comma != std::string::npos) check(series.substr(0, comma));
                check(comma == std::string::npos ? series : series.substr(comma + 1));
            }
        }
    }
}

std::vector<double> column(const c::NpyArray& array, std::size_t index) {
    const auto values = array.doubles();
    if (array.shape.size() == 1) {
        if (index) throw std::invalid_argument("figure_dataset: column of a vector");
        return values;
    }
    if (array.shape.size() != 2 || index >= array.shape[1]) throw std::invalid_argument("figure_dataset: column out of range");
    const auto rows = array.shape[0], columns = array.shape[1];
    std::vector<double> out(rows);
    for (std::size_t r = 0; r < rows; ++r) out[r] = values[r * columns + index];
    return out;
}

}  // namespace

std::filesystem::path runFigureDataset(const std::vector<std::filesystem::path>& sources, const json::Value& settings,
                                       const std::filesystem::path& root, const std::string& label) {
    std::map<std::string, c::NpzRecord> inputs;
    std::map<std::string, std::filesystem::path> paths;
    for (const auto& [name, path] : settings.at("inputs").object()) paths[name] = std::filesystem::u8path(path.string());
    if (paths.empty())
        for (std::size_t k = 0; k < sources.size(); ++k) paths[std::to_string(k)] = sources[k];
    for (const auto& [name, path] : paths) inputs.emplace(name, c::readNpz(path));
    const auto record = [&](const json::Value& spec) -> const c::NpzRecord& {
        const auto from = spec.at("from").string();
        if (!inputs.count(from)) throw std::invalid_argument("figure_dataset: unknown input '" + from + "'");
        return inputs.at(from);
    };
    c::NpzRecord out;
    const auto index = [](const json::Value& value) {
        const double v = value.number(0.0);
        if (!(v >= 0) || v != std::floor(v)) throw std::invalid_argument("figure_dataset: columns are numbers from 0");
        return static_cast<std::size_t>(v);
    };
    // The columns one spec selects (or psi), after scale_before, onto, scale, offset and keep_times.
    const auto selected =
        [&](const json::Value& spec) {
            FigureSeries raw;
            if (spec.at("operation").string() == "psi") raw = psiSeries(spec, record(spec), paths.at(spec.at("from").string()));
            else {
                const auto& source = record(spec).at(spec.at("array").string());
                if (spec.at("columns").isNull()) raw.push_back(column(source, index(spec.at("column"))));
                for (const auto& item : spec.at("columns").array()) raw.push_back(column(source, index(item)));
            }
            const bool resample = !spec.at("onto").isNull();
            std::vector<double> clock, sourceClock;
            if (resample) {
                clock = record(spec.at("onto")).at(spec.at("onto").at("array").string()).doubles();
                sourceClock = record(spec).at(spec.at("clock").string("time")).doubles();
            }
            FigureSeries series;
            for (auto& values : raw) {
                if (!spec.at("scale_before").isNull()) for (auto& value : values) value *= spec.at("scale_before").number();
                auto sampled = resample ? interpolate(clock, sourceClock, values, spec.at("nan_after_end").boolean(false))
                                        : std::move(values);
                if (!spec.at("scale").isNull()) for (auto& value : sampled) value *= spec.at("scale").number();
                if (!spec.at("offset").isNull()) for (auto& value : sampled) value += spec.at("offset").number();
                if (!spec.at("keep_times").isNull()) {  // NaN except at the samples nearest the listed times
                    const auto times = resample ? clock : record(spec).at(spec.at("clock").string("time")).doubles();
                    if (times.size() != sampled.size() || times.empty())
                        throw std::invalid_argument("figure_dataset: keep_times needs a clock matching the array");
                    std::vector<double> kept(sampled.size(), std::numeric_limits<double>::quiet_NaN());
                    for (const auto& item : spec.at("keep_times").array()) {
                        const double wanted = item.number();
                        auto at = static_cast<std::size_t>(std::lower_bound(times.begin(), times.end(), wanted) - times.begin());
                        if (at == times.size() || (at > 0 && wanted - times[at - 1] < times[at] - wanted)) --at;
                        kept[at] = sampled[at];
                    }
                    sampled = std::move(kept);
                }
                series.push_back(std::move(sampled));
            }
            return series;
        };
    const auto clockOf = [&](const json::Value& spec) -> std::vector<double> {
        if (!spec.at("onto").isNull()) return record(spec.at("onto")).at(spec.at("onto").at("array").string()).doubles();
        const auto name = spec.at("clock").string("time");
        return record(spec).contains(name) ? record(spec).at(name).doubles() : std::vector<double>{};
    };
    const std::function<FigureSeries(const json::Value&)> seriesOf = [&](const json::Value& spec) {
        auto series = selected(spec);
        applyOperation(spec.at("operation").string("column"), spec, series, seriesOf, clockOf);
        return series;
    };
    for (const auto& spec : settings.at("arrays").array()) {
        const auto name = spec.at("name").string();
        if (name.empty()) throw std::invalid_argument("figure_dataset: every array needs a name");
        const auto operation = spec.at("operation").string("column");
        const auto series = seriesOf(spec);
        const bool matrix = series.size() > 1 || (!spec.at("columns").isNull() && operation != "norm");
        const auto rows = series.front().size();
        if (!matrix) { out.arrays[name] = c::NpyArray::fromDoubles({rows}, series.front()); continue; }
        std::vector<double> joined(rows * series.size());
        for (std::size_t k = 0; k < series.size(); ++k)
            for (std::size_t r = 0; r < rows; ++r) joined[r * series.size() + k] = series[k][r];
        out.arrays[name] = c::NpyArray::fromDoubles({rows, series.size()}, joined);
    }
    if (out.arrays.empty()) throw std::invalid_argument("figure_dataset lists no arrays");
    if (!settings.at("grid").isNull()) {
        checkGrid(settings.at("grid"), out);
        out.arrays["comparison_grid_json"] = c::NpyArray::fromString(json::dump(settings.at("grid")));
    }
    out.arrays["metadata_json"] = c::NpyArray::fromString(json::dump(json::Value(json::Value::Object{
        {"schema", json::Value("dynsyslab.derived/v1")}, {"method", json::Value(stageMethod("figure_dataset"))},
        {"label", json::Value(label)}, {"dataset_settings", settings}})));
    const auto directory = kindFolder(root, dynsyslab::core::object_kind::figure);
    std::filesystem::create_directories(dynsyslab::core::extendedLengthPath(directory));
    const auto path = unusedArchivePath(directory, label + "__" + timestamp());
    stampDataObject(out, dynsyslab::core::object_kind::figure, "figure-dataset", {});
    c::writeNpzAtomicNew(path, out);
    return path;
}

}  // namespace dynsyslab::workflow::postprocess_detail
