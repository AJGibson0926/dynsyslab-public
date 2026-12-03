// The error of a K-ROM's fitted input map against the exact one over a plane of states.
#include <dynsyslab/core/ControlRegression.hpp>
#include <dynsyslab/core/System.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {

ControlMapErrorGrid evaluateControlMapError2D(
    const KoopmanModel& model, const std::string& approximation,
    double axis0Minimum, double axis0Maximum, double axis1Minimum, double axis1Maximum,
    std::size_t columns, std::size_t rows, const std::vector<double>& fixedState, double relativeFloor) {
    if (model.stateDimension() < 2 || columns < 2 || rows < 2
        || !(axis0Minimum < axis0Maximum) || !(axis1Minimum < axis1Maximum))
        throw std::invalid_argument("invalid two-dimensional control-map error grid");
    std::vector<double> state = fixedState;
    if (state.empty()) state = createSystem(model.systemConfiguration())->initialState();
    if (state.size() != model.stateDimension()) throw std::invalid_argument("fixed grid state dimension mismatch");
    ControlMapErrorGrid result; result.columns = columns; result.rows = rows;
    result.axis0.resize(columns); result.axis1.resize(rows);
    result.absoluteError.resize(rows * columns); result.relativeError.resize(rows * columns);
    for (std::size_t column = 0; column < columns; ++column)
        result.axis0[column] = axis0Minimum + (axis0Maximum-axis0Minimum)*column/(columns-1);
    for (std::size_t row = 0; row < rows; ++row)
        result.axis1[row] = axis1Minimum + (axis1Maximum-axis1Minimum)*row/(rows-1);
    double absoluteSum = 0.0, relativeSum = 0.0;
    for (std::size_t row = 0; row < rows; ++row) for (std::size_t column = 0; column < columns; ++column) {
        state[0] = result.axis0[column]; state[1] = result.axis1[row];
        const auto exact = model.controlMap(state.data(), "exact");
        const auto fitted = model.controlMap(state.data(), approximation);
        double exactNorm = 0.0, errorNorm = 0.0;
        for (std::size_t index = 0; index < exact.size(); ++index) {
            exactNorm += std::norm(exact[index]); errorNorm += std::norm(fitted[index] - exact[index]);
        }
        const double absolute = std::sqrt(errorNorm);
        const double relative = absolute / std::max({std::sqrt(exactNorm), relativeFloor,
                                                     std::numeric_limits<double>::min()});
        const auto at = row * columns + column; result.absoluteError[at] = absolute;
        result.relativeError[at] = relative; absoluteSum += absolute; relativeSum += relative;
        result.absoluteMaximum = std::max(result.absoluteMaximum, absolute);
        result.relativeMaximum = std::max(result.relativeMaximum, relative);
    }
    result.absoluteMean = absoluteSum / (rows * columns);
    result.relativeMean = relativeSum / (rows * columns);
    const auto percentile = [](std::vector<double> values, double q) {
        std::sort(values.begin(), values.end());
        const auto rank = static_cast<std::size_t>(std::ceil(q * double(values.size())));
        return values[std::min(values.size() - 1, rank ? rank - 1 : 0)];
    };
    result.absoluteMedian = percentile(result.absoluteError, 0.5);
    result.absoluteP95 = percentile(result.absoluteError, 0.95);
    result.relativeMedian = percentile(result.relativeError, 0.5);
    result.relativeP95 = percentile(result.relativeError, 0.95);
    return result;
}

}  // namespace dynsyslab::core
