#pragma once
// Input maps B_psi of a K-ROM regressed from forced records: constant (Korda & Mezic, Automatica 93, 2018; Kaiser,
// Kutz & Brunton, Mach. Learn.: Sci. Technol. 2, 2021) and bilinear (Surana, Proc. 55th IEEE CDC, 2016).

#include <dynsyslab/core/KoopmanModel.hpp>
#include <dynsyslab/core/Observable.hpp>
#include <dynsyslab/core/TimeSeriesRecord.hpp>

#include <cstddef>
#include <string>
#include <vector>

namespace dynsyslab::core {

struct ControlRegressionDiagnostics {
    std::string method;
    std::size_t samples{};
    std::size_t designColumns{};
    std::size_t rank{};
    double conditionNumber{};
    double rootMeanSquareError{};
    double relativeResidual{};
};

struct ConstantControlFit {
    ConstantControlMap representation;
    ControlRegressionDiagnostics diagnostics;
};

struct BilinearControlFit {
    BilinearControlMap representation;
    ControlRegressionDiagnostics diagnostics;
};

[[nodiscard]] ConstantControlFit fitConstantExactControlMap(
    const KoopmanModel& model, const std::vector<double>& states,
    std::size_t samples, double ridge = 0.0);

[[nodiscard]] BilinearControlFit fitBilinearExactControlMap(
    const KoopmanModel& model, const std::vector<double>& states,
    std::size_t samples, double ridge = 0.0, bool conjugateComplete = false);

// Controlled regressions read states from record.series and inputs from *record.inputs (one row per
// sample, or per interval when record.inputsOnIntervals); a record without inputs has none.
// Between samples a sample-aligned input is held (u_k on [t_k, t_k+1), the default and the only reading of
// an interval input) or runs linearly to u_k+1 (a command evaluated continuously by the solver).
enum class InputBetweenSamples { held, linear };

// Controlled residual over one sample interval: psi_j(h) - exp(lambda_j h) psi_j(0) is the integral of
// exp(lambda_j (h - s)) B_j(psi(s)) u(s). A constant map is exact for held inputs of any length; the bilinear
// map integrates psi_i(s) interpolated between the interval's ends in its own rotating frame.
[[nodiscard]] ConstantControlFit fitConstantControlResidual(
    const KoopmanModel& model, const TimeSeriesRecord& data, double ridge = 0.0);
[[nodiscard]] ConstantControlFit fitConstantControlResidual(
    const KoopmanModel& model, const std::vector<TimeSeriesRecord>& data,
    double ridge = 0.0, const std::vector<InputBetweenSamples>& between = {});

// Korda--Mezic-style regression: hold A and an observable reconstruction C
// fixed, regress the interval-input convolution in discrete time, then convert
// the fitted input matrix back to the continuous generator convention.
[[nodiscard]] ConstantControlFit fitConstantControlMultistepOutput(
    const KoopmanModel& model, const TimeSeriesRecord& data,
    const Observable& observable, const KoopmanModes& reconstruction,
    double ridge = 0.0);
[[nodiscard]] ConstantControlFit fitConstantControlMultistepOutput(
    const KoopmanModel& model, const std::vector<TimeSeriesRecord>& data,
    const Observable& observable, const KoopmanModes& reconstruction,
    double ridge = 0.0, const std::vector<InputBetweenSamples>& between = {});

[[nodiscard]] BilinearControlFit fitBilinearControlResidual(
    const KoopmanModel& model, const TimeSeriesRecord& data,
    double ridge = 0.0, bool conjugateComplete = false);
[[nodiscard]] BilinearControlFit fitBilinearControlResidual(
    const KoopmanModel& model, const std::vector<TimeSeriesRecord>& data,
    double ridge = 0.0, bool conjugateComplete = false,
    const std::vector<InputBetweenSamples>& between = {});

struct ControlMapErrorGrid {
    std::vector<double> axis0;
    std::vector<double> axis1;
    std::vector<double> absoluteError; // axis1 x axis0
    std::vector<double> relativeError;
    std::size_t columns{};
    std::size_t rows{};
    double absoluteMean{};
    double absoluteMaximum{};
    double relativeMean{};
    double relativeMaximum{};
    // Distribution summaries (nearest-rank percentiles over the grid).
    double absoluteMedian{}, absoluteP95{}, relativeMedian{}, relativeP95{};
};

[[nodiscard]] ControlMapErrorGrid evaluateControlMapError2D(
    const KoopmanModel& model, const std::string& approximation,
    double axis0Minimum, double axis0Maximum,
    double axis1Minimum, double axis1Maximum,
    std::size_t columns = 101, std::size_t rows = 101,
    const std::vector<double>& fixedState = {},
    double relativeFloor = 0.0);  // relative error = |B - B_exact| / max(|B_exact|, relativeFloor)

}  // namespace dynsyslab::core
