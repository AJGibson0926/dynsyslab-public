#pragma once

#include <complex>
#include <cstddef>
#include <memory>
#include <vector>

namespace dynsyslab::core {

struct FourierTransform;
class FourierSidecar;  // Fourier.hpp

// Resampling (TimeSeriesOperations.hpp): linear or cubic Hermite; outside the source span an
// error, the end value held, or NaN.
// linear; cubic = Hermite with Catmull-Rom slopes; pchip = monotone piecewise-cubic Hermite
// (Fritsch & Carlson 1980; Fritsch & Butland 1984 slopes); nearest = nearest sample (ties down).
enum class Interpolation { linear, cubic, pchip, nearest };
enum class Extrapolation { error, hold, nan };
struct ResampleOptions {
    Interpolation method{Interpolation::linear};
    Extrapolation outside{Extrapolation::error};
};

// Immutable numerical samples. Owning instances keep their buffers alive;
// view instances add no sample-sized allocation and require their source
// buffers to outlive the TimeSeries.
class TimeSeries {
public:
    // An empty series: no samples and no components.
    TimeSeries() = default;
    // Owns `time` and `values` (row-major sample x component). Empty `time` and `values` give an
    // empty series that keeps `componentCount`.
    TimeSeries(std::vector<double> time, std::vector<double> values,
               std::size_t componentCount);

    [[nodiscard]] static TimeSeries view(
        const std::vector<double>& time, const double* values,
        std::size_t sampleCount, std::size_t componentCount);

    [[nodiscard]] std::size_t sampleCount() const noexcept { return sampleCount_; }
    [[nodiscard]] std::size_t componentCount() const noexcept { return componentCount_; }
    [[nodiscard]] bool uniformTimeSteps() const noexcept { return uniformTimeSteps_; }
    [[nodiscard]] double deltaTime() const;
    [[nodiscard]] const double* timeData() const noexcept { return timeData_; }
    [[nodiscard]] const double* valuesData() const noexcept { return valuesData_; }
    // The owned buffers: times, and values row-major (sample x component). Throw std::logic_error
    // for a `view` series, which owns no buffers.
    [[nodiscard]] const std::vector<double>& timeVector() const;
    [[nodiscard]] const std::vector<double>& valueVector() const;
    [[nodiscard]] double time(std::size_t sample) const;
    [[nodiscard]] double value(std::size_t sample, std::size_t component) const;
    // Fourier analysis, of the whole series or of moving windows, on request (Fourier.hpp).
    [[nodiscard]] FourierSidecar fourier() const;

    // Operations returning new series (TimeSeriesOperations.hpp holds them and the window history).
    [[nodiscard]] TimeSeries crop(std::size_t first, std::size_t count) const;
    [[nodiscard]] TimeSeries cropTime(double start, double stop) const;
    [[nodiscard]] TimeSeries resample(const std::vector<double>& times, ResampleOptions options = {}) const;
    [[nodiscard]] TimeSeries resampleOnto(const TimeSeries& reference, ResampleOptions options = {}) const;
    // WindowHistory(window, shift).apply(*this): one sample per window of `window` samples.
    [[nodiscard]] TimeSeries history(std::size_t window, std::size_t shift = 1) const;

private:
    void initialize(const double* time, const double* values,
                    std::size_t samples, std::size_t components);

    std::shared_ptr<const std::vector<double>> ownedTime_;
    std::shared_ptr<const std::vector<double>> ownedValues_;
    const double* timeData_{};
    const double* valuesData_{};
    std::size_t sampleCount_{};
    std::size_t componentCount_{};
    bool uniformTimeSteps_{};
    double deltaTime_{};
    mutable std::shared_ptr<const FourierTransform> fourierCache_;

    friend class FourierSidecar;
};

}  // namespace dynsyslab::core
