#include <dynsyslab/core/Fourier.hpp>
#include <dynsyslab/core/DiscreteFourier.hpp>
#include <dynsyslab/core/TimeSeriesOperations.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace dynsyslab::core {
namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;
constexpr std::array<std::pair<const char*, FourierWindow>, 5> kWindows{{{"rectangular", FourierWindow::rectangular},
    {"hann", FourierWindow::hann}, {"hamming", FourierWindow::hamming}, {"blackman", FourierWindow::blackman},
    {"gaussian", FourierWindow::gaussian}}};
constexpr std::size_t kMaximumCoefficients = std::size_t(1) << 26;  // 1 GiB

// The options with their defaults filled in, checked against the series.
FourierOptions resolved(FourierOptions o, const TimeSeries& source) {
    const auto samples = source.sampleCount();
    if (samples < 2 || !source.uniformTimeSteps())
        throw std::invalid_argument("Fourier analysis requires at least two uniformly spaced samples (resample the series)");
    const bool whole = o.windowLength == 0;
    if (whole) o.windowLength = samples;
    if (o.windowLength < 2 || o.windowLength > samples)
        throw std::invalid_argument("a Fourier window needs 2 to " + std::to_string(samples) + " samples");
    if (whole) o.hop = 0;
    else if (!o.hop) o.hop = std::max<std::size_t>(1, o.windowLength / 4);
    if (!o.fftLength) o.fftLength = o.windowLength;
    if (o.fftLength < o.windowLength) throw std::invalid_argument("the Fourier length cannot be shorter than the window");
    return o;
}

std::shared_ptr<const FourierTransform> compute(const TimeSeries& source, const FourierOptions& o) {
    auto out = std::make_shared<FourierTransform>();
    auto& r = *out;
    const std::size_t length = o.windowLength, n = o.fftLength, components = source.componentCount();
    r.options = o;
    r.frameCount = o.hop ? WindowHistory(length, o.hop).windowCount(source.sampleCount()) : 1;
    r.binCount = o.oneSided ? n / 2 + 1 : n;
    r.componentCount = components;
    r.sourceSampleCount = source.sampleCount();
    r.startTime = source.time(0);
    r.deltaTime = source.deltaTime();
    if (r.frameCount > 1 && r.frameCount > kMaximumCoefficients / r.binCount / components)
        throw std::invalid_argument("this windowed Fourier transform is too large; use a larger hop or a shorter window");
    for (std::size_t bin = 0; bin < r.binCount; ++bin) {
        const double signedBin = !o.oneSided && bin > n / 2 ? double(bin) - double(n) : double(bin);
        r.frequencies.push_back(signedBin / (double(n) * r.deltaTime));
    }
    r.weights = fourierWindowValues(o.window, length);
    const double sum = std::accumulate(r.weights.begin(), r.weights.end(), 0.0);
    if (!(sum > 1e-12 * double(length))) throw std::invalid_argument("the Fourier window is zero at this length");
    r.coefficients.resize(r.frameCount * r.binCount * components);
    r.means.assign(r.frameCount * components, 0.0);
    std::vector<std::complex<double>> input(n);
    for (std::size_t frame = 0; frame < r.frameCount; ++frame) {
        const auto start = frame * o.hop;
        r.starts.push_back(start);
        r.times.push_back(source.time(start) + 0.5 * double(length - 1) * r.deltaTime);
        for (std::size_t c = 0; c < components; ++c) {
            double mean = 0.0;
            for (std::size_t k = 0; k < length; ++k) {
                const double value = source.value(start + k, c);
                if (!std::isfinite(value)) throw std::invalid_argument("Fourier analysis requires finite samples");
                mean += value;
            }
            mean = o.removeMean ? mean / double(length) : 0.0;
            r.means[frame * components + c] = mean;
            for (std::size_t k = 0; k < n; ++k)
                input[k] = k < length ? (source.value(start + k, c) - mean) * r.weights[k] : 0.0;
            const auto transformed = discreteFourierTransform(input);
            for (std::size_t bin = 0; bin < r.binCount; ++bin)
                r.coefficients[(frame * r.binCount + bin) * components + c] = transformed[bin] / sum;
        }
    }
    return out;
}

// Both signs of a one-sided bin's frequency, except at zero and the Nyquist frequency.
double sides(const FourierOptions& options, std::size_t bin) {
    return options.oneSided && bin != 0 && 2 * bin != options.fftLength ? 2.0 : 1.0;
}

}  // namespace

FourierWindow fourierWindowFromName(const std::string& name) {
    for (const auto& [known, window] : kWindows) if (name == known) return window;
    throw std::invalid_argument("Fourier window must be rectangular, hann, hamming, blackman or gaussian");
}

const char* fourierWindowName(FourierWindow window) {
    for (const auto& [name, known] : kWindows) if (window == known) return name;
    throw std::invalid_argument("unknown Fourier window");
}

std::vector<double> fourierWindowValues(FourierWindow window, std::size_t samples) {
    std::vector<double> out(samples, 1.0);
    if (window == FourierWindow::rectangular || samples < 2) return out;
    for (std::size_t k = 0; k < samples; ++k) {
        const double angle = 2.0 * kPi * double(k) / double(samples - 1);
        if (window == FourierWindow::hann) out[k] = 0.5 - 0.5 * std::cos(angle);
        else if (window == FourierWindow::hamming) out[k] = 0.54 - 0.46 * std::cos(angle);
        else if (window == FourierWindow::blackman) out[k] = 0.42 - 0.5 * std::cos(angle) + 0.08 * std::cos(2.0 * angle);
        else out[k] = std::exp(-0.5 * std::pow(6.0 * (double(k) / double(samples - 1) - 0.5), 2));
    }
    return out;
}

bool FourierOptions::operator==(const FourierOptions& o) const noexcept {
    return std::tie(oneSided, removeMean, window, windowLength, hop, fftLength)
        == std::tie(o.oneSided, o.removeMean, o.window, o.windowLength, o.hop, o.fftLength);
}

std::complex<double> FourierTransform::coefficient(std::size_t bin, std::size_t component, std::size_t frame) const {
    if (bin >= binCount || component >= componentCount || frame >= frameCount)
        throw std::out_of_range("Fourier coefficient index");
    return coefficients[(frame * binCount + bin) * componentCount + component];
}

double FourierTransform::amplitude(std::size_t bin, std::size_t component, std::size_t frame) const {
    return sides(options, bin) * std::abs(coefficient(bin, component, frame));
}

double FourierTransform::power(std::size_t bin, std::size_t component, std::size_t frame) const {
    const double value = amplitude(bin, component, frame);
    return value * value;
}

double FourierTransform::phase(std::size_t bin, std::size_t component, std::size_t frame) const {
    return std::arg(coefficient(bin, component, frame));
}

double FourierTransform::density(std::size_t bin, std::size_t component, std::size_t frame) const {
    double sum = 0.0, squares = 0.0;
    for (const double w : weights) { sum += w; squares += w * w; }
    return sides(options, bin) * std::norm(coefficient(bin, component, frame) * sum) * deltaTime / squares;
}

std::size_t FourierTransform::dominantBin(std::size_t component, bool includeZero, std::size_t frame) const {
    if (component >= componentCount || frame >= frameCount) throw std::out_of_range("Fourier component index");
    std::size_t best = includeZero ? 0 : std::min<std::size_t>(1, binCount - 1);
    for (std::size_t bin = best + 1; bin < binCount; ++bin)
        if (amplitude(bin, component, frame) > amplitude(best, component, frame)) best = bin;
    return best;
}

double FourierTransform::dominantFrequency(std::size_t component, bool includeZero, std::size_t frame) const {
    return frequencies[dominantBin(component, includeZero, frame)];
}

std::size_t FourierTransform::frameAt(double time) const {
    std::size_t best = 0;
    for (std::size_t k = 1; k < times.size(); ++k)
        if (std::abs(times[k] - time) < std::abs(times[best] - time)) best = k;
    return best;
}

double FourierTransform::windowDuration() const { return double(options.windowLength - 1) * deltaTime; }

std::vector<double> FourierTransform::spectrogram(std::size_t component) const {
    std::vector<double> out;
    out.reserve(frameCount * binCount);
    for (std::size_t frame = 0; frame < frameCount; ++frame)
        for (std::size_t bin = 0; bin < binCount; ++bin) out.push_back(amplitude(bin, component, frame));
    return out;
}

TimeSeries FourierTransform::inverse() const {
    const std::size_t n = options.fftLength, length = options.windowLength, d = componentCount;
    const double sum = std::accumulate(weights.begin(), weights.end(), 0.0);
    std::vector<double> values(sourceSampleCount * d), norm(sourceSampleCount);
    std::vector<std::complex<double>> full(n);
    for (std::size_t frame = 0; frame < frameCount; ++frame) {
        for (std::size_t k = 0; k < length; ++k) norm[starts[frame] + k] += weights[k] * weights[k];
        for (std::size_t c = 0; c < d; ++c) {
            for (std::size_t k = 0; k < n; ++k)  // one-sided transforms of real series are Hermitian
                full[k] = sum * (k < binCount ? coefficient(k, c, frame) : std::conj(coefficient(n - k, c, frame)));
            const auto x = discreteFourierTransform(full, true);
            for (std::size_t k = 0; k < length; ++k)
                values[(starts[frame] + k) * d + c] += weights[k] * (x[k].real() + weights[k] * means[frame * d + c]);
        }
    }
    // The samples some window weighs. A window's own zeros at the two ends of the series determine nothing.
    const double floor = 1e-8 * *std::max_element(norm.begin(), norm.end());
    std::size_t first = 0, stop = sourceSampleCount;
    while (first < stop && norm[first] <= floor) ++first;
    while (stop > first && norm[stop - 1] <= floor) --stop;
    std::vector<double> time, out;
    for (std::size_t k = first; k < stop; ++k) {
        if (norm[k] <= floor) throw std::invalid_argument("these windows leave gaps; use a smaller hop to invert");
        time.push_back(startTime + double(k) * deltaTime);
        for (std::size_t c = 0; c < d; ++c) out.push_back(values[k * d + c] / norm[k]);
    }
    return TimeSeries(std::move(time), std::move(out), d);
}

json::Value fourierJson(const FourierTransform& t, std::size_t component) {
    if (component >= t.componentCount) throw std::out_of_range("Fourier component index exceeds the TimeSeries dimension");
    const auto list = [](const std::vector<double>& values) {
        json::Value::Array out;
        for (const auto v : values) out.emplace_back(v);
        return out;
    };
    json::Value::Array dominant, rows;
    for (std::size_t frame = 0; frame < t.frameCount; ++frame) {
        dominant.emplace_back(t.dominantFrequency(component, false, frame));
        std::vector<double> row;
        for (std::size_t bin = 0; bin < t.binCount; ++bin) row.push_back(t.amplitude(bin, component, frame));
        rows.emplace_back(list(row));
    }
    json::Value::Object out{{"schema", "dynsyslab.fourier/v1"}, {"component", double(component)},
        {"sample_count", double(t.sourceSampleCount)}, {"bin_count", double(t.binCount)}, {"delta_t", t.deltaTime},
        {"window", fourierWindowName(t.options.window)}, {"frequencies", list(t.frequencies)}};
    if (!t.options.hop) {
        out["dominant_frequency"] = dominant.front();
        out["amplitudes"] = rows.front();
        return out;
    }
    out["frame_count"] = double(t.frameCount);
    out["window_length"] = t.windowDuration();
    out["window_samples"] = double(t.options.windowLength);
    out["hop_samples"] = double(t.options.hop);
    out["times"] = list(t.times);
    out["dominant_frequencies"] = std::move(dominant);
    out["amplitudes"] = std::move(rows);
    return out;
}

SlidingWindow::SlidingWindow(TimeSeries series, FourierOptions options)
    : series_(std::move(series)), options_(resolved(options, series_)) {
    if (!options_.hop) options_.hop = options_.windowLength;  // the whole series: nowhere to go
}

bool SlidingWindow::forward(std::size_t steps) {
    const auto before = start_, room = last() - start_;
    start_ += steps > room / options_.hop ? room : steps * options_.hop;
    return start_ != before;
}

bool SlidingWindow::backward(std::size_t steps) {
    const auto before = start_;
    start_ -= steps > start_ / options_.hop ? start_ : steps * options_.hop;
    return start_ != before;
}

void SlidingWindow::moveTo(double centreTime) {
    const double first = (centreTime - series_.time(0)) / series_.deltaTime() - 0.5 * double(options_.windowLength - 1);
    if (!std::isfinite(first)) throw std::invalid_argument("a window's centre must be a finite time");
    start_ = std::size_t(std::llround(std::clamp(first, 0.0, double(last()))));
}

void SlidingWindow::resize(std::size_t windowLength) {
    if (!windowLength) throw std::invalid_argument("a sliding window needs a length");
    const double at = centre();
    auto next = options_;
    next.windowLength = windowLength;
    next.hop = next.fftLength = 0;
    options_ = resolved(next, series_);
    moveTo(at);
}

TimeSeries SlidingWindow::samples() const { return series_.crop(start_, options_.windowLength); }

std::shared_ptr<const FourierTransform> SlidingWindow::transform() const {
    auto whole = options_;
    whole.windowLength = whole.hop = 0;
    return samples().fourier().transform(whole);
}

std::shared_ptr<const FourierTransform> FourierSidecar::transform(FourierOptions options) const {
    options = resolved(options, *source_);
    auto& cache = source_->fourierCache_;
    if (!cache || cache->options != options) cache = compute(*source_, options);
    return cache;
}

FourierOptions FourierSidecar::windows(double duration, double overlap, FourierWindow window, std::size_t component) const {
    FourierOptions out;
    out.removeMean = true;
    out.window = window;
    const double total = double(resolved(out, *source_).windowLength), dt = source_->deltaTime();
    if (component >= source_->componentCount())
        throw std::out_of_range("Fourier component index exceeds the TimeSeries dimension");
    if (!std::isfinite(duration) || duration < 0 || !(overlap >= 0 && overlap < 1))
        throw std::invalid_argument("a Fourier window needs a positive duration and an overlap in [0, 1)");
    if (duration == 0) duration = std::min(8.0 / transform(out)->dominantFrequency(component), 0.25 * total * dt);
    out.windowLength = std::size_t(std::clamp(std::round(duration / dt), std::min(8.0, total), total));
    out.hop = std::max<std::size_t>(1, std::size_t(std::llround((1.0 - overlap) * double(out.windowLength))));
    return out;
}

bool FourierSidecar::cached(const FourierOptions& options) const noexcept {
    try { return source_->fourierCache_ && source_->fourierCache_->options == resolved(options, *source_); }
    catch (const std::exception&) { return false; }
}

void FourierSidecar::clear() const noexcept { source_->fourierCache_.reset(); }

FourierSidecar TimeSeries::fourier() const { return FourierSidecar(*this); }

}  // namespace dynsyslab::core
