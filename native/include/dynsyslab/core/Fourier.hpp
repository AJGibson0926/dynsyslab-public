#pragma once
// The Fourier side-car of a TimeSeries: series.fourier(). It computes, on request, the discrete Fourier transform
// of every component, of the whole series or of a window that moves along it:
//
//   whole     X(f) = sum_k g_k x_k exp(-2 pi i f k dt), one frame (windowLength 0);
//   windowed  X(m, f), the same over each window of `windowLength` samples, `hop` samples apart: the windowed
//             Fourier transform, whose amplitude over time and frequency is the spectrogram (Gabor, J. IEE 93,
//             1946, 429-457; Allen & Rabiner, Proc. IEEE 65, 1977, 1558-1564).
//
// The whole transform is the windowed one with a single window, so both are one FourierOptions and one
// FourierTransform. SlidingWindow is one such window, moved forwards and backwards by hand.
//
// Boundaries: discreteFourierTransform (DiscreteFourier.hpp) is the bare DFT; this file is the Fourier analysis
// of sampled series. Fourier series of functions on a circle or torus are in dynsyslab/math. Windows as delay
// coordinates (Hankel, WindowHistory) are not Fourier analysis and are elsewhere.
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/core/TimeSeries.hpp>

#include <complex>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

namespace dynsyslab::core {

// Window functions g (F. J. Harris, Proc. IEEE 66, 1978, 51-83). gaussian: standard deviation 1/6 of the length
// (Gabor's window, cut at three standard deviations).
enum class FourierWindow { rectangular, hann, hamming, blackman, gaussian };
[[nodiscard]] FourierWindow fourierWindowFromName(const std::string& name);
[[nodiscard]] const char* fourierWindowName(FourierWindow window);
[[nodiscard]] std::vector<double> fourierWindowValues(FourierWindow window, std::size_t samples);

struct FourierOptions {
    bool oneSided{true};
    bool removeMean{false};       // of each window
    FourierWindow window{FourierWindow::rectangular};
    std::size_t windowLength{0};  // samples; 0: the whole series
    std::size_t hop{0};           // samples from one window to the next; 0: a quarter of the window
    std::size_t fftLength{0};     // zero-padded length (interpolates in frequency); 0: the window's

    [[nodiscard]] bool operator==(const FourierOptions& other) const noexcept;
    [[nodiscard]] bool operator!=(const FourierOptions& other) const noexcept { return !(*this == other); }
};

// Frames (windows) x frequency bins x components. The whole transform has one frame. Windows lie inside the
// series; the phase of a frame is relative to its first sample.
struct FourierTransform {
    FourierOptions options;                          // resolved: no zeros except a whole transform's hop
    std::vector<double> frequencies;                 // cycles per time unit
    std::vector<double> times;                       // the centre of each window
    std::vector<std::size_t> starts;                 // the first sample of each window
    std::vector<std::complex<double>> coefficients;  // frames x bins x components, divided by the window's sum
    std::vector<double> means;                       // frames x components: what removeMean took out
    std::vector<double> weights;                     // the window function
    std::size_t frameCount{}, binCount{}, componentCount{}, sourceSampleCount{};
    double startTime{}, deltaTime{};

    [[nodiscard]] std::complex<double> coefficient(std::size_t bin, std::size_t component, std::size_t frame = 0) const;
    // A sinusoid's amplitude (one-sided bins count both signs).
    [[nodiscard]] double amplitude(std::size_t bin, std::size_t component, std::size_t frame = 0) const;
    [[nodiscard]] double power(std::size_t bin, std::size_t component, std::size_t frame = 0) const;
    [[nodiscard]] double phase(std::size_t bin, std::size_t component, std::size_t frame = 0) const;
    // Power spectral density, value^2 per unit frequency (the periodogram of the window; P. D. Welch, IEEE Trans.
    // Audio Electroacoust. 15, 1967, 70-73).
    [[nodiscard]] double density(std::size_t bin, std::size_t component, std::size_t frame = 0) const;
    [[nodiscard]] std::size_t dominantBin(std::size_t component, bool includeZero = false, std::size_t frame = 0) const;
    [[nodiscard]] double dominantFrequency(std::size_t component, bool includeZero = false, std::size_t frame = 0) const;
    [[nodiscard]] std::size_t frameAt(double time) const;  // the window whose centre is nearest
    [[nodiscard]] double windowDuration() const;           // from a window's first sample to its last
    // The spectrogram: amplitudes of one component, frames x bins.
    [[nodiscard]] std::vector<double> spectrogram(std::size_t component) const;
    // The series the transform came from, over the samples its windows determine, by weighted overlap-add
    // (D. Griffin & J. Lim, IEEE Trans. Acoust. Speech Signal Process. 32, 1984, 236-243). Exact, up to rounding.
    [[nodiscard]] TimeSeries inverse() const;
};
// One component as JSON (dynsyslab.fourier/v1): `amplitudes` per bin, or frames x bins with `times` when windowed.
[[nodiscard]] json::Value fourierJson(const FourierTransform& transform, std::size_t component);

// One window of a series, moved along it. Steps are the options' hop; the window stays inside the series.
class SlidingWindow {
public:
    SlidingWindow(TimeSeries series, FourierOptions options);
    [[nodiscard]] const FourierOptions& options() const noexcept { return options_; }
    [[nodiscard]] std::size_t start() const noexcept { return start_; }
    [[nodiscard]] double startTime() const { return series_.time(start_); }
    [[nodiscard]] double stopTime() const { return series_.time(start_ + options_.windowLength - 1); }
    [[nodiscard]] double centre() const { return 0.5 * (startTime() + stopTime()); }
    [[nodiscard]] bool atBeginning() const noexcept { return start_ == 0; }
    [[nodiscard]] bool atEnd() const noexcept { return start_ == last(); }
    // False when the window was already at that end.
    bool forward(std::size_t steps = 1);
    bool backward(std::size_t steps = 1);
    void moveTo(double centreTime);         // the nearest position inside the series
    void resize(std::size_t windowLength);  // about the same centre
    [[nodiscard]] TimeSeries samples() const;  // the series inside the window
    [[nodiscard]] std::shared_ptr<const FourierTransform> transform() const;

private:
    [[nodiscard]] std::size_t last() const noexcept { return series_.sampleCount() - options_.windowLength; }
    TimeSeries series_;
    FourierOptions options_;
    std::size_t start_{};
};

// Nothing is computed until asked for. The series keeps its latest transform; other options replace it.
class FourierSidecar {
public:
    [[nodiscard]] std::shared_ptr<const FourierTransform> transform(FourierOptions options = {}) const;
    // Options for windows of `duration` (time units) overlapping by `overlap` of their length in [0, 1), means
    // removed. Duration 0: eight periods of the component's dominant frequency, at most a quarter of the series.
    [[nodiscard]] FourierOptions windows(double duration = 0, double overlap = 0.75,
                                         FourierWindow window = FourierWindow::hann, std::size_t component = 0) const;
    [[nodiscard]] SlidingWindow slide(FourierOptions options) const { return SlidingWindow(*source_, options); }
    [[nodiscard]] bool cached(const FourierOptions& options = {}) const noexcept;
    void clear() const noexcept;

private:
    explicit FourierSidecar(const TimeSeries& source) : source_(&source) {}
    const TimeSeries* source_{};
    friend class TimeSeries;
};

}  // namespace dynsyslab::core
