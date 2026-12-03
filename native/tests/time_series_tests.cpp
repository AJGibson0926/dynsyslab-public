#include <dynsyslab/core/Fourier.hpp>
#include <dynsyslab/core/TimeSeries.hpp>
#include <dynsyslab/core/TimeSeriesArchive.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {

constexpr double pi = 3.141592653589793238462643383279502884;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

void transformAndCache() {
    constexpr std::size_t samples = 1000;
    constexpr double dt = 0.001;
    std::vector<double> time(samples), values(samples * 2);
    for (std::size_t sample = 0; sample < samples; ++sample) {
        time[sample] = sample * dt;
        values[sample * 2] = 3.0 + 2.0 * std::sin(2.0 * pi * 50.0 * time[sample]);
        values[sample * 2 + 1] = 0.5 * std::cos(2.0 * pi * 120.0 * time[sample]);
    }
    dynsyslab::core::TimeSeries series(time, values, 2);
    require(series.uniformTimeSteps() && series.sampleCount() == samples,
            "uniform TimeSeries metadata");
    dynsyslab::core::FourierOptions options;
    options.removeMean = true;
    const auto sidecar = series.fourier();
    require(!sidecar.cached(options), "Fourier analysis ran eagerly");
    const auto first = sidecar.transform(options);
    require(sidecar.cached(options) && sidecar.transform(options) == first,
            "Fourier transform cache was not reused");
    require(first->binCount == samples / 2 + 1 && first->componentCount == 2,
            "one-sided Fourier dimensions");
    require(std::abs(first->dominantFrequency(0) - 50.0) < 1.0e-10
            && std::abs(first->amplitude(50, 0) - 2.0) < 1.0e-10,
            "first component frequency or amplitude");
    require(std::abs(first->dominantFrequency(1) - 120.0) < 1.0e-10
            && std::abs(first->amplitude(120, 1) - 0.5) < 1.0e-10,
            "second component frequency or amplitude");
    options.window = dynsyslab::core::FourierWindow::hann;
    const auto windowed = sidecar.transform(options);
    require(windowed != first && sidecar.cached(options),
            "Fourier option change did not replace the active cache");
    require(std::abs(windowed->dominantFrequency(0) - 50.0) < 1.0e-10,
            "windowed Fourier frequency");
    sidecar.clear(); require(!sidecar.cached(options), "Fourier cache clear");
}

void viewAndArchiveAdapter() {
    std::vector<double> time{0.0, 0.1, 0.2};
    std::vector<double> values{1.0, 0.0, 1.1, 0.2, 1.2, 0.1};
    const auto view = dynsyslab::core::TimeSeries::view(time, values.data(), 3, 2);
    require(view.valuesData() == values.data(), "TimeSeries view copied its source data");
    dynsyslab::core::NpzRecord archive;
    dynsyslab::core::storeTimeSeries(archive, view);
    require(archive.contains("time") && archive.contains("values")
            && !archive.contains("frequencies") && !archive.contains("fourier_amplitudes"),
            "archive adapter persisted derived Fourier data");
    const auto loaded = dynsyslab::core::loadTimeSeries(archive);
    require(loaded.sampleCount() == 3 && loaded.componentCount() == 2
            && loaded.value(2, 0) == 1.2, "archive TimeSeries round trip");
}

void rejectNonuniformTransform() {
    dynsyslab::core::TimeSeries series(
        {0.0, 0.1, 0.21}, {1.0, 2.0, 3.0}, 1);
    require(!series.uniformTimeSteps(), "nonuniform grid classification");
    bool rejected = false;
    try { static_cast<void>(series.fourier().transform()); }
    catch (const std::invalid_argument&) { rejected = true; }
    require(rejected, "nonuniform Fourier input was accepted");
}

// The windowed transform, its inverse, and a window moved by hand.
void windowedTransform() {
    using namespace dynsyslab::core;
    constexpr std::size_t n = 2000;
    constexpr double dt = 0.01;
    std::vector<double> time(n), values(2 * n);
    for (std::size_t k = 0; k < n; ++k) {
        time[k] = 3.0 + dt * double(k);
        values[2 * k] = 1.5 + 2.0 * std::sin(2 * pi * (k < n / 2 ? 5.0 : 15.0) * dt * double(k));
        values[2 * k + 1] = 0.5 * std::cos(2 * pi * 10.0 * dt * double(k)) + 0.1 * double(k) / double(n);
    }
    const TimeSeries series(time, values, 2);
    for (const auto window : {FourierWindow::rectangular, FourierWindow::hann, FourierWindow::hamming, FourierWindow::blackman,
                              FourierWindow::gaussian}) {
        require(fourierWindowFromName(fourierWindowName(window)) == window, "window names");
        FourierOptions options;
        options.window = window; options.windowLength = 200; options.hop = 50; options.removeMean = true;
        const auto t = series.fourier().transform(options);
        require(t->frameCount == 37 && t->binCount == 101 && t->componentCount == 2, "windowed dimensions");
        require(std::abs(t->times[0] - (3.0 + 0.995)) < 1e-12 && std::abs(t->times[1] - t->times[0] - 0.5) < 1e-12, "window centres");
        require(t->frameAt(7.9) == std::size_t(8) || t->frameAt(7.9) == std::size_t(7), "nearest window");
        require(std::abs(t->dominantFrequency(0, false, 5) - 5.0) < 1e-9 && std::abs(t->dominantFrequency(0, false, 30) - 15.0) < 1e-9
                && std::abs(t->amplitude(10, 0, 5) - 2.0) < 0.02 && std::abs(t->amplitude(30, 0, 30) - 2.0) < 0.02,
                "frequency and amplitude over time");
        require(t->spectrogram(0).size() == 37 * 101 && t->spectrogram(0)[5 * 101 + 10] == t->amplitude(10, 0, 5), "spectrogram layout");
        for (const bool twoSided : {false, true}) {  // the series again, where the windows reach
            auto again = options;
            again.oneSided = !twoSided; again.fftLength = 256;
            const auto back = series.fourier().transform(again)->inverse();
            require(back.sampleCount() >= n - 8, "inverse length");  // windows near zero at their ends
            const auto offset = std::size_t(std::llround((back.time(0) - 3.0) / dt));
            for (std::size_t k = 0; k < back.sampleCount(); ++k) for (std::size_t c = 0; c < 2; ++c)
                require(std::abs(back.value(k, c) - series.value(k + offset, c)) < 1e-9, "inverse values");
        }
        // The window moved by hand sees what the frame there holds.
        auto sliding = series.fourier().slide(options);
        require(sliding.atBeginning() && !sliding.backward() && sliding.forward(3) && sliding.start() == 150, "moving forward");
        const auto here = sliding.transform();
        for (std::size_t bin = 0; bin < t->binCount; ++bin)
            require(std::abs(here->coefficient(bin, 0) - t->coefficient(bin, 0, 3)) < 1e-14, "a window is its frame");
        require(sliding.backward() && sliding.start() == 100 && sliding.forward(1000) && sliding.atEnd() && !sliding.forward()
                && std::abs(sliding.stopTime() - time.back()) < 1e-9, "stopping at the end");
        sliding.moveTo(13.0);
        require(std::abs(sliding.centre() - 13.0) <= dt, "moving to a time");
        sliding.resize(400);
        require(sliding.options().windowLength == 400 && sliding.options().hop == 100 && std::abs(sliding.centre() - 13.0) <= dt
                && sliding.samples().sampleCount() == 400, "a longer window about the same centre");
        sliding.moveTo(-1e9);
        require(sliding.atBeginning(), "kept inside the series");
    }
    // Parseval: the one-sided density integrates to the mean square of the weighted window.
    FourierOptions options;
    options.window = FourierWindow::hann; options.windowLength = 200;
    const auto t = series.fourier().transform(options);
    double integral = 0, weighted = 0, squares = 0;
    for (std::size_t bin = 0; bin < t->binCount; ++bin) integral += t->density(bin, 0, 4) * t->frequencies[1];
    for (std::size_t k = 0; k < 200; ++k) {
        weighted += std::pow(t->weights[k] * series.value(t->starts[4] + k, 0), 2); squares += t->weights[k] * t->weights[k];
    }
    require(std::abs(integral - weighted / squares) < 1e-9 * integral, "power spectral density");
    // Automatic windows: eight periods of the dominant frequency.
    const auto chosen = series.fourier().windows(0, 0.5, FourierWindow::hann, 1);
    require(chosen.windowLength == 80 && chosen.hop == 40 && chosen.removeMean, "automatic window");
    const auto refused = [&](FourierOptions bad) {
        try { (void)series.fourier().transform(bad); } catch (const std::invalid_argument&) { return true; }
        return false;
    };
    FourierOptions bad; bad.windowLength = n + 1;
    require(refused(bad), "a window longer than the series");
    bad.windowLength = 100; bad.fftLength = 50;
    require(refused(bad), "a Fourier length shorter than the window");
    bad.fftLength = 0; bad.hop = 300;
    bool gaps = false;
    try { (void)series.fourier().transform(bad)->inverse(); } catch (const std::invalid_argument&) { gaps = true; }
    require(gaps, "an inverse across gaps");
    require(fourierJson(*t, 0).at("amplitudes").array().size() == t->frameCount, "JSON frames");
}

}  // namespace

int main() {
    try {
        transformAndCache();
        windowedTransform();
        viewAndArchiveAdapter();
        rejectNonuniformTransform();
        std::cout << "dynsyslab_time_series_tests: PASS\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "dynsyslab_time_series_tests: FAIL: " << error.what() << '\n';
        return 1;
    }
}
