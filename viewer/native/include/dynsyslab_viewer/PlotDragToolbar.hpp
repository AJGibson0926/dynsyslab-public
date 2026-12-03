#pragma once

#include "dynsyslab_viewer/PlotCanvas.hpp"

namespace dsl {

// Session-local, mutually exclusive plot background drag tools.
class PlotDragToolbar {
public:
    bool create(HWND parent, PlotCanvas& canvas, const theme::Fonts& fonts);
    HWND handle() const { return window_; }
    void setMode(PlotBackgroundDragMode mode);
    void updateCoordinates();
    int rowCount() const { return canvas_ && (canvas_->isKrom() || !canvas_->complexDisplay().empty() || canvas_->fourier()) ? 3 : 2; }

private:
    HWND window_ = nullptr;
    HWND arrange_ = nullptr;
    HWND pan_ = nullptr;
    HWND realImaginary_ = nullptr, magnitudePhase_ = nullptr, domainColoring_ = nullptr;
    HWND scales_[4]{};
    HWND allModes_ = nullptr, noModes_ = nullptr;
    HWND dimensional_ = nullptr;
    HWND dimensionless_ = nullptr;
    // Animation controls (shown for animated payloads) and the frame timer.
    HWND first_ = nullptr, back_ = nullptr, play_ = nullptr, forward_ = nullptr, stop_ = nullptr;
    // The moving window of a windowed Fourier view: shorter, longer, less and more overlap, shape, next state.
    HWND fourier_[6]{};
    void changeFourier(int control);
    bool playing_ = false;
    const Payload* animated_ = nullptr;
    void setPlaying(bool playing);
    void advanceFrame();
    PlotCanvas* canvas_ = nullptr;
    const theme::Fonts* fonts_ = nullptr;

    void layout();
    void paint(HDC target);
    LRESULT message(UINT message, WPARAM wparam, LPARAM lparam);
    static LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam);
};

}  // namespace dsl
