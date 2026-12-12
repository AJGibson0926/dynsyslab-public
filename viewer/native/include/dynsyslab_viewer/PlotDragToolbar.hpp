#pragma once

#include "dynsyslab_viewer/PlotCanvas.hpp"
#include "dynsyslab_viewer/GdiBackBuffer.hpp"
#include <future>

namespace dsl {

// Session-local, mutually exclusive plot background drag tools.
inline constexpr UINT kSweepBoardLayoutMessage = WM_APP + 0x68;

class PlotDragToolbar {
public:
    bool create(HWND parent, PlotCanvas& canvas, const theme::Fonts& fonts);
    HWND handle() const { return window_; }
    void setMode(PlotBackgroundDragMode mode);
    void updateCoordinates();
    int preferredHeight(int width) const;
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

    // The job board of a sweep view (SweepBoard.hpp) in the band's free width right of the controls;
    // a click on it folds or opens it.
    RECT board_{};
    HWND boardBar_ = nullptr;
    GdiBackBuffer boardBuffer_, boardScrollBuffer_;
    int boardScroll_ = 0, boardScrollLimit_ = 0;
    int boardVertical_ = 0, boardVerticalLimit_ = 0;
    int boardDragX_ = 0, boardDragScroll_ = 0;
    bool boardDragging_ = false;
    std::future<std::wstring> boardAction_;
    bool showJobMenu(POINT screen);
    void scrollBoard(int position);
    void layout();
    void paint(HDC target);
    LRESULT message(UINT message, WPARAM wparam, LPARAM lparam);
    static LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam);
};

}  // namespace dsl
