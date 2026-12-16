#pragma once

#include "dynsyslab_viewer/PlotCanvas.hpp"
#include "dynsyslab_viewer/GdiBackBuffer.hpp"
#include <functional>
#include <future>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace dsl {

// The controls of the plot below it: its scales, its display coordinates, its animation and, for a spectrum, its eigenpairs.
inline constexpr UINT kSweepBoardLayoutMessage = WM_APP + 0x68;

// What a job-card action did: a message for the user, and the sweep's new queue priority if it changed.
struct BoardActionResult {
    BoardActionResult() = default;
    BoardActionResult(std::wstring text, std::optional<int> value = {}) : message(std::move(text)), priority(value) {}
    BoardActionResult(const wchar_t* text) : message(text) {}
    std::wstring message;
    std::optional<int> priority;
};

class PlotDragToolbar {
public:
    bool create(HWND parent, PlotCanvas& canvas, const theme::Fonts& fonts);
    HWND handle() const { return window_; }
    void updateCoordinates();
    // A button of the window around it, after a split workspace's eigenvalue controls; a click goes to that window as `id`.
    HWND addAction(int id, const wchar_t* label);
    int preferredHeight(int width) const;
    // Rows of controls at this width. In a split workspace the eigenvalues' controls stand over the eigenvalue plot and the
    // eigenfunctions' controls over theirs.
    int rowCount(int width) const { return arrange(width, {}); }
    int rowCount() const { RECT area{}; GetClientRect(window_, &area); return rowCount(area.right); }

private:
    HWND window_ = nullptr;
    HWND phaseContours_ = nullptr, realImaginary_ = nullptr, magnitudePhase_ = nullptr, domainColoring_ = nullptr;
    HWND scales_[4]{};
    // Spectrum plots: what is drawn of the eigenfunctions (Payload::eigenpairView), and the eigenvalues' plane with its step.
    HWND measures_[7]{};
    HWND continuous_ = nullptr, discrete_ = nullptr, deltaT_ = nullptr;
    HWND pseudospectrum_ = nullptr;   // a checkbox
    HWND order_ = nullptr;   // the order the lattice is drawn to
    HWND tips_ = nullptr;
    void updateEigenpairs();
    bool showsEigenfunctions() const;   // some eigenvalue is selected in a split workspace
    void placeTips();
    void createEigenpairs();
    bool eigenpairCommand(int id, int code);
    std::vector<HWND> actions_;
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
    std::map<std::string, std::size_t> cardScroll_;
    int cardWheelRemainder_ = 0;
    int boardDragX_ = 0, boardDragScroll_ = 0;
    bool boardDragging_ = false;
    std::string draggedSweep_;
    POINT priorityDragStart_{};
    std::optional<int> dropPriority_;
    std::future<BoardActionResult> boardAction_;
    std::string boardActionSweep_;
    bool showJobMenu(POINT screen);
    bool scrollJobCard(POINT screen, int delta);
    void queueJobAction(const std::string& sweepId, unsigned action, int targetPriority = 0);
    void scrollBoard(int position);
    void layout();
    // Sets every shown control in rows, calling `place` (when given) with its row, position and width; returns the rows.
    int arrange(int width, const std::function<void(HWND, int row, int x, int width)>& place) const;
    void paint(HDC target);
    LRESULT message(UINT message, WPARAM wparam, LPARAM lparam);
    static LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam);
};

}  // namespace dsl
