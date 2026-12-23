#pragma once

#include "dynsyslab_viewer/PlotPresentation.hpp"
#include "dynsyslab_viewer/PlotSettings.hpp"
#include "dynsyslab_viewer/PlotGestures.hpp"
#include "dynsyslab_viewer/PlotInteractionModel.hpp"
#include "dynsyslab_viewer/Plot3D.hpp"
#include "dynsyslab_viewer/Theme.hpp"
#include "dynsyslab_viewer/OrnamentalScrollBar.hpp"
#include "dynsyslab_viewer/Model.hpp"
#include "dynsyslab_viewer/SweepPointSelection.hpp"

#include <windows.h>

#include <functional>
#include <memory>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace dsl {

class SweepPlot;

constexpr UINT kPlotPageChangedMessage = WM_APP + 45;
constexpr UINT kPlotCompositionChangedMessage = WM_APP + 46;
constexpr UINT kPlotSettingsChangedMessage = WM_APP + 47;  // the payload's K-ROM or Fourier settings
constexpr UINT kSweepRangeSelectedMessage = WM_APP + 48;
constexpr UINT kSweepPointSelectedMessage = WM_APP + 49;
constexpr UINT kSweepFindCurvesMessage = WM_APP + 50;
constexpr UINT kSweepConsolidateMessage = WM_APP + 73;
constexpr UINT kSweepLyapunovMessage = WM_APP + 0x71;      // the user asked to compute the missing Lyapunov exponents
constexpr UINT_PTR kPointMovieTimer = 309;                 // of the Viewer's window, while a movie plays
constexpr UINT kPointSolvedMessage = WM_APP + 0x72;        // a picked point or movie frame has been solved
constexpr UINT kSweepPointClosedMessage = WM_APP + 0x70;   // Select point was switched off: close the trajectory pane

struct AxisPanelState {
    std::wstring title;
    AxisLimits automatic;
    std::optional<AxisLimits> manual;
};


struct PlotCanvasState {
    std::shared_ptr<Payload> payload;
    std::map<std::size_t, AxisLimits> axisLimits;
    std::map<std::size_t, CurveProbe> pinnedProbes;
    std::map<std::size_t, Plot3DCameraState> cameras3D;
    int page = 0;
    bool composed = false;
    int scrollY = 0;
};

struct PlotRenderStatistics {
    std::size_t panelRenders = 0, cacheHits = 0, cacheBytes = 0;
};

class PlotCanvas {
public:
    // The colour mode and toggles of the first sweep plot shown (SweepPlot::setStart).
    void setSweepStart(std::string options) { sweepStart_ = std::move(options); }
    // The shown sweep plot, loaded with the current payload, or null outside a sweep view: its job
    // board is drawn by the toolbar band (PlotDragToolbar), which repaints itself after a toggle.
    SweepPlot* shownSweepPlot();
    // The section plane of a sweep point's torus (Figure::TrajectoryTorus::sections) is turned by dragging it; `observer` gets
    // the plane's drive angle (radians) at every step, and the drag is reported while the button is down.
    void setTorusSectionObserver(std::function<void(double)> observer) { torusSectionObserver_ = std::move(observer); }
    [[nodiscard]] bool torusSectionDragging() const { return dragMode_ == DragMode::torusSection; }
    void toggleSweepBoard();
    std::optional<SweepRangeSelection> takeSweepSelection() { return std::exchange(sweepSelection_, {}); }
    std::optional<SweepPointSelection> takePointSelection() { return std::exchange(sweepPointSelection_, {}); }
    void setSweepNotice(std::wstring message);
    // While on (a splitter drag), a repaint stretches the last frame instead of drawing the plots
    // (a sweep holds millions of samples); turning it off draws once at the final size.
    void setLiveResize(bool on);
    static bool registerClass(HINSTANCE instance);
    bool create(HWND parent, const theme::Fonts& fonts);
    void updateSweepPayload(std::shared_ptr<Payload> payload);
    void updateTrajectoryFrame(std::shared_ptr<Payload> payload);
    void renderForExport(HDC target) { paint(target, false); }
    void setPayload(std::shared_ptr<Payload> payload);
    PlotCanvasState captureState() const;
    std::optional<PhaseSpaceDomain> phaseSpaceDomain() const;
    void restoreState(PlotCanvasState state);
    void resetCameras();   // of the 3-D plots, to their first view
    void setMessage(std::wstring title, std::wstring detail = {});
    void nextPage();
    void previousPage();
    void setPage(int page);
    int page() const { return page_; }
    int pageCount() const;
    [[nodiscard]] std::wstring pageLabel(int page) const;
    [[nodiscard]] std::vector<AxisPanelState> currentAxisPanels() const;
    // False rejects invalid ranges, including nonpositive logarithmic Y bounds.
    bool setAxisLimits(std::size_t panel, std::optional<AxisLimits> limits);
    void appendPanel(Figure figure);
    void setValueScaling(const std::string& requested);
    std::string valueScaling() const;
    bool verticallyScrollable() const;
    PlotRenderStatistics renderStatistics() const;
    int scrollPosition() const { return scrollBar_.position(); }
    int scrollMaximum() const { return scrollMaximum_; }
    void setScrollPosition(int pixels);
    std::vector<std::size_t> visibleFigureIndices() const;
    int hoveredEigenvalue() const { return hoveredEigenvalue_; }
    int spectrumPaneWidth(int width) const;  // the eigenvalues' part of a split workspace: all of it while nothing is selected
    bool isKrom() const { return payload_ && payload_->layout == "krom"; }
    // Eigenvalues on the left, the selected ones' eigenfunctions on the right: a KROM workspace or a spectrum's eigenpairs.
    bool splitWorkspace() const { return payload_ && (isKrom() || payload_->layout == "eigenpairs"); }
    std::optional<Payload::Animation> animation() const { return payload_ ? payload_->animation : std::nullopt; }
    const Payload* payloadIdentity() const { return payload_.get(); }
    std::string complexDisplay() const { return payload_ ? payload_->complexDisplay : ""; }
    void setComplexDisplay(const std::string& display);
    // The radio buttons of a spectrum plot (Payload::eigenpairView); each change rebuilds the plot.
    std::optional<Payload::EigenpairView> eigenpairView() const { return payload_ ? payload_->eigenpairView : std::nullopt; }
    void setEigenpairMeasure(const std::string& measure);
    void setEigenvaluePlane(bool discrete, double deltaT);
    void showPseudospectrum(bool shown);
    void setLatticeOrder(std::size_t order);
    std::optional<FourierView> fourier() const { return payload_ ? payload_->fourier : std::nullopt; }
    void setFourier(FourierView settings);  // asks for the view again, with these windows
    void selectKromModes(std::vector<std::size_t> modes);
    void selectAllKromModes(bool all);
    // The payload shows eigenvalues that can be clicked: a KROM workspace or a spectrum.
    bool selectsEigenvalues() const;
    bool composed() const { return composed_; }
    bool hasPayload() const { return payload_ && !payload_->figures.empty(); }
    bool canDisplayCoordinates(const std::string& coordinates) const;
    std::string displayCoordinates() const;
    void setDisplayCoordinates(const std::string& coordinates);
    HWND handle() const { return window_; }
    // A panel's display settings (PlotSettings.hpp). Changes are drawn at once and stay when its data are loaded again.
    std::vector<PlotSetting> plotSettings(std::size_t figure) const;
    void setPlotSetting(std::size_t figure, const std::string& key, const std::string& value);   // throws std::invalid_argument
    void resetPlot(std::size_t figure);
    void savePlotForKind(std::size_t figure);   // its settings for every plot of its kind
    HWND openPlotSettings(std::size_t figure);
    // The right-click menu of a panel; `actions` receives the setting and value of each of its setting entries.
    HMENU plotMenu(std::size_t figure, std::vector<std::pair<std::string, std::string>>& actions) const;

private:
    std::map<std::string, PlotSettingValues> plotSettings_;   // by plotSettingsName
    std::optional<POINT> menuPress_;                          // the right button went down here and has not been dragged
    void restorePlotSettings();
    void refreshPlot(std::size_t figure, bool ranges);
    void showFocus(std::size_t figure);                       // the figure's own initial range
    std::optional<std::size_t> figureAt(POINT point) const;
    bool stillAt(POINT point) const;                         // the plot there does not respond to the mouse (Figure::interaction)
    void showPlotMenu(POINT point);
    HWND window_ = nullptr;
    const theme::Fonts* fonts_ = nullptr;      // the fonts drawn with: the payload's own, else the canvas's
    const theme::Fonts* baseFonts_ = nullptr;  // the fonts given to create()
    std::unique_ptr<theme::Fonts> payloadFonts_;
    double payloadFontScale_ = 0;
    void selectFonts();
    std::shared_ptr<Payload> payload_;
    std::wstring messageTitle_ = L"Select a scientific object";
    std::wstring messageDetail_ = L"Viewer loads only the plot data you request.";
    std::map<std::size_t, AxisLimits> axisLimits_;
    std::size_t cameraSlot(std::size_t figure) const noexcept {
        return payload_ && payload_->view == "system_graphics" ? 0 : figure;
    }
    std::map<std::size_t, Plot3DCameraState> cameras3D_;
    int page_ = 0;
    OrnamentalScrollBar scrollBar_;
    RECT scrollViewport_{};
    int scrollMaximum_ = 0;
    float scrollRowHeight_ = 340;
    void updateScrollLayout();
    void wheelScroll(int delta);
    void advanceScroll();
    void stopScroll();
    static constexpr UINT_PTR scrollTimerId_ = 0x4453;
    static constexpr UINT_PTR cacheTimerId_ = 0x4454;
    void beginCacheFrame();
    void queueCachedPanel(std::size_t, const Gdiplus::RectF&);
    void warmPlotCache();
    void scheduleCacheWarmup();
    int scrollTarget_ = 0;
    ULONGLONG scrollTick_ = 0;
    struct RasterCache;
    std::shared_ptr<RasterCache> rasterCache_;
    std::size_t panelRenders_ = 0, cacheHits_ = 0;
    PlotTransform drawCachedPanel(Gdiplus::Graphics&, std::size_t, const Figure&,
        const Gdiplus::RectF&, const std::optional<AxisLimits>&,
        const Plot3DCameraState*, Plot3DControl, bool interactive = true);
    bool composed_ = false;
    std::string preferredCoordinates_;
    std::string preferredValueScale_;

    struct PanelHitRegion {
        std::size_t visualIndex = 0;
        std::size_t figureIndex = 0;
        RECT card{};
        RECT header{};
        RECT close{};
        RECT resize{};
        RECT plot{};
        PlotTransform transform{};
    };
    struct CanvasProbe {
        std::size_t figureIndex{};
        CurveProbe probe{};
    };
    enum class DragMode { none, reorder, resize, probe, pan, orbit3d, pan3d, zoom3d, box, torusSection };
    std::function<void(double)> torusSectionObserver_;
    void turnTorusSection(POINT point);
    std::vector<PanelHitRegion> hitRegions_;
    std::optional<std::size_t> hoveredPanel_;
    std::optional<CanvasProbe> hoverProbe_;
    int hoveredEigenvalue_ = -1;   // the selection id under the mouse, marked as a selected one is
    void hoverEigenvalueAt(POINT point);
    void drawHoveredEigenvalue(Gdiplus::Graphics& graphics, const Figure& figure, const PlotTransform& transform) const;
    std::map<std::size_t, CurveProbe> pinnedProbes_;
    std::optional<std::size_t> active3DFigure_;
    // The time slider (Payload::timeSlider): the time it shows, where its track is, and whether its thumb is held.
    std::optional<double> cursorTime_;
    RECT sliderTrack_{};
    bool sliderHeld_ = false;
    [[nodiscard]] int timeSliderHeight() const;
    [[nodiscard]] std::optional<std::pair<double, double>> timeSpan() const;
    void drawTimeSlider(Gdiplus::Graphics& graphics, int width, int top);
    void drawTimeCursor(Gdiplus::Graphics& graphics, const Figure& figure, const PlotTransform& transform) const;
    bool timeSliderInput(UINT message, POINT point);
    // The placed point that Delete removes: the figure whose pinned probe was placed or clicked last.
    std::optional<std::size_t> selectedProbe_;
    [[nodiscard]] std::optional<std::size_t> pinnedProbeAt(POINT point) const;
    void showPointMenu(std::size_t figure, POINT point);
    bool deleteSelectedProbe();
    std::optional<std::size_t> hovered3DFigure_;
    Plot3DControl hovered3DControl_ = Plot3DControl::none;
    DragMode dragMode_ = DragMode::none;
    std::size_t draggedPanel_ = 0;
    std::size_t draggedFigure_ = 0;
    POINT dragOrigin_{};
    PlotTransform dragStartTransform_{};
    Plot3DCameraState dragStartCamera3D_{};
    bool dragConstrain3D_ = false;
    int dragStartColumnSpan_ = 1;
    int dragStartRowSpan_ = 1;
    int layoutColumns_ = 1;
    int layoutRows_ = 1;
    float layoutCellWidth_ = 1.0f;
    float layoutCellHeight_ = 1.0f;

    void paint(HDC target, bool interactive);
    // WM_PAINT: draws through an off-screen frame kept for setLiveResize.
    void paintWindow(HDC target);
    void dropFrame();
    HBITMAP frame_ = nullptr;
    std::uint32_t* frameBits_ = nullptr;   // the pixels of `frame_` while it is the sweep plot's own surface
    SIZE frameSize_{};
    bool liveResize_ = false;
    // A sweep bifurcation figure fills the canvas with its own fast plot (SweepPlot.hpp,
    // PlotCanvasSweep.cpp): drawn straight into a DIB section, with its own gestures.
    std::shared_ptr<SweepPlot> sweepPlot_;
    std::string sweepStart_;
    std::optional<SweepRangeSelection> sweepSelection_;
    std::optional<SweepPointSelection> sweepPointSelection_;
    std::shared_ptr<Payload> sweepPayload_;
    int sweepPage_ = -1;
    bool sweepMode() const;
    void paintSweep(HDC target, bool interactive);
    void syncSweepTooltips(std::vector<std::pair<RECT, std::wstring>> tools);
    void hoverSweepTooltip(UINT_PTR tool);
    HWND sweepTooltip_ = nullptr;
    std::vector<std::pair<RECT, std::wstring>> sweepTools_;
    UINT_PTR sweepHoveredTool_ = 0;
    bool sweepInput(UINT message, WPARAM wparam, LPARAM lparam);
    void ensureComposition();
    void removePanel(std::size_t visualIndex);
    void pointerDown(POINT point, unsigned modifiers = 0, int button = 0);
    bool zoomPlotAt(POINT point, int wheelDelta, bool reset = false, unsigned modifiers = 0);
    void zoomToBox();              // ends a Ctrl-drag: the ranges of the box drawn
    bool setPointer(POINT point);  // the pointer of the modifier keys held over a plot
    gesture::KeyWatch keys_;
    POINT boxEnd_{};
    bool key3D(WPARAM key, unsigned modifiers);
    bool selectEigenvalueAt(POINT point, unsigned modifiers);
    void pointerMove(POINT point);
    void pointerDrag(POINT point);
    void pointerUp();
    std::optional<std::size_t> hitPanel(POINT point) const;
    void notifyCompositionChanged();
    static LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam);
};

}  // namespace dsl
