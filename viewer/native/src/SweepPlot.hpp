#pragma once
#include "dynsyslab_viewer/SweepFigure.hpp"
#include "dynsyslab_viewer/SweepPointSelection.hpp"
// The interactive bifurcation diagram of a parameter sweep (docs/PARAMETER_SWEEPS.md, "Viewing"):
// every section sample as a pixel blended toward its colour in the selected colour mode (radio buttons:
// sweep, address, band count, slowest resonance, attractor identity; SweepColouring.hpp), with
// wheel zoom, drag pan, box zoom, a parameter-only zoom, Back, Reset, the Psi-clock stripes and the log
// axis about the accumulation point as toggles, the mode's compact key, strips over the parameter
// planned ranges of running sweeps (grey) and the chunks running now (green, red when failing) with
// their % at the top (SweepActivity.hpp; the job board is SweepBoard.hpp), and a cursor readout.
// Published chunks use a disk-backed spatial hierarchy and bounded page/raster caches. A single
// cancellable worker refines the latest viewport while the UI transforms its previous image.
#include "dynsyslab_viewer/Model.hpp"
#include "SweepText.hpp"
#include "dynsyslab_viewer/PlotGestures.hpp"
#include "DiagramSelection.hpp"
#include "SweepLod.hpp"
#include "dynsyslab_viewer/PlotPresentation.hpp"

#include <windows.h>
#include <objidl.h>
#include <gdiplus.h>

#include <cstdint>
#include <optional>
#include <string>
#include <filesystem>
#include <string>
#include <utility>
#include <vector>
#include <vector>

namespace dsl {


struct SweepVolume;
class Plot3DCamera;
void styleSweepCurvePen(Gdiplus::Pen&, std::size_t period, std::size_t fallback, bool unstable,
                        bool reflectedCritical = false);
std::map<std::string, Gdiplus::Color> sweepRunColours(std::vector<std::string> ids);

struct TorusSectionData;

class SweepPlot {
public:
    // Shares the large figure's display hierarchy; small figures retain exact sample arrays.
    // Keeps view, history, colour mode and toggles when `key` (the
    // payload's source and view) is the one shown before; otherwise starts at the home view.
    void load(const Figure& figure, const std::string& key);
    [[nodiscard]] const std::string& key() const { return key_; }
    [[nodiscard]] const Figure* figure() const { return figure_; }
    void setScale(float scale) { scale_ = scale > 0 ? scale : 1.0f; }

    // Draws into `area`. `pixels` (top-down 32-bit rows, `stride` pixels wide, origin at the
    // graphics origin) is the raster the samples are blended into; null draws through a bitmap.
    // The sweeps behind the shown figure and the root that holds their archive, for the exponent back-fill.
    [[nodiscard]] std::vector<std::string> lyapunovSweeps() const;
    [[nodiscard]] std::filesystem::path lyapunovRoot() const;
    bool lyapunovShown() const { return showLyapunov_; }
    void setLyapunovShown(bool on) { showLyapunov_ = on; barImage_.reset(); }
    // True once after the user asked for the missing exponents to be computed (the host submits the jobs).
    bool takeLyapunovBackfill() { return std::exchange(lyapunovBackfillRequested_, false); }
    void paint(Gdiplus::Graphics& graphics, std::uint32_t* pixels, int stride, const Gdiplus::RectF& area,
               bool interactive, bool backgroundRaster = false);

    // Input in the coordinates of paint's area. Each returns true when a redraw is needed.
    bool wheel(POINT point, int delta, bool parameterOnly, bool valueOnly);
    bool toolbarKey(WPARAM key);
    [[nodiscard]] std::vector<std::pair<RECT, std::wstring>> toolbarTooltips() const;
    bool pointerDown(POINT point, bool control, bool shift = false);   // Shift starts the zoom box; Ctrl turns a 3-D volume
    bool pointerMove(POINT point);
    bool pointerUp(POINT point);
    bool toggleSweepSelection();
    bool cancelSweepSelection();
    bool sweepDragActive() const { return selectSweep_ && box_.has_value(); }
    bool cancelSweepDrag();
    std::optional<SweepRangeSelection> takeSweepSelection() { return std::exchange(selectedRange_, {}); }
    std::optional<SweepPointSelection> takePointSelection() { return std::exchange(selectedPoint_, {}); }
    bool togglePointSelection();
    // Ctrl held: the Select point line follows the mouse and snaps to flips, merges and other marks (SweepPlotAdhere.cpp).
    bool setAdhere(bool held);
    [[nodiscard]] bool adhering() const { return adhere_; }
    [[nodiscard]] std::optional<double> snapped() const { return snap_; }
    // Set when the point selection was switched off: the workbench closes its trajectory pane.
    bool takePointSelectionClosed() { return std::exchange(pointSelectionClosed_, false); }
    static constexpr float kSnapCapture = 8, kSnapRelease = 18;   // pixels: the hysteresis of auto-adhere
    bool takeConsolidateRequest() { return std::exchange(consolidateRequested_, false); }
    bool takeCurveSearchRequest() { return std::exchange(curveSearchRequested_, false); }
    bool setCurveSearchBusy(bool busy);
    [[nodiscard]] std::optional<RECT> curveSearchClockBounds() const;
    bool paintCurveSearchClock(HDC target, const RECT& update) const;
    void showFoundCurves() { showCurves_ = showQCurves_ = true; barImage_.reset(); }
    void clearPointMarker();
    bool cancelPointDrag();
    bool pointDragging() const { return pointDrag_.has_value(); }
    [[nodiscard]] std::optional<double> marker() const { return pointMarker_; }   // the red line's parameter
    bool restorePointSelection(const SweepPointSelection&);
    // What the present mode colours the attractor through these ordinates (its section at `parameter`), one 0xRRGGBB for each;
    // empty while nothing near it has been read. `colourKey` changes whenever the answer may.
    [[nodiscard]] std::vector<std::uint32_t> pointColours(double parameter, const std::vector<double>& ordinates) const;
    [[nodiscard]] std::string colourKey() const;
    void setPointPlayback(const Figure::TrajectoryTorus&);
    // The bifurcations of the shown point's orbits, marked where the orbits pass through them (null: none).
    void setPointBifurcations(std::shared_ptr<const TorusSectionData> data) { pointBifurcations_ = std::move(data); }
    // The components selected with the mouse (SweepPlotSelection.cpp).
    [[nodiscard]] const DiagramSelection& selection() const { return *selection_; }
    bool pollSelection();   // true when their graph has just become ready
    void setNotice(std::wstring notice) { notice_ = std::move(notice); }
    [[nodiscard]] std::wstring statusContext() const;
    bool doubleClick(POINT point);
    bool back();
    bool reset();   // home view, as Reset and double-click
    bool leave();
    bool cancelLegendDrag() { return std::exchange(legendDrag_, {}).has_value(); }
    [[nodiscard]] bool dragging() const { return drag_.has_value() || box_.has_value() || legendDrag_.has_value() || pointDrag_.has_value(); }
    [[nodiscard]] gesture::Pointer pointer(POINT point) const;

    [[nodiscard]] SweepView view() const { return view_; }
    [[nodiscard]] SweepView home() const { return home_; }
    void setView(SweepView view);
    [[nodiscard]] std::size_t pointsInView() const;
    [[nodiscard]] std::size_t sampleCount() const { return sweepData_ ? static_cast<std::size_t>(sweepData_->count) : y_.size(); }
    bool detailPending() const;
    bool detailChanged() const {
        return spatialSweepShown() ? (volumeChanged() || (rasterWorker_ && rasterWorker_->latest() != raster_)) : rasterWorker_ && rasterWorker_->latest() != raster_;
    }
    [[nodiscard]] std::size_t modeCount() const { return modes_.size(); }
    [[nodiscard]] std::size_t mode() const { return mode_; }
    void setMode(std::size_t mode) { if (mode < modes_.size()) mode_ = mode; }
    [[nodiscard]] bool stripes() const { return stripes_; }
    [[nodiscard]] bool logAxis() const { return logAxis_; }
    // The parameter at a fraction of the way from first to last as the axis shows it: evenly spaced fractions are evenly spaced on
    // the axis, in log-distance when that is on.
    [[nodiscard]] double between(double first, double last, double fraction) const;
    [[nodiscard]] bool volumeShown() const;
    [[nodiscard]] bool circleDomain() const;
    [[nodiscard]] bool circleAvailable() const;
    [[nodiscard]] bool spatialSweepShown() const;
    void toggleCircleDomain();
    [[nodiscard]] std::size_t runningJobs() const { return jobs_.size(); }
    [[nodiscard]] bool runsOpen() const { return runsOpen_; }
    void toggleRuns() { runsOpen_ = !runsOpen_; runsPreferenceSet_ = true; }
    void retainPreferencesForNextSheet(bool retain = true) { retainSheetPreferences_ = retain; }
    // The job board's data (SweepBoard.hpp), drawn by the Workbench's toolbar beside the plot controls.
    void setBoardWorker(std::string worker);
    [[nodiscard]] const std::vector<SweepFigure::SweepJob>& jobs() const { return boardWorker_ == "all" ? jobs_ : filteredJobs_; }
    [[nodiscard]] const std::vector<SweepFigure::SweepRun>& runs() const { return boardWorker_ == "all" ? runs_ : filteredRuns_; }
    [[nodiscard]] std::string queueDatabase() const { return figure_ ? figure_->sweep().sweepQueueDatabase : std::string{}; }
    [[nodiscard]] SweepFigure::SweepEta pageEta() const { return pageEta_; }
    [[nodiscard]] SweepFigure::SweepEta systemEta() const { return systemEta_; }
    void updateActivity(Figure activity) {
        pageEta_ = activity.sweep().sweepPageEta;
        systemEta_ = activity.sweep().sweepSystemEta;
        jobs_ = std::move(activity.sweep().sweepJobs);
        runs_ = std::move(activity.sweep().sweepRuns);
        filterBoard();
    }
    // Moves a card to its new tier at once; the next activity read confirms it from the queue.
    void setRunPriority(const std::string& sweepId, int priority) {
        for (auto* runs : {&runs_, &filteredRuns_})
            for (auto& run : *runs) if (run.sweepId == sweepId) run.priority = priority;
    }
    void setLogAxis(bool on);
    // "MODE[+clock][+log][+runs]" (MODE: sweep, address, bands, resonance or attractor; +runs expands
    // the run indicator), applied when the
    // next figure is loaded fresh, once.
    void setStart(std::string options) { start_ = std::move(options); }
    // Bare: the data and its axes with no bar of modes and buttons; the mouse still pans and zooms (Figure::interaction "view").
    void setBare(bool bare) { bare_ = bare; }
    [[nodiscard]] bool boxMode() const { return boxMode_; }

    // "Nice" tick spacing (1, 2 or 5 times a power of ten) for about `count` ticks over `span`,
    // and the decimals that show it.
    [[nodiscard]] static double niceStep(double span, int count);
    [[nodiscard]] static int decimals(double step);

private:
    SweepFigure::SweepEta pageEta_, systemEta_;
    // Samples in figure order: x relative to xOrigin_ (float keeps the parameter's digits), the shown x
    // (the same, or the log-axis coordinate), y, and per colour mode each sample's category.
    struct Mode {
        std::string name;
        std::vector<std::string> labels;
        std::vector<std::uint32_t> colors;   // 0x00RRGGBB
        std::vector<std::size_t> legend, counts;
        struct KeyItem { std::vector<std::uint32_t> colors; std::string text; };
        std::vector<KeyItem> key;   // the compact key drawn in the bar (SweepFigure::SweepMode::key)
    };
    std::vector<SweepFigure::SweepJob> jobs_;   // running chunks: strips until their data arrives
    std::vector<SweepFigure::SweepRun> runs_;   // running sweeps: the job board and grey planned-range strips
    std::string boardWorker_ = "all";
    std::vector<SweepFigure::SweepRun> filteredRuns_;
    std::vector<SweepFigure::SweepJob> filteredJobs_;
    void filterBoard();
    bool consolidateRequested_ = false, curveSearchRequested_ = false, curveSearchBusy_ = false;
    bool retainSheetPreferences_ = false;
    bool runsOpen_ = false;                // the job board open as a grid of cells
    bool runsPreferenceSet_ = false;
    std::vector<float> rawX_, x_, y_;
    std::vector<std::vector<std::uint16_t>> categories_;
    std::vector<Mode> modes_;
    std::size_t mode_ = 0;
    std::vector<double> clock_;
    dynsyslab::core::LogDistanceAxis centres_;   // of the log axis
    std::optional<double> knownAccumulation_;   // the labels' own, precise one
    bool centred_ = false;                      // the centres were found in the diagram (toggleLogAxis)
    void toggleLogAxis();
    [[nodiscard]] std::wstring logTickText(double parameter) const;   // for the spatial views
    bool stripes_ = false, logAxis_ = false, showConstants_ = false, bare_ = false;
    std::string start_;
    double shownOrigin_ = 0;   // xOrigin_ on the linear axis, 0 on the log axis
    // action -1..-4: buttons; -10 - m: colour mode m; -20: Psi-clock stripes; -21: log axis; -30: constants;
    struct Hit { Gdiplus::RectF rect; int action; std::wstring tooltip{}; bool busyClock{}; };
    const Figure* figure_ = nullptr;
    std::string key_, xLabel_, yLabel_;
    std::wstring notice_;
    double xOrigin_ = 0;
    SweepView view_, home_;
    std::vector<SweepView> history_;
    bool boxMode_ = false, selectSweep_ = false;
    std::optional<SweepRangeSelection> selectedRange_;
    bool selectPoint_{};
    std::optional<SweepPointSelection> selectedPoint_;
    std::optional<double> pointMarker_;
    std::optional<std::pair<double, double>> pointRange_;
    struct PointDrag {
        LONG pixel;
        double start, ordinate;
        std::optional<double> previousMarker;
        std::optional<std::pair<double, double>> previousRange;
        bool range{};     // Shift: the drag sweeps out a range for a movie; without it the line moves with the mouse
        bool moved{};
    };
    std::optional<double> pointOrdinate_;   // of the selection the line shows: a drag of the line stays with its attractor
    struct PointPlayback { double parameter; std::vector<double> ordinates; };
    std::optional<PointPlayback> pointPlayback_;
    std::shared_ptr<const TorusSectionData> pointBifurcations_;
    void drawPointBifurcations(Gdiplus::Graphics& g) const;
    std::optional<PointDrag> pointDrag_;
    double pointParameter(POINT) const;
    bool adhere_ = false, pointSelectionClosed_ = false;
    std::optional<double> snap_;   // the parameter the line is stuck to
    [[nodiscard]] std::vector<double> eventParameters() const;
    [[nodiscard]] std::optional<double> snapTarget(double mousePixelX, std::optional<double> current, float capture,
                                                   float release) const;
    void updateSnap(POINT);
    void trackPointSelection(POINT, bool commit);
    [[nodiscard]] bool onPointLine(float x) const;
    void drawPointMarker(Gdiplus::Graphics&) const;
    void drawConstants(Gdiplus::Graphics&) const;   // SweepPlotConstants.cpp
    float drawConstantsSummary(Gdiplus::Graphics&, float x, float y, float right) const;
    float scale_ = 1.0f;
    Gdiplus::RectF plot_{};
    std::vector<Hit> hits_;
    int toolbarFocus_ = 0;
    std::unique_ptr<Gdiplus::Bitmap> barImage_;
    SweepText labels_;   // of interactive frames
    std::array<double, 11> barState_{};
    std::vector<Hit> barHits_;
    float barBottom_{};
    float periodRowY_{}, periodRowRight_{};
    struct LegendEntry { std::wstring label; std::uint32_t color; float start, end; };
    std::vector<LegendEntry> legendEntries_;
    Gdiplus::RectF legendBounds_, legendHit_;
    float legendOffset_{}, legendLimit_{}, legendWidth_{};
    struct LegendDrag { LONG x; float offset; };
    std::optional<LegendDrag> legendDrag_;
    std::optional<POINT> cursor_;
    struct Drag { POINT start; SweepView view; bool turn{}; bool xOnly{}; };   // turn: a 3-D volume turns rather than pans
    std::optional<Drag> drag_;
    struct Box { POINT start, end; };
    std::optional<Box> box_;
    ULONGLONG lastWheel_ = 0;

    std::shared_ptr<const SweepLodData> sweepData_;
    std::shared_ptr<DiagramSelection> selection_ = std::make_shared<DiagramSelection>();
    [[nodiscard]] DiagramSelection::View selectionView() const;
    [[nodiscard]] bool choosesComponents() const;
    [[nodiscard]] std::optional<std::uint32_t> componentAt(POINT point) const;
    bool clickComponent(POINT point, unsigned keys);
    std::shared_ptr<SweepRasterWorker> rasterWorker_;
    std::shared_ptr<const SweepRaster> raster_;
    std::shared_ptr<const SweepRaster> overviewRaster_;
    bool interactive_ = true;
    struct VolumeState;
    std::shared_ptr<VolumeState> volume_;
    std::size_t volumeEpoch_ = 1;
    void toggleVolume();
    bool volumeChanged() const;
    void cycleVolumeAxis();
    std::wstring volumeAxisLabel() const;
    void resetVolume();
    void rememberVolume();
    bool backVolume();
    void boxZoomVolume(POINT first, POINT last);
    void zoomVolume(double multiplier, gesture::Axis axis = gesture::Axis::all);
    void orbitVolume(double dx, double dy);
    void panVolume(double dx, double dy);
    struct SpatialParameterAxis {
        Gdiplus::PointF left, right;
        double first{}, last{};
    };
    std::optional<SpatialParameterAxis> spatialParameterAxis_;
    double spatialParameter(POINT point) const;
    void drawSpatialSelection(Gdiplus::Graphics& g) const;
    void drawVolume(Gdiplus::Graphics&);
    void drawOrientation(Gdiplus::Graphics&);
    void alignVolume(int axis);
    void invalidateVolumeProjection();
    void drawCylinder(Gdiplus::Graphics& g, const SweepVolume& data, const Plot3DCamera& camera);
    std::size_t volumeRequestDepth() const;
    void selectVolumeData();
    void drawLodPoints(Gdiplus::Graphics&, std::uint32_t* pixels, int stride, bool prepareOverview = false);
    struct PanBuffer { SweepProjection projection; int marginX{}, marginY{}; };
    std::optional<PanBuffer> panBuffer_;              // the raster larger than the view, SweepPanBuffer.cpp
    void addPanBuffer(SweepRasterRequest& request, double period, double budget);
    [[nodiscard]] bool hasConstants() const;
    void push();
    void rebuildX();
    void fitHome();
    [[nodiscard]] double shownX(double x) const;      // a parameter value on the shown axis
    [[nodiscard]] double parameterOf(double shown) const;
    struct RunTrack { std::size_t index{}, row{}; float centre{}, width{}, left{}, y{}; bool below{}; };
    void drawStripLabels(Gdiplus::Graphics&, const std::vector<RunTrack>&, float pillY,
        const std::vector<Gdiplus::RectF>& axisText);
    void drawKey(Gdiplus::Graphics&, const Gdiplus::RectF&, float& x, float& y, float rowHeight,
                 std::size_t mode, bool paint, float wrapBelow = 0.0f);
    void layoutProvenanceKey(Gdiplus::Graphics&, const Gdiplus::RectF& bounds);
    void drawProvenanceKey(Gdiplus::Graphics&, const Gdiplus::RectF& plotArea);
    void zoomAt(double px, double py, double fx, double fy);
    void clampValueAxis(SweepView& view) const;
    bool backgroundRaster_ = false;
    bool showCurves_ = false;
    bool showQCurves_ = false;
    bool showKCurves_ = false;
    bool showLyapunov_ = false;               // the Λ strip under the diagram, sharing its parameter axis
    bool lyapunovBackfillRequested_ = false;
    Gdiplus::RectF lyapunovRect_{}, lyapunovComputeRect_{};
    float lyapunovNoteHeight_ = 0;
    std::wstring snapName_;                    // the event the auto-adhere line sits on ("flip 3", ...)
    void drawPointMarkerIn(Gdiplus::Graphics&, const Gdiplus::RectF& frame) const;
    void drawPointTooltip(Gdiplus::Graphics&);
    [[nodiscard]] std::wstring eventName(double parameter) const;
    void paintDiagram(Gdiplus::Graphics&, std::uint32_t*, int, const Gdiplus::RectF&, bool, bool);
    void drawLyapunov(Gdiplus::Graphics&, const Gdiplus::RectF&);
    bool hasPCurves_ = false, hasQCurves_ = false, hasKCurves_ = false;
    void drawCurves(Gdiplus::Graphics& g);
    [[nodiscard]] double dataX(double px) const;
    [[nodiscard]] double dataY(double py) const;
    void drawBar(Gdiplus::Graphics&, const Gdiplus::RectF& area, bool interactive, float& bottom);
    void drawBarContents(Gdiplus::Graphics&, const Gdiplus::RectF& area, bool interactive, float& bottom);
    void drawCurveSearchClock(Gdiplus::Graphics&) const;
    void drawPoints(Gdiplus::Graphics&, std::uint32_t* pixels, int stride, std::size_t visible);
    void drawAxes(Gdiplus::Graphics&, std::vector<Gdiplus::RectF>& horizontalText);
};

// A sweep figure drawn for export (Viewer CLI render, snapshots): the same picture without the
// buttons and readout cursor, at `limits` when given.
void drawSweepFigure(Gdiplus::Graphics& graphics, const Figure& figure, const Gdiplus::RectF& card,
                     const std::optional<AxisLimits>& limits);

}  // namespace dsl
