#pragma once

#include "dynsyslab_viewer/Json.hpp"

#include <complex>
#include <cstdint>
#include <filesystem>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace dsl {
struct SweepLodData;
struct SweepVolumeSource;
// Default size of plot text relative to the application UI text.
inline constexpr double defaultPlotFontScale = 2.3;


struct Relation {
    std::string target;
    std::string kind;
    std::string label;
};

struct CatalogItem {
    std::string id;
    std::string kind;
    std::string category;
    std::string label;
    std::string source;
    std::string system;
    std::string subtitle;
    double modified = 0.0;
    double bytes = 0.0;
    std::vector<std::string> views;
    std::vector<std::string> tags;
    std::map<std::string, std::string> properties;
    std::vector<Relation> relations;
    std::string role;
    std::string parentId;
    std::string lineageId;
    bool primary = true;
    int variantCount = 0;
};

struct Catalog {
    std::string projectName;
    std::string projectRoot;
    std::string focusLabel;
    std::size_t hiddenItemCount = 0;
    std::vector<CatalogItem> items;
    std::map<std::string, std::string> viewLabels;
    std::string sourceFingerprint;  // the hierarchy and campaign manifests a stored catalog was built from

    static Catalog load(const std::wstring& path);
    static Catalog fromJson(const std::string& text);
    [[nodiscard]] std::string toJson() const;
    static Catalog scan(const std::filesystem::path& projectRoot,
                        const std::filesystem::path& archiveRoot);
    static Catalog indexed(const std::filesystem::path& projectRoot,
                           const std::filesystem::path& archiveRoot);
    int indexOf(const std::string& id) const;
};

struct Trace {
    std::string label;
    std::string role;
    std::string color;
    std::string lineStyle;
    std::string encoding;
    bool marker = false;
    bool heatmap = false;
    std::vector<double> x;
    std::vector<double> y;
    std::vector<double> z;
    std::vector<double> colorValues;
    std::vector<double> magnitudes;
    std::vector<int> zShape;
    int selectionId = -1;
    bool selected = false;
    // Keep newly added presentation fields at the end so existing aggregate
    // initializers retain their long-standing field order.
    double opacity = 1.0;
    double lineWidthPoints = 0.0; // Zero selects the role's standard pen.
    // Marker shape when `marker` is set: "" = small filled dot, "open-circle" = hollow ring.
    std::string markerShape;
    // A complex heat map keeps its values so the complex display can be switched in place
    // (ComplexHeatmap.hpp): which split panel this is (0 or 1, -1 for none) and the function name.
    std::vector<std::complex<double>> complexValues;
    int complexPart = -1;
    std::string complexName;
    // Fixed colour range of a scalar heat map (e.g. one range for every frame of an animation);
    // empty: the range of this trace's values.
    std::optional<std::pair<double, double>> colorLimits;
    // Brightness reference of a domain-coloured line (brightness = magnitude / scale). Zero: the
    // trace's own largest magnitude. Overlaid runs of one function share one scale.
    double magnitudeScale = 0.0;
    // Drawn against the figure's right ordinate: y holds plotted = offset + scale * value
    // (Figure::RightAxis), so the value reads off the right-hand ticks.
    bool rightAxis = false;
    // Scalar heat map colours: "" = the theme's ramp, "viridis", or "viridis-reversed" (low values bright, e.g. a
    // pseudospectrum's residual). colorBands > 0 draws the range as that many equal bands with thin contour lines
    // between them, interpolated to the screen (PlotHeatmapBands.hpp).
    std::string colorMap;
    int colorBands = 0;
    // Fill the closed polygon (x, y) in `color` at `opacity` instead of drawing a curve (a region of the plane).
    bool fillArea = false;
    // Contour lines over a heat map: the values on its grid (same order as z) and the levels drawn, e.g. |psi| over the
    // phase colours of a domain-coloured eigenfunction.
    std::vector<double> contourValues, contourLevels;
    // Sweep bifurcation figures: per colour mode of the figure (Figure::sweepModes), each sample's
    // category (an index into that mode's colours); empty when the mode has no category for the trace.
    std::vector<std::vector<std::uint16_t>> sweepCategories;
};

struct DetailInset {
    double xMin = 0.0;
    double xMax = 0.0;
    double yMin = 0.0;
    double yMax = 0.0;
    std::vector<std::size_t> traceIndices;
    bool automatic = false;
    // Transient policy: when a short burst (e.g. a start-up spike) would flatten the
    // whole panel, the inset shows that burst at full scale and the main panel keeps
    // the meaningful (robust) ordinate range [mainYMin, mainYMax] instead.
    bool transientWindow = false;
    double mainYMin = 0.0;
    double mainYMax = 0.0;
    // Ordinate of the inset itself: symmetric log with this linear core when the
    // episode spans decades beyond the settled level (e.g. a start-up spike).
    bool symmetricLog = false;
    double linearThreshold = 1.0;
    double decadeWeight = 1.0;
};

struct Figure {
    std::string kind;
    std::string title;
    std::string xLabel;
    std::string yLabel;
    bool square = false;
    std::string titleColor;
    // Legend placement: "" (or "auto") overlays it on the plot, top right unless that hides data;
    // "top" sets the entries in one horizontal row (wrapping if needed) between the title and the plot.
    // Also "bottom", "right" and "left" (outside the plot, which shrinks to make room), "top-right", "top-left",
    // "bottom-right", "bottom-left" (inside, in that corner) and "none". legendColumns: entries per row of a top or bottom
    // legend, or the number of columns of a side legend (0: as many as fit).
    std::string legendPlacement;
    int legendColumns = 0;
    // Several legends: each a placement (top, bottom, right, left) and the positions of its entries among the labelled
    // curves; `wrap` breaks entries after their colon. Replaces legendPlacement when set (PlotLegendPlan.hpp).
    struct LegendSpec { std::string placement; std::vector<std::size_t> entries; bool wrap = false; };
    std::vector<LegendSpec> legends;
    // False: no automatic detail inset (automaticDetailInset); the main panel keeps its full range.
    bool automaticInset = true;
    int dashboardPage = -1;
    int gridSpan = 1;
    int rowSpan = 1;
    std::vector<Trace> traces;
    std::optional<DetailInset> inset;
    struct CoordinateAxes {
        std::string name, xLabel, yLabel;
        double xScale = 1, yScale = 1, zScale = 1, timeScale = 1;
        std::vector<std::string> traceLabels;
        std::string colorLabel;
        std::string zLabel;
    };
    struct ReferencePoint {
        double x = 0, y = 0;
        std::string label;
        bool equilibrium = false;
    };
    // Text set beside points of the plot (e.g. an eigenvalue's name), in plot coordinates.
    struct Annotation {
        double x = 0, y = 0;
        std::string label;
        std::optional<double> z;
        std::string color;
    };
    std::vector<Annotation> annotations;
    // Lines of text in a box at the plot's top left (e.g. fitted eigenvalues and their residuals); TeX allowed.
    std::vector<std::string> notes;
    std::string coordinates;
    std::string colorLabel;
    std::optional<CoordinateAxes> alternateCoordinates;
    std::vector<ReferencePoint> references;
    std::string valueScale = "auto";
    std::string observableIdentity;
    std::string zLabel;
    // Optional initial 3-D camera for "three_d" figures; reset returns here.
    std::optional<double> cameraAzimuthDegrees;
    std::optional<double> cameraElevationDegrees;
    // "three_d" figures that are not state-space trajectories (e.g. stem plots):
    // scale each axis to the box independently and omit the trajectory IC marker.
    bool boxAxes3D = false;
    // Share the x/y scale in a 3-D box with a separately scaled height axis.
    bool equalHorizontalAxes3D = false;
    std::optional<double> heightFloor3D;
    // Index abscissas (singular-value index, mode number): ticks and grid at integers.
    bool integerXTicks = false;
    // Optional right ordinate for a curve plotted as offset + scale * value.
    // Right ordinate: value = (plotted - offset) / scale. Stacked axes set the plotted ranges each
    // side labels: the left curves' band above, the right curves' band below.
    struct RightAxis {
        std::string label; double scale = 1, offset = 0;
        std::optional<std::pair<double, double>> leftBand, rightBand;
    };
    std::optional<RightAxis> rightAxis;
    // Initial abscissa range (e.g. a spectrum's dominant band); the ordinate is fitted inside it.
    // Resetting the axes returns to the full data range.
    std::optional<std::pair<double, double>> focusX;
    // Shaded abscissa intervals behind the curves, each with an optional label.
    struct Span { double start = 0, stop = 0; std::string label, color; };
    std::vector<Span> spans;
    // Data range the automatic ordinate covers (e.g. one range shared by a row of a comparison grid);
    // the margin is added on the panel's value scale.
    std::optional<std::pair<double, double>> ordinateLimits;
    // Name of the panel when its title does not identify it (a comparison-grid cell); see panelName.
    std::string identity;
    // Fixed cell of a "grid" layout (-1: the next free cell), kept when other panels are closed.
    int gridRow = -1, gridColumn = -1;
    // A table of (name, value) rows; such a figure has no axes or traces.
    std::vector<std::pair<std::string, std::string>> table;
    // Sweep bifurcation figures (SweepPayload.hpp): the colour modes offered as radio buttons, each with
    // its category colours and legend (legend[i] = index of a category shown in the legend), the mode
    // shown first, and the Psi-clock marks (flips and merges) with their accumulation point for the
    // stripes and the log axis (both toggles start off unless set).
    struct SweepMode {
        std::string name;
        std::vector<std::string> labels, colors;
        std::vector<std::size_t> legend;
        // The compact key drawn in place of a legend: swatches (a hue family or a lightness ramp) and
        // a short text each, one or two lines in all.
        struct KeyItem { std::vector<std::string> colors; std::string text; };
        std::vector<KeyItem> key;
    };
    // Running chunk jobs of the shown sweeps (from their status files' workers[]): the parameter range
    // each computes (a green strip, red when `failed`), its worker and host (empty: this machine), and
    // a status such as "Publishing", "Attempt 2 of 3", or "remote stalled 3 min".
    // Per running sweep its progress and its whole planned range (a grey strip until it finishes).
    struct SweepJob {
        std::string sweepId, worker, host, status;
        double x0{}, x1{}, fraction{}, eta{-1};
        bool alive{}, failed{};
    };
    struct SweepRun {
        std::string label, status;
        double fraction{}, eta{-1}, x0{}, x1{};
        std::size_t chunks{}, workers{};
        std::string sweepId;
        std::vector<std::pair<double, double>> published;
    };
    std::vector<SweepJob> sweepJobs;
    std::vector<SweepRun> sweepRuns;
    std::string sweepQueueDatabase;
    bool sweepRunsOpen = false;   // the job board starts expanded
    std::vector<SweepMode> sweepModes;
    std::size_t sweepMode = 0;
    std::vector<double> sweepClock;
    std::optional<double> sweepAccumulation;
    bool sweepStripes = false, sweepLogAxis = false;
    std::string sweepRefinementSource;
    std::optional<double> sweepRefinementSlice;
    double sweepWrapPeriod{};
    struct SweepCurves {
        std::string label;
        struct Series {
            std::vector<double> x, y, spectralRadius;
            std::size_t period{};
        };
        std::vector<Series> series;
    };
    std::shared_ptr<const SweepCurves> sweepCurves;
    bool showSweepCurves = false;
    // Immutable, disk-backed display hierarchy. Shared across live payloads; sample arrays in traces
    // remain available for small plots and explicit exports, never duplicated for large live sweeps.
    std::shared_ptr<const SweepLodData> sweepData;
    std::shared_ptr<const SweepVolumeSource> sweepVolumeSource;
};

struct SweepRangeSelection {
    std::string source, axis;
    double first{}, last{};
    std::optional<double> slice;
};

// What lists of panels call a figure: its identity, else its title, else its ordinate.
std::string panelName(const Figure& figure);

// The moving window of the windowed Fourier views (FourierPayload.hpp).
struct FourierView {
    double windowLength = 0;      // in the archive's stored time units; 0: eight periods of the dominant frequency
    double overlap = 0.75;        // of consecutive windows, as a fraction of their length
    std::string window = "hann";  // rectangular, hann, hamming, blackman, gaussian
    std::size_t component = 0;    // the state of the time_frequency view
    std::size_t components = 0;   // how many there are (set by the view)
};

struct Payload {
    std::string source;
    std::string view;
    std::string tileName;
    int columns = 1;
    std::vector<std::string> pageLabels;
    std::vector<std::string> warnings;
    std::vector<Figure> figures;
    std::string layout;
    std::string complexDisplay;
    std::vector<std::size_t> selectedModes;
    // Figures on one page (0: the view's own pages, else four) and the columns they are set in (0: as fits); --per-page,
    // --grid rows x columns. Either replaces a view's own pages.
    int perPage = 0;
    int layoutColumns = 0;
    // An animation: its pages are frames with the same panels, played in order by the plot
    // toolbar (first, back, play/pause, forward, stop).
    struct Animation {
        double frameSeconds = 0.4;
        bool loop = true;
        bool autoplay = true;
    };
    std::optional<Animation> animation;
    std::optional<FourierView> fourier;  // set by the windowed Fourier views
    // Plot text size: the payload's own default, and the one asked for (--font-scale).
    double defaultFontScale = defaultPlotFontScale;
    std::optional<double> fontScale;
    double plotFontScale() const { return fontScale.value_or(defaultFontScale); }
    // SVG and HTML text relative to their base sizes.
    double exportTextScale() const { return plotFontScale() / defaultFontScale; }

    static Payload load(const std::wstring& path);
};

std::optional<DetailInset> automaticDetailInset(
    const Figure& figure, double disparityThreshold = 6.0);

std::wstring wide(const std::string& value);
std::string narrow(const std::wstring& value);
std::string canonicalSystemLabel(const std::string& value);

}  // namespace dsl
