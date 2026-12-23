#pragma once

#include "dynsyslab_viewer/ArchiveView.hpp"
#include "dynsyslab_viewer/Backend.hpp"
#include "dynsyslab_viewer/KromWorkspace.hpp"
#include "dynsyslab_viewer/HorizontalPaneLayout.hpp"
#include "dynsyslab_viewer/InspectorPane.hpp"
#include "dynsyslab_viewer/NavigationPane.hpp"
#include "dynsyslab_viewer/PlotCanvas.hpp"
#include "dynsyslab_viewer/PlotDragToolbar.hpp"
#include "dynsyslab_viewer/StatusStrip.hpp"
#include "dynsyslab_viewer/PanelCatalog.hpp"
#include "dynsyslab_viewer/Theme.hpp"
#include "dynsyslab_viewer/VerticalSplitter.hpp"

#include <windows.h>

#include <cstdint>
#include <deque>
#include <functional>
#include <future>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace dsl {

struct WorkbenchArguments {
    BackendConfig backend;
    std::filesystem::path initialSource;
    // --sweep ID|status.json opens a parameter sweep (resolved to initialSource); the shown sweep is
    // redrawn when its status file's update counter changes, checked every sweepPollSeconds.
    std::string sweep;
    double sweepPollSeconds = 2.5;
    // --sweep-mode MODE[+clock][+log][+constants]: the colour mode (sweep, address, bands, resonance, attractor, ergodic) and
    // toggles the first sweep plot opens with.
    std::string sweepMode;
    std::filesystem::path preferences;   // the Viewer's preferences folder (RuntimePaths)
    bool smokeTest = false;
    bool backgroundCheck = false;
    bool backgroundWorkspaceCheck = false;
    bool backgroundKromCheck = false;
    unsigned backgroundRefreshCount = 0;
};

struct SweepSheetCatalog;
class SectionPlot;   // SectionPlot.hpp
class TorusLegend;   // TorusLegend.hpp
struct TorusDisplay; // TorusSectionData.hpp
struct SweepSchedulerSnapshot;

class Workbench {
public:
    explicit Workbench(WorkbenchArguments arguments);
    static bool registerClass(HINSTANCE instance);
    int run(HINSTANCE instance, int showCommand);

    // The Viewer as a pane of another window, which owns the message loop and calls redirectWheel on each message.
    // `postprocess` receives the archive whose "Post-process" button was pressed.
    HWND createPane(HWND parent, int controlId, std::function<void(const std::filesystem::path&)> postprocess);
    HWND pane() const { return window_; }
    // The pane's own actions (Post-process, Compare, Axes, Save…) stand in the owner's row of tabs, in this rectangle of the
    // owner; an empty one hides them.
    void placeActions(const RECT& where);
    // Shows an archive, a sweep or a figure document; waits for a running catalogue load.
    void show(const std::filesystem::path& source);
    // The plot under the cursor takes the wheel, whichever control has the focus.
    void redirectWheel(MSG& event) const;
    [[nodiscard]] bool loading() const { return taskActive_; }
    // The source of the selected catalogue item; empty when none is.
    [[nodiscard]] std::filesystem::path shownSource() const {
        return selected_ >= 0 ? std::filesystem::u8path(catalog_.items[static_cast<std::size_t>(selected_)].source) : std::filesystem::path{};
    }

private:
    std::function<void(const std::filesystem::path&)> postprocess_;
    std::filesystem::path wantedSource_;      // shown when the running task ends
    bool embedded_ = false;
    void setWindowTitle(const std::wstring& title) { if (!embedded_) SetWindowTextW(window_, title.c_str()); }
    struct AsyncResult {
        std::optional<double> initialSweepCounter;
        std::shared_ptr<const SweepSheetCatalog> sheets;
        enum class Kind { Payload, Catalog, PanelChoices } kind = Kind::Payload;
        std::shared_ptr<Payload> payload;
        std::unique_ptr<Catalog> catalog;
        std::vector<PanelChoice> panelChoices;
        std::wstring error;
        bool startup = false;
        int itemIndex = -1;
        std::string view;
        bool observables = false;
        bool phaseContext = false;
        bool liveSweepRefresh = false;
        bool sheetTurn = false;
        std::vector<CatalogItem> sources;
    };

    WorkbenchArguments arguments_;
    Backend backend_;
    Catalog catalog_;
    theme::Fonts fonts_;
    theme::Fonts plotFonts_{defaultPlotFontScale};  // plots only; controls keep fonts_
    NavigationPane navigation_;
    InspectorPane inspector_;
    PlotCanvas plots_;
    PlotDragToolbar plotDragToolbar_;
    StatusStrip status_;
    StorageStrip storage_;         // below the tree
    unsigned archiveView_ = 0;     // archiveViewGeneration() of the catalogue shown
    void reloadCatalog();
    VerticalSplitter leftSplitter_;
    HWND window_ = nullptr;
    HWND search_ = nullptr;
    HWND refresh_ = nullptr;
    HWND sortDate_ = nullptr;
    HWND sortTrajectories_ = nullptr;
    HWND sortSize_ = nullptr;
    HWND sortTooltip_ = nullptr;
    HWND previous_ = nullptr;
    HWND next_ = nullptr;
    HWND viewSelect_ = nullptr;
    HWND workerSelect_ = nullptr, addWorker_ = nullptr, workerDefaults_ = nullptr;
    HWND sweepEta_ = nullptr;
    std::vector<std::string> sweepWorkers_;
    std::string boardWorker_ = "all";
    ULONGLONG nextWorkerRefresh_{};
    void refreshSweepWorkers();
    void chooseSweepWorkers();
    HWND pageSelect_ = nullptr;
    HWND previousSheetAxis_ = nullptr, nextSheetAxis_ = nullptr, sheetAxisLabel_ = nullptr;
    std::shared_ptr<const SweepSheetCatalog> sweepSheets_;
    std::string sweepSheetAxis_;
    std::filesystem::path sweepSheetSource_, wantedSheetSource_, loadingSheetSource_;
    std::vector<std::wstring> pageChoices_, viewChoices_;
    int pageChoice_ = -1, viewChoice_ = -1;
    void requestSheetPage();
    void updateWorkerSelector();
    [[nodiscard]] CatalogItem activeItem() const;
    [[nodiscard]] bool showSweepSheetControls();
    void changeSheetAxis(int step);
    void changeSheet(int index);
    void stepPage(int step);
    HWND copy_ = nullptr;
    HWND save_ = nullptr;
    HWND axes_ = nullptr;
    HWND addPanel_ = nullptr;
    HWND compare_ = nullptr;
    HWND compute_ = nullptr;
    HWND help_ = nullptr;
    HWND mainTab_ = nullptr;
    HWND observablesTab_ = nullptr;
    HWND phaseContext_ = nullptr;
    HWND selectionContext_ = nullptr;
    std::shared_ptr<std::atomic_bool> phaseCancellation_;
    bool observablesActive_ = false;
    bool observablesOpened_ = false;
    PlotCanvasState mainWorkspace_, observablesWorkspace_;
    std::optional<PhaseSpaceDomain> observablesDomain_;
    std::vector<CatalogItem> mainSources_;
    std::string pendingView_;
    std::function<Payload()> pendingUpdate_;
    struct SweepLoadProgress {
        std::string source;
        std::shared_ptr<Payload> payload;
        std::shared_ptr<const SweepSheetCatalog> sheets;
    };
    void publishSweepLoad(const std::string& source, Payload payload,
                          std::shared_ptr<const SweepSheetCatalog> sheets = {});
    std::shared_ptr<SweepLoadProgress> sweepLoadingPayload_;
    bool retrySweepRefresh_ = false;
    std::future<AsyncResult> task_;
    std::future<json::Value> sweepSubmitTask_, sweepCurveTask_, lyapunovTask_;
    void submitLyapunovBackfill();
    std::deque<json::Value> pendingSweepSubmissions_;
    std::string curveSearchSource_;
    struct CurveSearchProgress {
        std::string message;
        std::size_t completed{}, planned{};
    };
    struct CurveSearchMailbox { std::shared_ptr<CurveSearchProgress> latest; };
    std::shared_ptr<CurveSearchMailbox> curveSearchMailbox_;
    void findSweepCurves();
    void pollSweepCurves();
    struct SweepConsolidation {
        struct Shared { std::atomic_bool named{false}, cancelled{false}; std::atomic<std::size_t> done{0}, total{0}; };
        std::shared_ptr<Shared> shared;
        std::future<json::Value> task;
        ~SweepConsolidation() { if (shared) shared->cancelled = true; }   // closing stops after the file at hand; the next time goes on
    } consolidation_;
    void consolidateSweeps();
    void pollConsolidation();
    bool taskActive_ = false;
    std::future<std::uint64_t> archiveGenerationTask_;
    std::uint64_t archiveGeneration_ = 0;  // archive index generation last shown (watchArchive)
    std::shared_ptr<class SweepRefresh> sweepRefresh_;  // watchSweep: the shown sweep's last counter
    struct SweepWatchResult {
        std::string source;
        std::optional<double> counter;
        std::optional<Figure> activity;
        std::shared_ptr<const SweepSheetCatalog> sheets;
        std::shared_ptr<const SweepSchedulerSnapshot> scheduler;
    };
    std::future<SweepWatchResult> sweepCounterTask_;
    std::shared_ptr<const SweepSchedulerSnapshot> sweepScheduler_;
    std::map<std::string, std::size_t> observedSweepRetries_;
    void observeSweepScheduler(std::shared_ptr<const SweepSchedulerSnapshot> snapshot);
    bool updatingCatalog_ = false;
    const ULONGLONG startupTick_ = GetTickCount64();
    ULONGLONG firstSweepOverviewMs_ = 0, firstExactSweepOverviewMs_ = 0, sweepPayloadReadyMs_ = 0;
    unsigned checkedRefreshes_ = 0;
    unsigned checkedWorkspaceStage_ = 0;
    unsigned checkedKromStage_ = 0;
    std::size_t checkedObservableFigures_ = 0;
    PlotCanvasState checkedMainWorkspace_;
    int selected_ = -1;
    // The file tree's column (with the inspector below it): its width when shown, and whether it is
    // shelved behind the splitter's pull-tab. Both are kept in <preferences>/viewer-layout.json.
    int navigationWidth_ = 0;   // 0: not chosen yet
    bool treeCollapsed_ = false;
    bool splitterDragging_ = false;
    void loadLayoutPreferences();
    void saveLayoutPreferences() const;
    CatalogTreeSort treeSort_ = CatalogTreeSort::date;
    std::string activeView_;
    std::map<std::string, json::Value> resolventSettings_;
    bool axisButtonShowsResolventSettings_ = false;
    std::vector<std::string> availableViews_;

    bool createChildren();
    void layout();
    void layoutActions();
    HWND actions_ = nullptr;   // holds the action buttons: the window itself, or a strip in the owner's row of tabs
    void paint(HDC target);
    void drawButton(const DRAWITEMSTRUCT& item);
    void copyPlots();
    void savePlots();
    void saveSystemGraphics();
    std::future<std::wstring> systemGraphicsExport_;
    void selectSweepRange();
    void selectSweepPoint();
    void pollPointTrajectory();
    bool ensurePointTrajectoryPane();
    void closePointTrajectoryPane();
    void savePointTrajectory();
    void startPointSelection(SweepPointSelection);
    void showTrajectoryFrame(const std::shared_ptr<Payload>&);
    void takePointResults();
    void startPointMovieEncoding();
    void goToPoint(double parameter, double ordinate);
    [[nodiscard]] bool pointDataMissing() const;
    void pointDisplayChanged(bool needsData);
    void updatePointMovieButtons();
    void startPointMovie(SweepPointSelection range);          // WorkbenchPointMovie.cpp
    void pointMovieProgress();
    [[nodiscard]] unsigned pointMovieStep() const;
    void choosePointMovieFrames();
    void resetPointViews();
    void choosePointAttractors(const Payload& frame);   // those of the components selected in the diagram
    std::size_t pointSelectionRevision_{};
    bool pointSelectionHeld_{};
    [[nodiscard]] bool pointDataEnough(const Payload& frame) const;
    void updatePointMovieRange();
    void messagePointPane(const std::wstring& message);       // in place of the plots, which keep their camera
    [[nodiscard]] bool colourPoint(const Payload& frame);
    void matchPointColours();                                 // the panes follow the diagram's colour mode
    void fitPointLegend();
    void togglePointMovie();
    [[nodiscard]] bool pointMovieReady() const;
    HWND pointTrajectoryClose_{}, pointTrajectorySave_{}, pointTrajectoryPlay_{}, pointViewReset_{}, pointMovieFramesButton_{};
    bool pointTrajectoryPlayVisible_{}, pointMovieFramesVisible_{}, pointMoviePaused_{};
    std::unique_ptr<PlotCanvas> pointTrajectoryPlot_;
    std::shared_ptr<TorusLegend> pointLegend_;        // the strip between the two plots
    std::shared_ptr<SectionPlot> pointSectionPlot_;   // the Poincare section below it
    std::shared_ptr<TorusDisplay> pointDisplay_;      // the legend's options, shared with the frames
    std::map<std::size_t, Plot3DCameraState> pointCameras_;   // of the torus while a message stands in its place
    std::string pointColourKey_;
    int pointLegendLines_ = 1;
    std::optional<double> pointSectionAngle_;         // the section plane's drive angle, kept across frames
    struct PointTask { std::future<Payload> result; std::future<void> runner; std::size_t generation{}; std::optional<std::size_t> frame; };
    std::vector<PointTask> pointTasks_;
    std::optional<SweepPointSelection> pendingPointSelection_, pointMovieRange_, displayedPointSelection_;
    std::vector<std::shared_ptr<Payload>> pointMovieFrames_;   // null: not solved yet
    std::vector<double> pointMovieParameters_;                 // of the frames
    std::map<double, std::shared_ptr<Payload>> pointSolved_;   // the frames solved for pointSolvedFor_'s orbit, by parameter
    std::optional<SweepPointSelection> pointSolvedFor_;
    std::size_t pointMovieCount_{};                            // 0: the setting's
    std::shared_ptr<Payload> pointShown_;
    std::future<std::vector<unsigned char>> pointGifTask_;
    std::vector<unsigned char> pointGif_;
    std::size_t pointMovieFrame_{}, nextPointTask_{}, pointGeneration_{}, pointGifRevision_{}, pointGifStarted_{};
    ULONGLONG nextPointFrame_{};
    void pollSweepSubmission();
    void startSweepSubmission();
    void startComparison();
    void openPostprocessor();
    void startAddPanel();
    // Extract KROM and Build controller (KromActions.cpp), on the eigenvalues selected in the plot.
    struct KromArchive { std::filesystem::path archive; Catalog catalog; };
    std::future<KromArchive> kromTask_;
    HWND extractKrom_ = nullptr, buildController_ = nullptr;
    void updateKromActions();
    void placeKromActions(int right, int y, int height);
    static LRESULT CALLBACK actionStrip(HWND, UINT, WPARAM, LPARAM, UINT_PTR, DWORD_PTR);
    void extractKrom();
    void buildController();
    void openArchive(const std::filesystem::path& archive);
    void pollKromActions();
    void requestPhaseContext();
    void updateExportButtons();
    void updateWorkspaceTabs();
    void resetWorkspace();
    void activateWorkspace(bool observables);
    void updatePageSelector();
    void selectItem(int index, bool loadDefault = true);
    void updateViewSelector();
    void requestView(std::string view);
    void showResolventSettings();
    void requestUpdate(std::function<Payload()> build);  // the shown view again, with other settings
    void refreshCatalog();
    // Automatic refresh: when the archive index generation changes (new results were indexed),
    // reload the catalog in the background and reopen the selected archive.
    void watchArchive();
    void watchLiveSolve();
    std::string liveSolveWatchKey_;
    std::filesystem::file_time_type liveSolveModified_{};
    ULONGLONG liveSolvePollAt_{};
    // Live sweeps: reread the shown sweep's status counter; redraw (keeping page and zoom) when it rose.
    void watchSweep();
    void setTreeSort(CatalogTreeSort sort);
    void pollTask();
    void applyCatalog(Catalog catalog);
    // A document opened at startup (--sweep, --source result.json) is shown at once; the archive
    // catalogue loads beside it and is merged without touching the shown document.
    bool startWithDocument();
    void mergeCatalog(Catalog catalog);
    std::future<Catalog> catalogTask_;
    bool catalogPending_ = false;
    void openDocument(const std::filesystem::path& path);  // a JSON result document dropped on the window
    void installBackgroundPaintCheck();
    void saveBackgroundWorkspaceSnapshot(const wchar_t* filename);
    bool advanceKromCheck();
    void finishBackgroundCheck(int status, const std::wstring& error = {});
    void initialSelection();
    LRESULT message(UINT message, WPARAM wparam, LPARAM lparam);
    static LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam);
};

WorkbenchArguments parseArguments();

}  // namespace dsl
