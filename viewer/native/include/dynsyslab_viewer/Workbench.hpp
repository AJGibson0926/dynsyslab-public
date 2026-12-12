#pragma once

#include "dynsyslab_viewer/Backend.hpp"
#include "dynsyslab_viewer/KromWorkspace.hpp"
#include "dynsyslab_viewer/HorizontalPaneLayout.hpp"
#include "dynsyslab_viewer/InspectorPane.hpp"
#include "dynsyslab_viewer/NavigationPane.hpp"
#include "dynsyslab_viewer/PlotCanvas.hpp"
#include "dynsyslab_viewer/PlotDragToolbar.hpp"
#include "dynsyslab_viewer/PanelCatalog.hpp"
#include "dynsyslab_viewer/Theme.hpp"
#include "dynsyslab_viewer/VerticalSplitter.hpp"

#include <windows.h>

#include <cstdint>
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
    // --sweep-mode MODE[+clock][+log]: the colour mode (sweep, address, bands, resonance, attractor) and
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

class Workbench {
public:
    explicit Workbench(WorkbenchArguments arguments);
    static bool registerClass(HINSTANCE instance);
    int run(HINSTANCE instance, int showCommand);

private:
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
    std::vector<std::string> sweepWorkers_;
    std::string boardWorker_ = "all";
    ULONGLONG nextWorkerRefresh_{};
    void refreshSweepWorkers();
    void chooseSweepWorkers();
    HWND pageSelect_ = nullptr;
    HWND previousSheetAxis_ = nullptr, nextSheetAxis_ = nullptr, sheetAxisLabel_ = nullptr;
    std::shared_ptr<const SweepSheetCatalog> sweepSheets_;
    std::string sweepSheetAxis_;
    std::filesystem::path sweepSheetSource_;
    std::vector<std::wstring> pageChoices_;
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
    std::future<json::Value> sweepSubmitTask_;
    bool taskActive_ = false;
    std::future<std::uint64_t> archiveGenerationTask_;
    std::uint64_t archiveGeneration_ = 0;  // archive index generation last shown (watchArchive)
    std::shared_ptr<class SweepRefresh> sweepRefresh_;  // watchSweep: the shown sweep's last counter
    struct SweepWatchResult {
        std::string source;
        std::optional<double> counter;
        std::optional<Figure> activity;
        std::shared_ptr<const SweepSheetCatalog> sheets;
    };
    std::future<SweepWatchResult> sweepCounterTask_;
    bool updatingCatalog_ = false;
    unsigned checkedRefreshes_ = 0;
    unsigned checkedWorkspaceStage_ = 0;
    unsigned checkedKromStage_ = 0;
    std::size_t checkedObservableFigures_ = 0;
    PlotCanvasState checkedMainWorkspace_;
    int selected_ = -1;
    // The file tree's column (with the inspector below it): its width when shown, and whether it is
    // shelved behind the splitter's pull-tab. Both are kept in <preferences>/viewer-layout.json.
    int navigationWidth_ = 240;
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
    void paint(HDC target);
    void drawButton(const DRAWITEMSTRUCT& item);
    void copyPlots();
    void savePlots();
    void selectSweepRange();
    void selectSweepPoint();
    void pollPointTrajectory();
    static LRESULT CALLBACK pointTrajectoryProcedure(HWND, UINT, WPARAM, LPARAM);
    HWND pointTrajectoryWindow_{};
    std::unique_ptr<PlotCanvas> pointTrajectoryPlot_;
    std::future<Payload> pointTrajectoryTask_;
    std::optional<SweepPointSelection> pendingPointSelection_;
    void pollSweepSubmission();
    void startComparison();
    void openPostprocessor();
    void startAddPanel();
    void requestPhaseContext();
    void updateExportButtons();
    void updateWorkspaceTabs();
    void resetWorkspace();
    void activateWorkspace(bool observables);
    void updatePageSelector();
    void selectItem(int index, bool loadDefault = true);
    void updateViewSelector();
    void requestView(const std::string& view);
    void showResolventSettings();
    void requestUpdate(std::function<Payload()> build);  // the shown view again, with other settings
    void refreshCatalog();
    // Automatic refresh: when the archive index generation changes (new results were indexed),
    // reload the catalog in the background and reopen the selected archive.
    void watchArchive();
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
