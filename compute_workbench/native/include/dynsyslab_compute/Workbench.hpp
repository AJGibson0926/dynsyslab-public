#pragma once

#include "dynsyslab_compute/Backend.hpp"
#include "dynsyslab_compute/PostprocessPanel.hpp"
#include "dynsyslab_compute/SolverPanel.hpp"
#include "dynsyslab_compute/SolveJobPane.hpp"
#include "dynsyslab_compute/SolveContextPanel.hpp"
#include "dynsyslab_viewer/HorizontalPaneLayout.hpp"
#include "dynsyslab_viewer/InspectorPane.hpp"
#include "dynsyslab_viewer/NavigationPane.hpp"
#include "dynsyslab_viewer/ArchiveView.hpp"
#include "dynsyslab_viewer/Theme.hpp"
#include "dynsyslab_viewer/VerticalSplitter.hpp"

#include <future>
#include <atomic>
#include <chrono>
#include <filesystem>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace dsl { class Workbench; }

namespace dsl::compute {

constexpr int kSolverTabId = 5004, kPostTabId = 5005, kViewerId = 5006, kAssistantId = 5022, kLeftSplitterId = 5015, kRightSplitterId = 5016;
constexpr int kViewerPaneId = 5023, kAssistantPaneId = 5024;
constexpr int kSystemTabFirstId = 5400;
constexpr std::size_t kSystemTabLimit = 64;
constexpr int kCloseSystemTab = 0x7101;   // a system tab's notification: its cross was clicked

enum class AppPage { solver, postprocessor, viewer, assistant };

struct Arguments {
    BackendConfig backend;
    std::filesystem::path initialSource;
    std::filesystem::path preferences;
    bool openPostprocessor = false;
    bool smokeTest = false;
    bool backgroundCheck = false;
    bool backgroundStartupCloseCheck = false;
};

class Workbench {
public:
    explicit Workbench(Arguments arguments);
    ~Workbench();
    static bool registerClass(HINSTANCE instance);
    int run(HINSTANCE instance, int showCommand);
private:
    struct TaskResult { std::wstring text; std::wstring error;
        std::unique_ptr<dsl::Catalog> catalog;
        std::unique_ptr<Registry> registry;
        bool refresh = false;
        bool choices = false;   // read what the controllers can choose from again, too
        bool cancelled = false; };
    Arguments arguments_; Backend backend_; dsl::Catalog catalog_; Registry registry_;
    dsl::theme::Fonts fonts_; dsl::NavigationPane navigation_; dsl::InspectorPane inspector_;
    SolveJobPane solveJobs_;
    SolveContextPanel solveContext_;
    dsl::VerticalSplitter leftSplitter_; dsl::VerticalSplitter rightSplitter_;
    SolverPanel solver_; PostprocessPanel post_;
    HWND window_ = nullptr; HWND search_ = nullptr; HWND refresh_ = nullptr;
    HWND solverTab_ = nullptr; HWND postTab_ = nullptr; HWND viewerTab_ = nullptr; HWND assistantTab_ = nullptr;
    HWND saveJob_ = nullptr; HWND openJob_ = nullptr; HWND queue_ = nullptr;
    HWND archiveTools_ = nullptr; HWND help_ = nullptr; HWND cancelTask_ = nullptr;
    HWND importData_ = nullptr;
    HWND output_ = nullptr; HWND status_ = nullptr; HWND progress_ = nullptr;
    HWND progressLabel_ = nullptr;
    HWND reviewRailTitle_ = nullptr;
    HWND headerTooltip_ = nullptr;
    void addTip(HWND control, const wchar_t* text);
    void addActionTip(int id, const wchar_t* text); void moveActionTips();   // also shown while the button is disabled
    std::vector<int> actionTips_;
    dsl::StorageStrip storage_;   // below the archive tree
    unsigned archiveView_ = 0;    // dsl::archiveViewGeneration() of the catalogue shown
    void followArchiveView(); void knowKrom(const std::string& jobJson); void showReview();
    bool progressShown_ = false;  // the bar is there while something runs
    bool reviewOpened_ = false;   // by a result, so not kept for the next session
    int activityHeight(bool solver, int width); void layoutActivity(int x, int y, int width, int height);
    struct SystemTab { HWND button; SolveSystemAddress system; };
    std::vector<SystemTab> systemTabs_;
    HWND addSystem_ = nullptr;
    std::unique_ptr<dsl::Workbench> viewer_;   // the Viewer's own window, as a pane
    HWND assistantPane_ = nullptr;
    AppPage page_ = AppPage::solver;
    RECT solverFrame_{};
    int selected_ = -1; bool solverActive_ = true; bool taskActive_ = false;
    bool startupLoading_ = false;
    bool closeWhenTaskEnds_ = false;
    bool archiveNavigationLoaded_ = false;
    bool postCreated_ = false;
    std::optional<SolveSystemAddress> activeSolveSystem_;
    int navigationWidth_ = 300; int inspectorWidth_ = 310;
    bool paneWidthsInitialized_ = false;
    bool navigationCollapsed_ = false, inspectorCollapsed_ = true;   // shelved behind their splitters' pull-tabs
    bool progressDeterminate_ = false;
    std::filesystem::path progressPath_;
    std::chrono::steady_clock::time_point lastProgressPoll_{};
    std::future<TaskResult> task_;
    std::atomic_bool cancelRequested_{false};
    bool createChildren(); void layout(); void paint(HDC dc); void setTab(bool solver);
    void ensureArchiveNavigation();
    bool ensurePostPanel(); void selectInitialArchive();
    void drawButton(const DRAWITEMSTRUCT& item);
    void selectArchive(int index); void refreshCatalog(); void runJob(bool solve, bool execute);
    void runJobJson(std::string job, bool execute); void saveJobDefinition();
    void openJobDefinition(); void openQueue(); void openArchiveTools();
    void importLegacyData(); void openKromControlSearch();
    void openKromTrainingDomainPlanner();
    void cancelActiveTask();
    void beginProgress(bool external); void pollProgress(); void endProgress(bool success);
    void pollTask();
    void hideWorkspaces(); void showPane(AppPage page); HWND ensureViewer(const std::filesystem::path& source = {});
    void addKrom(const std::filesystem::path& krom, dsl::SpectrumUse use);
    void useInputMap(const std::filesystem::path& krom, const std::string& map);
    std::size_t registerKrom(const std::filesystem::path& krom);
    void readArchiveAgain(const std::wstring& made);
    std::filesystem::path extractedKroms() const;
    void showInViewer(const std::filesystem::path& source); void postprocess(const std::filesystem::path& source);
    bool appTabActive(int id) const; bool systemTabActive(int id) const;
    void updateSystemTabs(); void layoutSystemTabs(int x, int y, int width, int height);
    void openSystem(const SolveSystemAddress& system); void closeSystem(const SolveSystemAddress& system); void addSystemTab(); void cancelNewSystem();
    void layoutHeader(int width); void loadLayoutPreferences(); void saveLayoutPreferences() const;
    void collectTaskCatalog(TaskResult& result) const;
    void installCatalog(dsl::Catalog catalog);
    void saveBackgroundSnapshot(const wchar_t* filename, HWND of = nullptr);   // the whole window unless another is named
    bool checkSystemPicker();
    bool checkKoopmanSpectrum();
    bool checkEstimatorPage();   // WorkbenchEstimatorCheck.cpp
    bool checkTargetTab();
    bool checkStabilityTab();
    bool checkInputMapTab();
    double controlPageMilliseconds_{}, kromListMilliseconds_{};   // of the background check
    bool checkPostprocessWithoutSource();
    bool checkAppTabs();
    bool checkInitialConditionGroups();
    bool checkClusterDrawing();
    bool checkTray();
    bool checkSolveInViewer(const std::filesystem::path& source);
    void finishBackgroundCheck(int status, const std::wstring& error = {});
    void storeActiveSolve(); void selectSolveNode(bool clusterGenerator = false); void editSolveTree(int id);
    void applyClusterInitialConditions(bool stay = false);
    std::string activeJobJson();
    LRESULT message(UINT message, WPARAM wparam, LPARAM lparam);
    static LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam);
};

Arguments parseArguments();

}  // namespace dsl::compute
