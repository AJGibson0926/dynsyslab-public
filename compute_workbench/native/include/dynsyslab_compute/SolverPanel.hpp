#pragma once

#include "dynsyslab_compute/Registry.hpp"
#include "dynsyslab_compute/SolveJobModel.hpp"
#include "dynsyslab_compute/SolverExecutionPane.hpp"
#include "dynsyslab_viewer/LoopPanel.hpp"
#include "dynsyslab_viewer/PlotCanvas.hpp"
#include "dynsyslab_viewer/PointBoard.hpp"
#include "dynsyslab_viewer/SpectrumPanel.hpp"
#include "dynsyslab_viewer/Json.hpp"
#include "dynsyslab_viewer/Theme.hpp"
#include "dynsyslab_viewer/VerticalSplitter.hpp"

#include <dynsyslab/core/System.hpp>

#include <windows.h>
#include <filesystem>
#include <functional>
#include <future>
#include <memory>
#include <limits>
#include <string>
#include <vector>

namespace dynsyslab::core { struct CurveSpecification; }

namespace dsl::compute {

constexpr int kSolverPlanId = 5201;
constexpr int kSolverRunId = 5202;
constexpr int kSolverSystemId = 5210;   // the editor reporting to its window; the notification codes are below
constexpr int kSolverPresetId = 5211;
constexpr int kSolverControllerId = 5213;
constexpr int kSolverCampaignId = 5214;
constexpr int kSolverInitialConditionsId = 5215;
constexpr int kSolverControllerSettingsId = 5216;
constexpr int kSolverTrajectoryCountId = 5219;
constexpr int kSolverClusterCountId = 5220;
constexpr int kSolverWaveformCoordinatesId = 5222;
constexpr int kSolverWaveformFrequenciesId = 5223;
constexpr int kSolverWaveformAmplitudesId = 5224;
constexpr int kSolverWaveformPhasesId = 5225;
constexpr int kSolverWaveformOffsetId = 5226;
constexpr int kSolverWaveformAddId = 5227;
constexpr int kSolverWaveformRemoveId = 5228;
constexpr int kSolverLqrAId = 5234;
constexpr int kSolverLqrBId = 5235;
constexpr int kSolverStartTimeId = 5236;
constexpr int kSolverStopTimeId = 5237;
constexpr int kSolverSpectrumPageId = 5238;
constexpr int kSolverSystemPageId = 5239;
constexpr int kSolverControlPageId = 5240;
constexpr int kSolverControlEvaluationId = 5241;
constexpr int kSolverPdePartitionId = 5242;
constexpr int kSolverDimensionalId = 5243;
constexpr int kSolverDimensionlessId = 5248;
constexpr int kSolverPhaseSlicesId = 5245;
constexpr int kSolverIcModeId = 5249;
constexpr int kSolverKoopmanSettingsId = 5247;
constexpr int kSolverControllerTabId = 5250;
constexpr int kSolverTargetTabId = 5251;
constexpr int kSolverKromId = 5253;
constexpr int kSolverStabilityTabId = 5254;   // 5600 to 5604: TargetEditor
constexpr int kSolverCapRampId = 5255;
constexpr int kSolverInputMapTabId = 5256;      // 5270: InputMapPane's button
constexpr int kSolverTraySplitterId = 5257;
constexpr int kSolverEstimatorPageId = 5258;     // 5271 to 5276: EstimatorPage
constexpr int kSolverClusterToolsId = 5260;      // to 5268: ClusterToolStrip; 5277 to 5279: its structure toggles
constexpr int kSolverSystemChanged = 0x500;
constexpr int kSolverLibraryChanged = 0x501;
constexpr int kSolverLibraryCancelled = 0x502;
constexpr int kSolverLevelChosen = 0x503;       // Ctrl on the initial-condition board chose boardLevel()
constexpr int kSolverClusterGenerator = 0x504;  // "Edit ICs" with one of several clusters selected

// The editor's tabs, left to right. The spectrum tab is there when the catalogue knows the system's eigenfunctions;
// the control tab reads "Control+" until a controller is added, and the estimator tab "Estimator+" until an estimator is.
enum class EditorPage { system, spectrum, control, estimator };
// The tabs of the control page: the law with its K-ROM, for a feedback law the target and the loop's stability, and for a
// Koopman law its input map from controlled runs.
enum class ControlTab { controller, target, stability, inputMap };

struct SolverInspection;
struct KromFacts;
class SystemSpectrum;
class TargetEditor;
class InputMapPane;
class ClusterToolStrip;
class SystemTray;
class EstimatorPage;

class SolverPanel {
public:
    SolverPanel();
    ~SolverPanel();
    bool create(HWND parent, const dsl::theme::Fonts& fonts, const Registry* registry);
    void showEditor(bool visible);
    void layoutEditor(int x, int y, int width, int height);
    void paintEditorFrame(HDC dc) const;
    void showJobActions(bool visible);
    void layoutJobActions(int x, int y, int side, int gap);   // two square buttons, side by side
    void command(int id, int notification);
    std::string jobJson(const std::string& label) const;
    // `includeCampaign`: false while another system of the same job is opened; the campaign is the job's.
    void loadJobJson(const std::string& jobJson, bool includeCampaign = true);
    void resetToSystem(std::size_t systemIndex =
        std::numeric_limits<std::size_t>::max(), bool includeCampaign = true);
    std::string applyCampaign(const std::string& jobJson) const;
    std::size_t systemIndex() const;
    std::string systemLabel() const;
    bool systemConfigured() const { return systemChosen_; }
    bool browsingSystems() const { return libraryOpen_; }
    bool systemLibraryVisible() const { return editorVisible_ && libraryOpen_; }
    std::size_t trajectoryCount() const;
    std::size_t clusterCount() const;
    void setHierarchyCounts(std::size_t trajectories, std::size_t clusters);
    std::vector<std::size_t> ownClusterSizes() const;   // empty when the clusters are as equal as they can be
    // "+ Cluster": starts drawing one on the board, or leaves a drawing. False when there is no plane to draw in.
    bool drawCluster();
    ClusterToolStrip& clusterTools() { return *clusterTools_; }
    // Beside the initial conditions: a preview of them and the system's bifurcation diagram. Open for a system whose board is one
    // plot, shelved behind its pull-tab for one with more; each keeps what it is set to.
    SystemTray& tray() { return *tray_; }
    bool trayOpen() const { return trayOpen_[severalPlanes()]; }
    void toggleTray();
    void moveTray(int x);                        // its splitter, in the window
    void refreshRegistry();
    static bool tabButton(int id);
    bool tabButtonActive(int id) const;
    bool prepareKromTrainingDomainExpansion(
        const std::filesystem::path& preferredKrom = {});
    void focusSystem();
    // The level of the data tree the board's Ctrl gestures work on: the system, a cluster or a trajectory.
    void setBoardLevel(const SolveNodeAddress& level);
    const SolveNodeAddress& boardLevel() const { return boardLevel_; }
    void allowLibraryCancel(bool allowed);
    void showPage(EditorPage page);
    std::pair<EditorPage, ControlTab> openTabs() const { return {page_, controlTab_}; }
    void openTabsAgain(const std::pair<EditorPage, ControlTab>& tabs);
    void showControlTab(ControlTab tab);
    // The registry gained this K-ROM: it is offered, and with `control` it is loaded into a Koopman controller (one is added
    // when there is none) and the control page is shown.
    void addKrom(std::size_t index, bool control);
    // A K-ROM the registry gained is the controller's own with this input map fitted to it: the controller uses both and keeps
    // its other settings.
    void useInputMap(std::size_t index, const std::string& map);
    // "Use in estimation": the registry gained this K-ROM of the selected eigenpairs; the estimator uses it (one is added
    // when there is none) and the estimator page is shown.
    void useInEstimation(std::size_t index);
    EstimatorPage& estimatorPage() { return *estimator_; }
    InputMapPane& inputMapPane() { return *inputMap_; }
    std::string controllerKind() const;
    dsl::SpectrumPanel& spectrumPanel() { return spectrumPanel_; }
    dsl::SpectrumPanel& kromPanel() { return kromPanel_; }
    bool readingKrom() const { return kromTask_.valid(); }
    TargetEditor& targetEditor() { return *target_; }
    const dsl::LoopPanel& loopPanel() const { return loopPanel_; }
    void pollSystemInspection();
private:
    const Registry* registry_ = nullptr;
    const dsl::theme::Fonts* fonts_ = nullptr;
    HWND parent_ = nullptr;
    std::vector<std::size_t> visibleKroms_;
    std::vector<std::size_t> visibleTargetTrajectories_;
    std::vector<HWND> controls_;
    std::vector<HWND> labels_;
    HWND systemSeparator_ = nullptr;
    HWND controllerSeparator_ = nullptr;
    HWND parameterSummary_ = nullptr;
    HWND phaseHeading_ = nullptr; HWND phaseSlices_ = nullptr;
    std::unique_ptr<ClusterToolStrip> clusterTools_;
    std::vector<std::size_t> clusterSizes_;   // as last loaded or drawn: used while they match the counts
    bool clusterDrawable() const;
    void acceptCluster(const dynsyslab::core::CurveSpecification& curve, std::size_t xState, std::size_t yState);
    HWND addCluster_ = nullptr;
    std::unique_ptr<SystemTray> tray_;
    dsl::VerticalSplitter traySplitter_;
    bool trayOpen_[2]{true, false};              // one plane of initial conditions, several
    double trayShare_ = 0;                       // of the width; 0: what the board leaves
    ULONGLONG nextPreview_ = 0;
    bool severalPlanes() const;
    void updateTray();
    HWND preset_ = nullptr;
    HWND dimensional_ = nullptr; HWND dimensionless_ = nullptr;   // shown for a system that can be solved in either
    std::string coordinateSystem_{"dimensional"};
    bool bothCoordinates_{};
    SolveNodeAddress boardLevel_{SolveNodeKind::system, 0, 0, 0, 0};
    HWND systemLibrary_ = nullptr;
    std::size_t systemIndex_{};
    std::string systemIdentifier_;
    bool systemChosen_{};
    bool libraryOpen_ = true;
    HWND parameters_ = nullptr;
    HWND start_ = nullptr; HWND stop_ = nullptr; HWND step_ = nullptr;
    HWND pdePartition_ = nullptr; HWND pdePartitionShape_ = nullptr;
    HWND pdeGhostWidth_ = nullptr; HWND pdeLocalWorkers_ = nullptr;
    HWND pdePartitionShapeLabel_ = nullptr; HWND pdeGhostWidthLabel_ = nullptr;
    HWND pdeLocalWorkersLabel_ = nullptr;
    HWND icMode_ = nullptr; HWND count_ = nullptr; HWND clusters_ = nullptr; HWND seed_ = nullptr;
    HWND icData_ = nullptr; HWND icButton_ = nullptr; HWND controller_ = nullptr; HWND controllerSettings_ = nullptr;
    HWND controllerSettingsButton_ = nullptr;
    HWND krom_ = nullptr;
    HWND q_ = nullptr; HWND r_ = nullptr; HWND label_ = nullptr;
    HWND representation_ = nullptr;
    HWND koopmanSettings_ = nullptr;   // KoopmanSettingsPane: the rest of a Koopman law
    HWND controlEvaluation_ = nullptr; HWND controlSampleTime_ = nullptr;
    HWND horizon_ = nullptr; HWND controlLimit_ = nullptr;
    HWND capRamp_ = nullptr; HWND capFrom_ = nullptr; HWND capShape_ = nullptr;   // how the cap opens
    dsl::json::Value capLoaded_;
    void loadCapRamp(const dsl::json::Value& ramp);
    std::string capRampSettings() const;
    HWND controllerEmpty_ = nullptr;
    HWND controllerTab_ = nullptr; HWND targetTab_ = nullptr; HWND stabilityTab_ = nullptr; HWND inputMapTab_ = nullptr;
    HWND controlStrip_ = nullptr; HWND kromStrip_ = nullptr;   // InlineSettings
    ControlTab controlTab_ = ControlTab::controller;
    std::unique_ptr<TargetEditor> target_;
    std::unique_ptr<InputMapPane> inputMap_;   // B_psi of the chosen K-ROM from controlled runs
    dsl::LoopPanel loopPanel_;            // margins, Bode and Nyquist plots of the controlled system
    dsl::SpectrumPanel kromPanel_;        // the chosen K-ROM's eigenvalues, as a still plot
    std::shared_ptr<KromFacts> kromFacts_;
    std::future<std::shared_ptr<KromFacts>> kromTask_;
    bool kromDefaultsWanted_ = false;     // the law or the K-ROM was just chosen: take the settings that suit both
    std::string previousLaw_{"none"};
    dsl::PlotCanvas waveformPreview_;  // the planned input, plotted by the Viewer
    HWND waveformCoordinates_ = nullptr;
    HWND waveformFrequencies_ = nullptr; HWND waveformAmplitudes_ = nullptr;
    HWND waveformPhases_ = nullptr; HWND waveformOffset_ = nullptr;
    HWND waveformAdd_ = nullptr; HWND waveformRemove_ = nullptr;
    HWND lqrA_ = nullptr; HWND lqrB_ = nullptr;
    HWND waveformCoordinatesLabel_ = nullptr; HWND waveformFrequenciesLabel_ = nullptr;
    HWND waveformAmplitudesLabel_ = nullptr; HWND waveformPhasesLabel_ = nullptr;
    HWND waveformOffsetLabel_ = nullptr; HWND lqrALabel_ = nullptr;
    HWND lqrBLabel_ = nullptr;
    HWND controlEvaluationLabel_ = nullptr;
    HWND controlSampleTimeLabel_ = nullptr;
    int layoutX_{}, layoutY_{}, layoutWidth_{}, layoutHeight_{};
    RECT editorBounds_{};
    bool editorVisible_{};
    EditorPage page_ = EditorPage::system;
    SolverExecutionPane execution_;       // of the edited system: each keeps its own
    HWND systemPage_ = nullptr; HWND spectrumPage_ = nullptr; HWND controlPage_ = nullptr; HWND estimatorPage_ = nullptr;
    std::unique_ptr<EstimatorPage> estimator_;
    std::unique_ptr<SystemSpectrum> systemSpectrum_;   // before the panel, whose task reads it
    dsl::SpectrumPanel spectrumPanel_;
    HWND plan_ = nullptr; HWND run_ = nullptr;
    std::string preflight_{"{\"enabled\":false}"};
    std::string archiveDataRole_{"free"};
    std::string clusterSpecs_{"[]"};
    std::string campaign_{"{\"enabled\":false,\"mode\":\"cartesian\",\"axes\":[]}"};
    void updatePresets();
    void setSystemIndex(std::size_t index);
    void acceptSystem(std::string identifier);
    void closeSystemLibrary();
    std::string inspectionKey_;
    std::shared_ptr<SolverInspection> inspection_;
    std::future<std::shared_ptr<SolverInspection>> inspectionTask_;
    std::function<std::shared_ptr<SolverInspection>()> nextInspection_;
    void updateParameterSummaries();
    void updatePhaseSlices();
    void updateStructures();   // what the initial-condition board draws of the system's vector field
    dsl::PointBoardContent startingPoints() const;
    void savePhaseInitialStates(const std::vector<std::vector<double>>& points);
    void setParameterOverride(const std::string& key, double value);
    void setCoordinates(const std::string& system);
    void updateTimeLabels();
    void updateSystemChoices();
    void listKroms();
    bool kromsListed_ = false;
    void updateControllerControls();
    void changeControllerKind();
    bool hasControl() const;
    bool spectrumKnown() const;
    dynsyslab::core::SystemConfiguration systemConfiguration() const;
    void updateSpectrum();
    void updatePanelPageVisibility();
    void updateWaveformControls();
    void updateWaveformSettings();
    void adjustWaveformComponents(bool add);
    static bool isKoopman(const std::string& law);    // acts on a K-ROM's eigenfunctions
    static bool isTargeted(const std::string& law);   // follows a target
    bool createControlTabs(const dsl::theme::Fonts& fonts);
    bool controlCommand(int id, int notification);
    void applyControlDefaults(const dsl::json::Value& defaults, bool withTarget);
    void refreshControlPage();
    bool createTargetEditor(const dsl::theme::Fonts& fonts);
    bool targetShown() const;
    void resetTarget();
    std::pair<double, double> modelSpan() const;      // the run's interval in the system's own time
    std::vector<double> firstInitialState() const;    // of the first trajectory
    void updateStability();
    void updateKrom();
    void pollKrom();
    std::string selectedKrom() const;
    void layoutControllerArea(int x, int y, int width, int height);
    void editCampaign();
    void editInitialConditions();
    void editControllerSettings();
    void clearTrainingPreflight();
    std::vector<double> resolvedInitialState() const;
    std::vector<std::string> campaignSuggestions() const;
    std::string controlSettings() const;
    std::string targetSettings() const;
    std::string solverSettings() const;
    std::string pdePartitioningSettings() const;
    void add(HWND value) { controls_.push_back(value); }
};

}  // namespace dsl::compute
