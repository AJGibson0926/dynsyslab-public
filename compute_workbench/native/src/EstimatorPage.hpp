#pragma once
// The Solver's Estimator page: the job's "estimator" block (EstimatorFactory.hpp) as a form, beside the Control page. The tab
// reads "Estimator+" until one is added, which starts from core::estimatorDefaults. Two tabs down its side:
//   Estimator  the K-ROM's eigenvalues as a still plot (the eigenpairs "Use in estimation" sent), every setting of the
//              pipeline's KLQE below them as inline text, and beside them the design the pipeline computes from them
//              (observer poles, detectability, the predicted spread of each decoded state);
//   Estimate   one run of the job through the pipeline in the background: each state's estimate over the truth, the error
//              in its 2-sigma band, the measurement against its prediction, and the innovation (the Viewer's "estimator"
//              view of that run).
// The page also says what the controller acts on: the plant state, the estimate (KLQE -> KLQR output feedback, or any law on
// the estimated state), or for KLQR the estimate in shadow beside a drive from the true state; and when control starts.
#include "dynsyslab_compute/Registry.hpp"
#include "dynsyslab_viewer/Json.hpp"
#include "dynsyslab_viewer/PlotCanvas.hpp"
#include "dynsyslab_viewer/SpectrumPanel.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <dynsyslab/core/System.hpp>

#include <windows.h>

#include <atomic>
#include <functional>
#include <future>
#include <memory>
#include <string>
#include <vector>

namespace dsl::compute {

constexpr int kEstimatorSettingsTabId = 5271, kEstimateTabId = 5272, kEstimatorKindId = 5273, kEstimatorKromId = 5274,
              kEstimatorFeedbackId = 5275, kEstimatorFieldId = 5276;

struct EstimatorDesign;
struct EstimatorRun;

class EstimatorPage {
public:
    enum class Tab { settings, estimate };
    EstimatorPage();
    ~EstimatorPage();
    bool create(HWND parent, const dsl::theme::Fonts& fonts, const Registry* registry);
    std::vector<HWND> windows() const;   // every child, for the panel to hide with its others
    // The system it estimates, and the job it runs for the Estimate tab (the Solver's form as it stands).
    void setSystem(const dynsyslab::core::SystemConfiguration& system);
    void setJob(std::function<std::string()> job) { job_ = std::move(job); }
    void setController(const std::string& kind);   // what the controller can act on follows its law
    bool active() const;
    void add();                                     // "Estimator+": a KLQE with the defaults
    void useKrom(const std::string& source);        // "Use in estimation": this K-ROM, with the settings that suit it
    void refreshKroms();
    void show(bool visible);                        // the page, with the tab it is on
    void layout(int x, int y, int width, int height);
    bool command(int id, int notification);
    void poll();                                    // the design and the run, when either is ready
    // The job with this estimator, and the controller acting on what it should.
    std::string compose(const std::string& job) const;
    void load(const dsl::json::Value& job);
    Tab tab() const { return tab_; }
    void showTab(Tab tab);
    static bool tabButton(int id) { return id == kEstimatorSettingsTabId || id == kEstimateTabId; }
    bool tabActive(int id) const { return (id == kEstimatorSettingsTabId && tab_ == Tab::settings) || (id == kEstimateTabId && tab_ == Tab::estimate); }
    const dsl::PlotCanvas& estimate() const { return canvas_; }
    bool busy() const;
    std::string kromSource() const;

private:
    HWND parent_ = nullptr, settingsTab_ = nullptr, estimateTab_ = nullptr, separator_ = nullptr;
    HWND strip_ = nullptr, facts_ = nullptr;
    HWND kind_ = nullptr, krom_ = nullptr, measurement_ = nullptr, sensors_ = nullptr, output_ = nullptr, representation_ = nullptr;
    HWND sampleTime_ = nullptr, process_ = nullptr, measurementNoise_ = nullptr, inputWeight_ = nullptr, modes_ = nullptr;
    HWND noiseKind_ = nullptr, noiseLevel_ = nullptr, derivatives_ = nullptr, detectable_ = nullptr;
    HWND feedback_ = nullptr, startControl_ = nullptr;
    const Registry* registry_ = nullptr;
    const dsl::theme::Fonts* fonts_ = nullptr;
    dynsyslab::core::SystemConfiguration system_;
    std::vector<std::string> kroms_;                // sources offered, in the K-ROM list's order
    dsl::json::Value loaded_;                       // the block as loaded: keys the form does not show are kept
    std::string controllerKind_{"none"};
    dsl::SpectrumPanel eigenvalues_;
    dsl::PlotCanvas canvas_;
    Tab tab_ = Tab::settings;
    bool visible_ = false, defaultsWanted_ = false;
    std::function<std::string()> job_;
    std::shared_ptr<EstimatorDesign> design_;
    std::future<std::shared_ptr<EstimatorDesign>> designTask_;
    std::string designKey_, runKey_;
    std::shared_ptr<std::atomic_bool> stop_;
    std::future<std::shared_ptr<EstimatorRun>> runTask_;
    int x_{}, y_{}, width_{}, height_{};

    dsl::json::Value settings() const;              // the "estimator" block, or null
    void readKrom(const std::string& source, bool defaults);
    void fillReadouts(const std::vector<std::string>& readouts, const std::vector<std::string>& maps);
    void updateStrip();
    void updateDesign();
    void updateRun();
    void relayout();
};

}  // namespace dsl::compute
