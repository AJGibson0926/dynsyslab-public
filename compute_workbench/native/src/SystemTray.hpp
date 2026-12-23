#pragma once
// The tray beside the initial conditions. "Preview" integrates them for a moment as they are drawn, with the settings of the
// page and nothing archived; "Bifurcations" shows all the system's parameter sweeps, panned and zoomed as in the Viewer, and its
// button opens them there. Both are the Viewer's plots. Each tab has a canvas and a background load of its own: a diagram that
// takes minutes to load in full neither holds up the preview nor takes its picture away.
#include "dynsyslab_viewer/Json.hpp"
#include "dynsyslab_viewer/PlotCanvas.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <dynsyslab/core/System.hpp>

#include <windows.h>

#include <array>
#include <atomic>
#include <filesystem>
#include <functional>
#include <future>
#include <memory>
#include <optional>
#include <string>

namespace dsl::compute {

class SystemTray {
public:
    enum class Tab { preview, bifurcations };
    ~SystemTray();
    bool create(HWND parent, const dsl::theme::Fonts& fonts);
    HWND handle() const { return window_; }
    // Where sweeps are, and what opens one in the Viewer.
    void setActions(std::filesystem::path archiveRoot, std::function<void(const std::filesystem::path&)> open);
    void select(Tab tab);
    Tab tab() const { return tab_; }
    void restore(Tab tab);   // as select, for another system: nothing is loaded until show() names it
    // The system and the job to preview; a job that cannot run is empty and `why` says so. Cheap when nothing changed. The
    // bifurcation diagram is that of the sweep made at the system's parameters, or nearest to them (bifurcationDiagrams).
    void show(const dynsyslab::core::SystemConfiguration& system, const std::string& job, const std::wstring& why = {});
    const std::filesystem::path& diagram() const { return diagram_; }
    bool busy() const { return slot().task.valid(); }                   // the tab shown
    const dsl::PlotCanvas& canvas() const { return slot().canvas; }     // the tab shown

private:
    struct Result { std::string key; std::shared_ptr<dsl::Payload> payload; std::filesystem::path diagram; std::wstring message; bool partial{}, same{}; };
    struct Slot {
        dsl::PlotCanvas canvas;
        std::string shown, wanted;                 // the key on the canvas, and the one asked for
        std::shared_ptr<std::atomic_bool> stop;
        std::future<Result> task;
    };
    Slot& slot() { return slots_[std::size_t(tab_)]; }
    const Slot& slot() const { return slots_[std::size_t(tab_)]; }
    void refresh();
    void start(Tab tab, bool startup);   // the task for its wanted key; a diagram first as its stored overview, then in full
    void poll(Tab tab);
    void layout();
    LRESULT message(UINT message, WPARAM wparam, LPARAM lparam);
    static LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam);

    HWND window_{}, open_{};
    std::array<HWND, 2> tabs_{};
    const dsl::theme::Fonts* fonts_{};
    std::array<Slot, 2> slots_;
    Tab tab_ = Tab::preview;
    std::filesystem::path archiveRoot_, diagram_;
    std::function<void(const std::filesystem::path&)> opened_;
    dynsyslab::core::SystemConfiguration system_;
    std::string systemKey_, job_;
    std::string drawn_;                            // the system whose diagram is on the canvas
    bool whole_{}, restored_{};                    // that diagram with its colour modes; a tab restored and not yet shown
    std::wstring why_;
};

// The job with at most `most` of its trajectories, spread over them and its clusters, nothing archived and no campaign.
[[nodiscard]] std::string previewJob(const std::string& job, std::size_t most = 48);

}  // namespace dsl::compute
