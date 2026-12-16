#pragma once
// The tray beside the initial conditions. "Preview" integrates them for a moment as they are drawn, with the settings of the
// page and nothing archived; "Bifurcations" shows all the system's parameter sweeps, panned and zoomed as in the Viewer, and its
// button opens them there. Both are the Viewer's plots.
#include "dynsyslab_viewer/Json.hpp"
#include "dynsyslab_viewer/PlotCanvas.hpp"
#include "dynsyslab_viewer/Theme.hpp"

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
    // The system and the job to preview; a job that cannot run is empty and `why` says so. Cheap when nothing changed.
    void show(const std::string& system, const std::string& job, const std::wstring& why = {});
    const std::filesystem::path& diagram() const { return diagram_; }
    bool busy() const { return task_.valid(); }
    const dsl::PlotCanvas& canvas() const { return canvas_; }

private:
    struct Result { std::string key; std::shared_ptr<dsl::Payload> payload; std::filesystem::path diagram; std::wstring message; };
    void refresh();
    void poll();
    void layout();
    LRESULT message(UINT message, WPARAM wparam, LPARAM lparam);
    static LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam);

    HWND window_{}, open_{};
    std::array<HWND, 2> tabs_{};
    const dsl::theme::Fonts* fonts_{};
    dsl::PlotCanvas canvas_;
    Tab tab_ = Tab::preview;
    std::filesystem::path archiveRoot_, diagram_;
    std::function<void(const std::filesystem::path&)> opened_;
    std::string system_, job_, shown_, wanted_;      // the key on the canvas, and the one asked for
    std::wstring why_;
    std::shared_ptr<std::atomic_bool> stop_;
    std::future<Result> task_;
};

// The job with at most `most` of its trajectories, spread over them and its clusters, nothing archived and no campaign.
[[nodiscard]] std::string previewJob(const std::string& job, std::size_t most = 48);

}  // namespace dsl::compute
